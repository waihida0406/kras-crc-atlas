"""cBioPortal REST client with an on-disk payload cache.

Why a cache at all
------------------
cBioPortal studies are re-released. A figure generated in March and a figure
generated in September can legitimately disagree, and a reader has no way to
tell which snapshot a number came from. Every response this client receives is
written to ``data/raw`` under a digest of the request, so an analysis can be
re-run against the exact bytes that produced the original result, and
``run_manifest.json`` can record a SHA-256 for each payload.

The cache also makes the pipeline runnable offline and keeps CI from hammering
a public research server.

Endpoint contract
-----------------
Paths follow the public cBioPortal API (https://www.cbioportal.org/api):

====================================================  ======  ===============================
Path                                                  Method  Purpose
====================================================  ======  ===============================
/studies                                              GET     study catalogue
/studies/{studyId}                                    GET     one study
/studies/{studyId}/molecular-profiles                 GET     which assays exist
/studies/{studyId}/sample-lists                       GET     profiled-sample denominators
/studies/{studyId}/clinical-attributes                GET     which clinical fields exist
/studies/{studyId}/clinical-data                      GET     clinical values (PATIENT|SAMPLE)
/molecular-profiles/{profileId}/mutations/fetch       POST    mutation calls
/genes/fetch                                          POST    Hugo symbol -> Entrez ID
====================================================  ======  ===============================
"""

from __future__ import annotations

import hashlib
import json
import logging
import time
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import requests

log = logging.getLogger(__name__)

# cBioPortal pages large collections. Requesting a very large page is both
# allowed and much kinder than thousands of small requests.
_PAGE_SIZE = 10_000_000


class CBioPortalError(RuntimeError):
    """Raised when the portal is unreachable or answers with an error status."""


class OfflineCacheMiss(CBioPortalError):
    """Raised when offline mode is on and a request is not already cached."""


class CBioPortalClient:
    """Thin, cache-backed wrapper over the cBioPortal REST API.

    Parameters
    ----------
    base_url:
        API root, e.g. ``https://www.cbioportal.org/api``.
    cache_dir:
        Directory for cached JSON payloads.
    offline:
        When true, never touch the network; serve cached payloads only and
        raise :class:`OfflineCacheMiss` otherwise. Used by tests, CI, and by
        anyone re-running a published analysis from a shipped cache.
    """

    def __init__(
        self,
        base_url: str = "https://www.cbioportal.org/api",
        cache_dir: str | Path = "data/raw",
        timeout: int = 120,
        max_retries: int = 4,
        offline: bool = False,
        user_agent: str = "KRAS-CRC-Atlas/1.0 (academic use; contact via repository)",
    ) -> None:
        self.base_url = base_url.rstrip("/")
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.timeout = timeout
        self.max_retries = max_retries
        self.offline = offline
        self.digests: dict[str, str] = {}
        self._session = requests.Session()
        self._session.headers.update(
            {"Accept": "application/json", "User-Agent": user_agent}
        )

    # ------------------------------------------------------------------
    # cache plumbing
    # ------------------------------------------------------------------
    def _cache_key(self, method: str, path: str, params: dict | None, body: Any) -> str:
        blob = json.dumps(
            {"m": method, "p": path, "q": params or {}, "b": body},
            sort_keys=True,
            default=str,
        )
        digest = hashlib.sha256(blob.encode()).hexdigest()[:20]
        slug = path.strip("/").replace("/", "__")[:80] or "root"
        return f"{slug}__{digest}"

    def _cache_path(self, key: str) -> Path:
        return self.cache_dir / f"{key}.json"

    def _request(
        self,
        method: str,
        path: str,
        params: dict | None = None,
        body: Any = None,
        use_cache: bool = True,
    ) -> Any:
        key = self._cache_key(method, path, params, body)
        cache_file = self._cache_path(key)

        if use_cache and cache_file.exists():
            raw = cache_file.read_bytes()
            self.digests[path] = hashlib.sha256(raw).hexdigest()
            log.debug("cache hit %s", path)
            return json.loads(raw)

        if self.offline:
            raise OfflineCacheMiss(
                f"Offline mode: no cached payload for {method} {path}.\n"
                f"Expected cache file: {cache_file}\n"
                "Run `krascrc fetch` once with network access, or use "
                "`krascrc demo` to generate a synthetic cohort instead."
            )

        url = f"{self.base_url}{path}"
        last_error: Exception | None = None
        for attempt in range(1, self.max_retries + 1):
            try:
                response = self._session.request(
                    method, url, params=params, json=body, timeout=self.timeout
                )
                if response.status_code == 404:
                    raise CBioPortalError(f"404 Not Found: {url}")
                # The portal rate-limits and occasionally 502s under load.
                if response.status_code in (429, 500, 502, 503, 504):
                    raise requests.HTTPError(
                        f"{response.status_code} from {url}", response=response
                    )
                response.raise_for_status()
                payload = response.json()
                break
            except CBioPortalError:
                raise
            except Exception as exc:
                last_error = exc
                if attempt == self.max_retries:
                    raise CBioPortalError(
                        f"{method} {url} failed after {attempt} attempts: {exc}"
                    ) from exc
                backoff = min(2 ** attempt, 30)
                log.warning(
                    "%s %s failed (attempt %d/%d): %s - retrying in %ds",
                    method, path, attempt, self.max_retries, exc, backoff,
                )
                time.sleep(backoff)
        else:  # pragma: no cover - loop always breaks or raises
            raise CBioPortalError(str(last_error))

        raw = json.dumps(payload).encode()
        cache_file.write_bytes(raw)
        self.digests[path] = hashlib.sha256(raw).hexdigest()
        return payload

    # ------------------------------------------------------------------
    # study / profile discovery
    # ------------------------------------------------------------------
    def studies(self) -> list[dict]:
        return self._request(
            "GET", "/studies", params={"projection": "SUMMARY", "pageSize": _PAGE_SIZE}
        )

    def study(self, study_id: str) -> dict:
        return self._request("GET", f"/studies/{study_id}")

    def molecular_profiles(self, study_id: str) -> list[dict]:
        return self._request("GET", f"/studies/{study_id}/molecular-profiles")

    def mutation_profile_id(self, study_id: str) -> str | None:
        """Return the study's somatic mutation profile, preferring the default.

        A study can expose several mutation profiles (e.g. an uncalled set).
        We pick the canonical ``*_mutations`` profile when present.
        """
        profiles = [
            p for p in self.molecular_profiles(study_id)
            if p.get("molecularAlterationType") == "MUTATION_EXTENDED"
        ]
        if not profiles:
            return None
        for profile in profiles:
            if profile["molecularProfileId"] == f"{study_id}_mutations":
                return profile["molecularProfileId"]
        return profiles[0]["molecularProfileId"]

    def sample_lists(self, study_id: str) -> list[dict]:
        return self._request(
            "GET", f"/studies/{study_id}/sample-lists",
            params={"projection": "DETAILED", "pageSize": _PAGE_SIZE},
        )

    def sample_count(self, study_id: str, sample_list_id: str) -> int:
        """Number of samples in a list, counted from the IDs when not reported."""
        sl = self.sample_list(study_id, sample_list_id) or {}
        reported = sl.get("sampleCount") or 0
        return int(reported) if reported else len(self.sample_ids(study_id, sample_list_id))

    def sequenced_sample_list_id(self, study_id: str) -> str | None:
        """Return the list of samples actually profiled for mutations.

        This is the denominator the project brief insists on: a gene's
        alteration frequency must divide by samples *tested* for that gene,
        not by everyone in the cohort. ``{study}_sequenced`` is cBioPortal's
        canonical mutation-profiled list.
        """
        lists = self.sample_lists(study_id)
        preferred = f"{study_id}_sequenced"
        by_id = {sl["sampleListId"]: sl for sl in lists}
        if preferred in by_id:
            return preferred
        for sl in lists:
            if "sequenced" in sl["sampleListId"].lower():
                return sl["sampleListId"]
        return f"{study_id}_all" if f"{study_id}_all" in by_id else None

    def sample_list(self, study_id: str, sample_list_id: str) -> dict | None:
        for sl in self.sample_lists(study_id):
            if sl["sampleListId"] == sample_list_id:
                return sl
        return None

    def sample_ids(self, study_id: str, sample_list_id: str) -> list[str]:
        """Return the sample IDs in a sample list.

        The study-level ``/sample-lists`` endpoint does not populate
        ``sampleIds`` at any projection level, so reading them from there
        silently yields an empty cohort. The dedicated
        ``/sample-lists/{id}/sample-ids`` endpoint returns them as a plain
        array. The embedded field is still preferred when present, which is
        what lets the offline fixture serve the same call.
        """
        sl = self.sample_list(study_id, sample_list_id) or {}
        embedded = sl.get("sampleIds") or []
        if embedded:
            return list(embedded)
        return list(self._request("GET", f"/sample-lists/{sample_list_id}/sample-ids"))

    # ------------------------------------------------------------------
    # genes
    # ------------------------------------------------------------------
    def genes(self, symbols: Iterable[str]) -> dict[str, int]:
        """Map Hugo symbols to Entrez IDs (the API's gene key for mutations)."""
        symbols = list(symbols)
        payload = self._request(
            "POST",
            "/genes/fetch",
            params={"geneIdType": "HUGO_GENE_SYMBOL"},
            body=symbols,
        )
        return {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in payload}

    # ------------------------------------------------------------------
    # mutations
    # ------------------------------------------------------------------
    def mutations(
        self,
        molecular_profile_id: str,
        sample_list_id: str,
        entrez_gene_ids: list[int],
    ) -> list[dict]:
        """Fetch mutation calls for specific genes across a sample list."""
        return self._request(
            "POST",
            f"/molecular-profiles/{molecular_profile_id}/mutations/fetch",
            params={"projection": "DETAILED", "pageSize": _PAGE_SIZE},
            body={"sampleListId": sample_list_id, "entrezGeneIds": entrez_gene_ids},
        )

    # ------------------------------------------------------------------
    # clinical data
    # ------------------------------------------------------------------
    def clinical_attributes(self, study_id: str) -> list[dict]:
        try:
            return self._request("GET", f"/studies/{study_id}/clinical-attributes")
        except CBioPortalError:
            return []

    def clinical_data(self, study_id: str, data_type: str = "PATIENT") -> list[dict]:
        """Fetch all clinical values of one type for a study.

        ``data_type`` is ``PATIENT`` (survival, age, sex) or ``SAMPLE``
        (stage, site, MSI, sample type), matching how cBioPortal splits them.
        """
        return self._request(
            "GET",
            f"/studies/{study_id}/clinical-data",
            params={
                "clinicalDataType": data_type,
                "projection": "SUMMARY",
                "pageSize": _PAGE_SIZE,
            },
        )
