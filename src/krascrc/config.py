"""Configuration loading and run-level provenance."""

from __future__ import annotations

import json
import platform
import subprocess
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

DEFAULT_CONFIG = Path("config/cohorts.yaml")


def repo_root(start: Path | None = None) -> Path:
    """Walk up from `start` until a directory containing config/ is found."""
    here = (start or Path.cwd()).resolve()
    for candidate in [here, *here.parents]:
        if (candidate / "config").is_dir() and (candidate / "src").is_dir():
            return candidate
    return here


def load_config(path: str | Path | None = None) -> dict[str, Any]:
    """Load the cohort configuration.

    A path the caller supplies is resolved against the current working
    directory, the way every other command-line tool behaves. Only the
    default is resolved against the repository root, so that the package
    works from a notebook or a subdirectory without arguments.
    """
    root = repo_root()
    if path is None:
        cfg_path = root / DEFAULT_CONFIG
    else:
        cfg_path = Path(path).expanduser()
        if not cfg_path.is_absolute():
            cfg_path = (Path.cwd() / cfg_path).resolve()
    if not cfg_path.is_file():
        raise FileNotFoundError(f"Config not found: {cfg_path}")
    with cfg_path.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    cfg["_root"] = str(root)
    cfg["_config_path"] = str(cfg_path)
    return cfg


def resolve(cfg: dict[str, Any], key: str) -> Path:
    """Resolve a config-relative directory, creating it if needed."""
    mapping = {
        "cache": cfg["api"]["cache_dir"],
        "figures": cfg["output"]["figures_dir"],
        "tables": cfg["output"]["tables_dir"],
        "interim": "data/interim",
        "processed": "data/processed",
    }
    out = Path(cfg["_root"]) / mapping[key]
    out.mkdir(parents=True, exist_ok=True)
    return out


def utc_stamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _git_commit(root: Path) -> str:
    try:
        out = subprocess.run(
            ["git", "-C", str(root), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, timeout=10, check=False,
        )
        return out.stdout.strip() or "not-a-git-repo"
    except Exception:
        return "unknown"


@dataclass
class RunManifest:
    """Written next to every result set so a figure can be traced to its inputs.

    A portfolio analysis is only reproducible if the reader can tell *which*
    cohort snapshot produced a number. cBioPortal studies are re-released, so
    the access date and payload digests matter as much as the code version.
    """

    cfg: dict[str, Any]
    started_utc: str = field(default_factory=utc_stamp)
    entries: list[dict[str, Any]] = field(default_factory=list)

    def record(self, step: str, **details: Any) -> None:
        self.entries.append({"step": step, "timestamp_utc": utc_stamp(), **details})

    def write(self, filename: str = "run_manifest.json") -> Path:
        root = Path(self.cfg["_root"])
        payload = {
            "pipeline": "KRAS-CRC-Atlas",
            "started_utc": self.started_utc,
            "finished_utc": utc_stamp(),
            "git_commit": _git_commit(root),
            "python": platform.python_version(),
            "platform": platform.platform(),
            "config_path": self.cfg["_config_path"],
            "config": {k: v for k, v in self.cfg.items() if not k.startswith("_")},
            "steps": self.entries,
        }
        out = resolve(self.cfg, "tables") / filename
        out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        return out
