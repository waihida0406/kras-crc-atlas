# Results

**The files committed here are from a `krascrc demo` run on simulated data.** They are
checked in so the repository shows what the pipeline produces without anyone having to
run it first. Every figure carries a `SYNTHETIC DATA` banner and
`tables/synthetic_ground_truth.json` records the values the simulation actually used.

None of these numbers is a research finding.

To replace them with real results:

```bash
krascrc validate     # confirm the configured studies still exist
krascrc fetch        # download and cache the payloads
krascrc analyse      # overwrite everything in this directory
python scripts/make_poster.py
```
