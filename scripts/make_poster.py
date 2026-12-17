#!/usr/bin/env python3
"""Build the graphical abstract. Equivalent to `krascrc poster`.

Run after `krascrc analyse` (or `krascrc demo`):

    krascrc poster
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from krascrc.poster import build

if __name__ == "__main__":
    raise SystemExit(build())
