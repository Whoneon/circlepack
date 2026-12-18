#!/usr/bin/env python3
"""Search driver, kept here for existing launchers: the code lives in ``circlepack/driver.py``.

    python scripts/search_driver.py local OUT --ref refs.json [--workers 2:6] [--tables crc_700,...]

is the same as ``circlepack search local OUT --ref refs.json ...`` (see ``circlepack search --help``).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))      # run from a checkout without installing

from circlepack.driver import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
