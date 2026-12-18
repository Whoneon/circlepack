#!/usr/bin/env python3
"""Refine a circlepack solution to many digits, prove it and write a Packomania .pck file.

    python scripts/refine_pck.py SOLUTION.json --author "Name Surname" [--digits 40] [--out DIR] [--name crt216.pck]

The same as ``circlepack refine SOLUTION.json --author ...`` (the code is in ``circlepack/refine.py``).
Writes the .pck (line 1 radius, line 2 author, then "x y" per circle, with all digits) and a JSON
certificate next to it. The radius in the file is the exact feasible radius of the printed centres,
rounded down: it is checked again from the file itself, in exact arithmetic.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))      # run from a checkout without installing

from circlepack.refine import add_parser  # noqa: E402

if __name__ == "__main__":
    ap = argparse.ArgumentParser(prog="refine_pck.py")
    add_parser(ap.add_subparsers(dest="cmd", required=True))
    a = ap.parse_args(["refine"] + sys.argv[1:])
    sys.exit(a.func(a))
