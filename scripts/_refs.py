"""Reference radii for the scripts in this directory.

Every script takes ``--ref FILE``: a JSON object ``{"table:n": radius}``, the format written by
``circlepack search refs FILE --tables ... --n A-B`` from the downloaded Packomania tables. The path
is also kept in ``$CIRCLEPACK_REFS`` so that worker processes read the same file.
"""
import json
import os


def load_refs(path=None) -> dict:
    path = path or os.environ.get("CIRCLEPACK_REFS")
    if not path:
        return {}
    os.environ["CIRCLEPACK_REFS"] = os.path.abspath(path)
    with open(path) as fh:
        return {str(k): float(v) for k, v in json.load(fh).items()}


def add_ref_argument(ap) -> None:
    ap.add_argument("--ref", required=not os.environ.get("CIRCLEPACK_REFS"),
                    help='reference radii, JSON {"table:n": radius} (see `circlepack search refs`); '
                         "default $CIRCLEPACK_REFS")
