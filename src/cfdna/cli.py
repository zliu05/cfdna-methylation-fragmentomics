"""Command-line entry point: ``cfdna frag BAM`` and ``cfdna tf COUNTS.csv``."""
from __future__ import annotations

import argparse
import json

from . import fragmentomics as F


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="cfdna", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("frag", help="fragment-length summary of a paired-end BAM")
    f.add_argument("bam")
    f.add_argument("--min-mapq", type=int, default=30)
    args = ap.parse_args(argv)
    if args.cmd == "frag":
        lengths = F.fragment_lengths(args.bam, min_mapq=args.min_mapq)
        print(json.dumps(F.summarize(lengths), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
