"""Download the small public datasets used for real-data checks (pinned commits, sha256-verified).

* DSS bundled RRBS example (4 samples, ~20k CpGs each): https://github.com/haowulab/DSS (GPL, Wu & Feng)
* FinaleToolkit test BAM, real paired-end cfDNA reads, hg19 chr1 6 Mb:  https://github.com/epifluidlab/FinaleToolkit (MIT)

Files go to ./data/public/ (git-ignored). Usage: python scripts/fetch_public_data.py
"""
from __future__ import annotations

import hashlib
import sys
import urllib.request
from pathlib import Path

DSS = "https://raw.githubusercontent.com/haowulab/DSS/ccf20759639303d71a999a58ae68e40721ac2a87/inst/extdata/"
FTK = "https://raw.githubusercontent.com/epifluidlab/FinaleToolkit/d16632ec5ae8999e774234457f6b0f9405c8f590/tests/data/delfi/"
FILES = {
    "dss/cond1_1.txt": (DSS + "cond1_1.txt", "7c809435da496aff09ccbf42dfb25bbb8581a969457535eee412775781679590"),
    "dss/cond1_2.txt": (DSS + "cond1_2.txt", "16c842870126179ffbc1b6f8a737326e616640fdf1bebe14bcba0585baf4f8af"),
    "dss/cond2_1.txt": (DSS + "cond2_1.txt", "bad9f3bffa2ed7acd6562f60decc12265bb67f009c591ffa8a14cdeb5338b191"),
    "dss/cond2_2.txt": (DSS + "cond2_2.txt", "c692ce3a402a935fe5a826452b3935f35f3b5e6c599223a2afea81e17cb511b1"),
    "cfdna/hg19.chr1.6Mb.bam": (FTK + "hg19.chr1.6Mb.bam", "3b9baf64ad37f6f07781098904cc48faf7b3550be396ab3999d5811830573cc9"),
    "cfdna/hg19.chr1.6Mb.bam.bai": (FTK + "hg19.chr1.6Mb.bam.bai", "f7e4e065f2097ca9359048cf671bbbcd4bef75662e5cbaf42efe18bbeb94e207"),
}


def fetch(root: Path) -> None:
    for rel, (url, sha) in FILES.items():
        dest = root / rel
        if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest() == sha:
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        data = urllib.request.urlopen(url, timeout=120).read()
        if hashlib.sha256(data).hexdigest() != sha:
            raise RuntimeError(f"checksum mismatch for {rel}")
        dest.write_bytes(data)
        print("fetched", rel, len(data), "bytes")


if __name__ == "__main__":
    fetch(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "data" / "public")
