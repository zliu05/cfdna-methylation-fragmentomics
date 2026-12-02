"""Fragment-length features from paired-end alignments."""
from __future__ import annotations

import numpy as np
import pysam

from .simulate import SIZE_EDGES


def fragment_lengths(bam_path: str, region: str | None = None, min_mapq: int = 30, min_len: int = 50,
                     max_len: int = 400) -> np.ndarray:
    """Fragment lengths from properly paired read1 alignments (|TLEN|), MAPQ >= min_mapq, within [min_len, max_len]."""
    out = []
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        it = bam.fetch(*(region.split(":")[:1] if region else []), until_eof=False) if region else bam.fetch()
        for r in it:
            if (r.is_proper_pair and r.is_read1 and not r.is_unmapped and not r.is_secondary
                    and not r.is_supplementary and not r.is_duplicate and r.mapping_quality >= min_mapq):
                L = abs(r.template_length)
                if min_len <= L <= max_len:
                    out.append(L)
    return np.asarray(out, int)


def size_histogram(lengths: np.ndarray, edges: np.ndarray = SIZE_EDGES) -> np.ndarray:
    return np.histogram(lengths, bins=edges)[0]


def short_fragment_ratio(lengths: np.ndarray, short=(100, 150), long=(151, 220)) -> float:
    """DELFI-style ratio of short to long fragments."""
    lengths = np.asarray(lengths)
    s = ((lengths >= short[0]) & (lengths <= short[1])).sum()
    l = ((lengths >= long[0]) & (lengths <= long[1])).sum()
    return float(s / l) if l else float("nan")


def summarize(lengths: np.ndarray) -> dict:
    q = np.percentile(lengths, [5, 25, 50, 75, 95])
    return {"n": int(len(lengths)), "median": float(q[2]), "p5": float(q[0]), "p25": float(q[1]),
            "p75": float(q[3]), "p95": float(q[4]), "short_ratio": short_fragment_ratio(lengths),
            "frac_167_peak": float(((lengths >= 160) & (lengths <= 175)).mean())}
