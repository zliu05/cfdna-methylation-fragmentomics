"""Westgard-style run-to-run monitoring of a control metric (e.g. positive-control tumor-fraction estimate)."""
from __future__ import annotations

import numpy as np


def westgard(values, mean: float, sd: float) -> dict[str, np.ndarray]:
    """Boolean flags per observation for classic multi-rule QC.

    1_3s: |z|>3.  2_2s: two consecutive |z|>2 same side.  R_4s: consecutive points >4 sd apart.
    4_1s: four consecutive |z|>1 same side.  10_x: ten consecutive on the same side of the mean.
    """
    z = (np.asarray(values, float) - mean) / sd
    n = len(z)
    f = {k: np.zeros(n, bool) for k in ("1_3s", "2_2s", "R_4s", "4_1s", "10_x")}
    f["1_3s"] = np.abs(z) > 3
    for i in range(1, n):
        if (z[i] > 2 and z[i - 1] > 2) or (z[i] < -2 and z[i - 1] < -2):
            f["2_2s"][i] = True
        if abs(z[i] - z[i - 1]) > 4:
            f["R_4s"][i] = True
    for i in range(3, n):
        w = z[i - 3:i + 1]
        if (w > 1).all() or (w < -1).all():
            f["4_1s"][i] = True
    for i in range(9, n):
        w = z[i - 9:i + 1]
        if (w > 0).all() or (w < 0).all():
            f["10_x"][i] = True
    return f


def first_alarm(flags: dict[str, np.ndarray]):
    any_ = np.any(np.vstack(list(flags.values())), axis=0)
    idx = np.flatnonzero(any_)
    return int(idx[0]) if len(idx) else None
