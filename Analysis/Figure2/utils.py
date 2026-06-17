"""utils.py — shared utilities for Figure 2 (FeS cluster parameter analysis).

Provides:
    read_xvg(path)  — parse a GROMACS XVG file into (time_ns, values) arrays.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


def read_xvg(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read a GROMACS XVG file.  Returns (time_ns, col1_values).

    Skips comment/directive lines starting with '#' or '@'.
    Time column is converted from ps to ns.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "@")):
                continue
            rows.append([float(v) for v in line.split()])
    arr = np.asarray(rows)
    return arr[:, 0] / 1000.0, arr[:, 1]  # ps → ns
