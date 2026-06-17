from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence, Tuple

# ---------------- Grid specification -----------------
GAP_PENALTIES_GRID = [(-450, -50)]

FEATURE_WEIGHTS_GRID = [(1.0, 0.5, 0.5, 0.5, 0.2, 0.0)]

IMPROVE_ALIGNMENT_GRID = [True]  # can be disabled globally with --no_refine_alignment
MD_LEVEL_GRID = ["none"]
MAX_VAR_ITERS_GRID = [300]
DEVIATION_GRID = [9]

REPEATS_DEFAULT = 3
DEFAULT_SELECTION = "name CA and protein"


@dataclass(frozen=True)
class GridParams:
    gap_open: int
    gap_extend: int
    feature_weights: Tuple[float, ...]
    improve_alignment: bool
    md_level: str
    max_var_iters: int
    deviation: int

    def to_param_id(self) -> str:
        fw = ",".join(f"{w:g}" for w in self.feature_weights)
        return (
            f"gp({self.gap_open},{self.gap_extend})_"
            f"fw({fw})_"
            f"impr({int(self.improve_alignment)})_"
            f"md({self.md_level})_"
            f"mvi({self.max_var_iters})_"
            f"dev({self.deviation})"
        )


def iter_grid() -> Sequence[GridParams]:
    """Materialize the parameter grid into GridParams objects."""
    out = []
    for (gap_open, gap_extend) in GAP_PENALTIES_GRID:
        for feat_w in FEATURE_WEIGHTS_GRID:
            for improve in IMPROVE_ALIGNMENT_GRID:
                for md_level in MD_LEVEL_GRID:
                    for mvi in MAX_VAR_ITERS_GRID:
                        for dev in DEVIATION_GRID:
                            out.append(
                                GridParams(
                                    gap_open=gap_open,
                                    gap_extend=gap_extend,
                                    feature_weights=tuple(feat_w),
                                    improve_alignment=bool(improve),
                                    md_level=str(md_level),
                                    max_var_iters=int(mvi),
                                    deviation=int(dev),
                                )
                            )
    return out
