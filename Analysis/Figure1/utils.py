"""
utils.py — Figure 1 shared constants and colour palettes
=========================================================

Centralises every constant that is shared across cells or panels in
Figure1.ipynb so that the notebook itself contains only data-loading
calls, variable assignments, and plotting calls.

Contents
--------
- METHOD_POOL   : maps fine-grained prediction-method labels to display groups
- METHOD_ORDER  : canonical left-to-right order for the RMSD scatter (1B)
- PLOT_COLORS   : open / closed conformation colours for panel 1B
- OFFSET        : horizontal jitter offset between open/closed groups (1B)
- JITTER        : per-point random jitter half-width (1B)
- TOOL_COLORS   : per-docking-tool colours for panel 1D (uses OKABE_ITO palette)
- OKABE_ITO     : re-exported from the project's shared constants module
"""

from IspG.WP0_clean.Analysis.scripts.shared.constants import OKABE_ITO  # noqa: F401

# ---------------------------------------------------------------------------
# Panel 1B — Cα RMSD scatter
# ---------------------------------------------------------------------------

# Map fine-grained method labels produced by rmsd_structure_comparison.py to
# the display groups shown on the x-axis.  Template variants of the same tool
# are pooled into one group.
METHOD_POOL: dict[str, str] = {
    "AlphaFold3":          "AF3",
    "Boltz2_notemplated":  "Boltz2",
    "Boltz2_2y0f":         "Boltz2",
    "Boltz2_4g9p":         "Boltz2",
    "Chai1":               "Chai1",
    "Robetta_notemplated": "Robetta",
    "Robetta_2y0f":        "Robetta",
    "Robetta_4g9p":        "Robetta",
    "Homology_open":       "MODELLER",
    "Homology_closed":     "MODELLER",
}

# Canonical display order for the RMSD scatter x-axis
METHOD_ORDER: list[str] = ["MODELLER", "AF3", "Boltz2", "Chai1", "Robetta"]

# Colours for open (2y0f) and closed (4g9p) conformations
PLOT_COLORS: dict[str, str] = {
    "open":   "#56B4E9",
    "closed": "#E69F00",
}

# Horizontal offset between open and closed point clouds (in x-axis units)
OFFSET: float = 0.25

# Half-width of per-point uniform random jitter (in x-axis units)
JITTER: float = 0.04

# ---------------------------------------------------------------------------
# Panel 1D — Docking filter
# ---------------------------------------------------------------------------

# Per-tool colours drawn from the Okabe-Ito colour-blind-safe palette
TOOL_COLORS: dict[str, str] = {
    "Boltz2":       OKABE_ITO["bluish_green"],
    "Chai1":        OKABE_ITO["reddish_purple"],
    "ZDOCK_open":   OKABE_ITO["sky"],
    "ZDOCK_closed": OKABE_ITO["orange"],
    "HDOCK_open":   OKABE_ITO["vermillion"],
    "HDOCK_closed": OKABE_ITO["blue"],
}
