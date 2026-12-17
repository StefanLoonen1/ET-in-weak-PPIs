#!/usr/bin/env bash
# Re-run the whole pipeline: geometry -> PyMOL panels (sequential, one at a time) -> composites.
#   ./make_all.sh                 fast preview renders (1200x900, light antialiasing, 150 dpi composites)
#   QUALITY=final ./make_all.sh   final renders (2400x1800, antialiased, 300 dpi; ~4 min)
#   ./make_all.sh pooled          only the pooled figure (also: v1)
#   REGEN=1 ./make_all.sh         re-extract geometry.csv (otherwise reused if present)
set -euo pipefail
cd "$(dirname "$0")"
PY=~/miniforge3/envs/sci/bin/python
if [[ "${QUALITY:-draft}" == final ]]; then
  W=2400; H=1800; Q=""; export SAMPLED_DPI=300
else
  W=1200; H=900; Q="--draft"; export SAMPLED_DPI=150   # outlines need >=1200 px to stay thin
fi
R="$PY render_pymol.py --width $W --height $H $Q"
WHAT="${1:-all}"
mkdir -p panels
[[ -f geometry.csv && -z "${REGEN:-}" ]] || $PY extract_geometry.py
if [[ "$WHAT" == all || "$WHAT" == v1 ]]; then
$R --set dock --view dimer     --rep surface --out panels/A_dock_overview.png
$R --set dock --only-pass --view site_side --rep surface --half 50 --center 4 2 --out panels/B_dock_site.png
for c in nhq_open nhq_closed nsq_open; do
  $R --set md_$c --view site_side --rep surface --shade-reps --half 36 --center 2 14 --out panels/C_md_${c}.png
done
$R --set md --view dimer --rep surface --out panels/S_md_overview.png
$R --set md --view site_top --rep surface --half 36 --out panels/S_md_top_surface.png
fi
if [[ "$WHAT" == all || "$WHAT" == pooled ]]; then
# pooled version (docking one colour, MD one colour): separate publication panels in exports/
$R --set pooled --anchor fmn --view site_top --half 40 --site-marker --rep surface --transparent --out panels/P_fmn_top.png
$PY compose_pooled.py
fi
[[ "$WHAT" == all || "$WHAT" == v1 ]] && $PY compose_figure.py
rm -rf __pycache__
