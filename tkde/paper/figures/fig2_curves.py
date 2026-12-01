"""Figure 2 (default script): Threshold selection on real rows.
Writes figures/fig2_curves.pdf and figures/fig2_curves.png (side-by-side narrow zoom layout, Option B).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig2_curves_B import draw_fig2_B  # noqa: E402

OUT_STEM = Path(__file__).resolve().parents[1] / "figures" / "fig2_curves"

if __name__ == "__main__":
    draw_fig2_B(OUT_STEM)
