"""One visual system for every plotted figure in this repository.

Deliberately matplotlib rather than Manim. The six Manim scenes are animated pedagogy
and stay as they are, but the extension's results are quantitative -- error bars, log
axes, measured thresholds -- and the written report wants vector PDFs, not mp4s. So
those figures are written directly into figures/ by `save` below, and
`make_figures.py`, which copies Manim's output, does not touch them.

Each figure is written twice: .pdf for LaTeX and .png for RESULTS.md on GitHub.

Importing this module sets the Agg backend and the rcParams. That is a side effect,
and it is the point: a plotting module imports this and inherits the whole look
rather than re-choosing any of it. Nothing about the colour scheme is duplicated
anywhere else.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIGURES = Path(__file__).parent / "figures"

# Colours. Ordered physical parameters (light intensity, the persistence threshold)
# get a single-hue ordinal ramp, light to dark, because they encode magnitude and the
# reader should be able to rank the series without consulting the legend. Series
# identity that is not ordered gets two categorical hues. Both sets were checked with
# the data-visualisation palette validator: the ramps pass monotone-lightness,
# adjacent dL and light-end contrast, and the categorical pair passes CVD separation.
# The categorical orange sits below 3:1 against white, so wherever it carries identity
# the series are separated by marker shape as well as by hue: identity never rests on
# colour alone, which is what the rule actually asks for.
CAT = ("#257de0", "#f47230")
RAMP5 = ("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e")
RAMP3 = ("#84b9f3", "#257de0", "#0e3d7e")
INK = "#191919"
INK2 = "#666666"
GRID = "#d8d8d8"

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "font.size": 9,
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "axes.edgecolor": INK2,
    "axes.labelcolor": INK,
    "axes.linewidth": 0.8,
    "axes.titlesize": 10,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.5,
    "grid.alpha": 0.9,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.frameon": False,
    "legend.fontsize": 8,
    "lines.linewidth": 1.6,
    "lines.markersize": 5.5,
})


def save(fig: plt.Figure, stem: str) -> None:
    FIGURES.mkdir(exist_ok=True)
    for suffix in ("pdf", "png"):
        fig.savefig(FIGURES / f"{stem}.{suffix}")
    plt.close(fig)
    print(f"  wrote figures/{stem}.pdf and .png")
