"""Common layout of the 2D-study figures; colours and header/footer come from ../../analysis/style.py."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "analysis"))
from style import INK, INK2, GRID, BLUE, ORANGE, apply, header, footer   # noqa: E402,F401

apply()
plt.rcParams.update({"font.size": 11, "axes.titlesize": 12.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
                     "axes.labelsize": 11, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "xtick.labelsize": 10, "ytick.labelsize": 10, "axes.grid": True, "grid.color": GRID,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "legend.fontsize": 11, "savefig.dpi": 200})


def figure(rows, cols, height, title, subtitle, foot, width=13.0, **kw):
    """Grid of panels with the project header and footer and one legend row between header and panels."""
    fig, ax = plt.subplots(rows, cols, figsize=(width, height), **kw)
    fig.subplots_adjust(left=0.065, right=0.975, top=1 - 2.0 / height, bottom=1.15 / height,
                        wspace=0.27, hspace=0.42)
    header(fig, title, subtitle)
    footer(fig, foot)
    return fig, ax


def legend(fig, ax):
    h = fig.get_figheight()
    fig.legend(*ax.get_legend_handles_labels(), loc="center", bbox_to_anchor=(0.5, 1 - 1.38 / h), ncol=4)
