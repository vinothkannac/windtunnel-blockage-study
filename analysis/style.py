"""Shared look of all figures and the video: palette, fonts, header and footer.

I keep this in one place so a colour means the same thing everywhere.  The categorical colours follow a
fixed slot order (blue, orange, aqua, violet) chosen for good separation under colour-vision deficiency;
text always uses the ink colours and never the series colour, with a coloured key mark next to it instead.
"""
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

INK, INK2, GRID, SURFACE = "#191919", "#666666", "#e3e3e3", "#ffffff"
BLUE, ORANGE, AQUA, VIOLET = "#257de0", "#f47230", "#00b894", "#6a4ce2"
PART_COLOR = {"fuselage": "#c9d3dc", "wing": BLUE, "htail": ORANGE, "vtail": VIOLET, "sting": "#8a8a8a"}
PART_LABEL = {"fuselage": "Fuselage", "wing": "Wing (NACA 2412, 25° sweep)", "htail": "Horizontal tail",
              "vtail": "Vertical tail", "sting": "Sting and support boom"}


def apply():
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "text.color": INK})


def header(fig, title, subtitle):
    h = fig.get_figheight()                      # offsets in inches, so short figures do not overlap
    y = lambda inches: 1 - inches / h
    fig.text(0.035, y(0.40), title, fontsize=19, fontweight="bold", ha="left", va="top", color=INK)
    fig.text(0.035, y(0.80), subtitle, fontsize=11, ha="left", va="top", color=INK2)
    fig.add_artist(Line2D([0.035, 0.965], [y(1.09)] * 2, color=GRID, lw=1.2, transform=fig.transFigure))


def footer(fig, text):
    h = fig.get_figheight()
    fig.add_artist(Line2D([0.035, 0.965], [0.50 / h] * 2, color=GRID, lw=1.0, transform=fig.transFigure))
    fig.text(0.035, 0.31 / h, text, fontsize=8.5, ha="left", va="center", color=INK2)


def clean_axes(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(color=GRID, lw=0.8)
    ax.tick_params(colors=INK2, labelsize=9)
