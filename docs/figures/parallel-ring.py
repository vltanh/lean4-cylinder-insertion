"""Draw the cross-section and normalized axes of the regular eight-ring."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")

from matplotlib import pyplot as plt
from matplotlib.patches import Circle, Polygon


INK = "#233746"
GOLD = "#edbd76"
CREAM = "#faebd6"
TEAL = "#91c7c2"
PALE_TEAL = "#e8f3f1"


def main():
    angles = np.pi / 8 + np.arange(8) * np.pi / 4
    feet = np.column_stack((np.cos(angles), np.sin(angles)))
    highlighted = (1, 2)
    s = np.sin(np.pi / 8)
    radius = s / (1 - s)
    centers = (1 + radius) * feet

    fig, (ring, normalized) = plt.subplots(1, 2, figsize=(10.8, 4.38))
    fig.subplots_adjust(left=0.08, right=0.92, top=0.92, bottom=0.21, wspace=0.42)

    ring.add_patch(Circle((0, 0), 1, facecolor="white", edgecolor=INK, linewidth=1.8))
    for index, center in enumerate(centers):
        fill = GOLD if index in highlighted else CREAM
        ring.add_patch(Circle(center, radius, facecolor=fill, edgecolor=INK, linewidth=1.55))
    ring.text(0, 0, "Unit ball", color=INK, ha="center", va="center", fontsize=12)
    ring.set(xlim=(-2.33, 2.33), ylim=(-2.33, 2.33), aspect="equal")

    normalized.add_patch(Circle((0, 0), 1, facecolor="white", edgecolor=INK, linewidth=1.8))
    normalized.add_patch(Polygon(feet, facecolor=PALE_TEAL, edgecolor=INK, linewidth=1.3))
    chord = feet[list(highlighted)]
    normalized.plot(*chord.T, color=TEAL, linewidth=5.5, solid_capstyle="round", zorder=3)
    normalized.scatter(*feet.T, s=28, color=INK, zorder=4)
    normalized.text(0, 0.62, r"$d=2\sin(\pi/8)$", color=INK,
                    ha="center", va="center", fontsize=13)
    normalized.set(xlim=(-1.07, 1.07), ylim=(-1.07, 1.07), aspect="equal")

    for ax, caption in [(ring, "Parallel eight-ring"), (normalized, "Normalized axes")]:
        ax.set_axis_off()
        x = ax.get_position().x0 + ax.get_position().width / 2
        fig.text(x, 0.1, caption, color=INK, ha="center", va="center", fontsize=18)

    fig.savefig(Path(__file__).with_suffix(".png"), dpi=150, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
