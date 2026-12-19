"""Render the MTBV8 C-alpha model to PNG images with matplotlib.

Reads construct_ca_model.json (written by build_ca_model.py) and draws the Cα trace as a 3D line,
coloured by the predicted secondary structure: helix red, strand blue, coil grey. Two views are
exported: a front view and a side view, plus a combined figure.

Usage (repository root):
    python benchmarks/vaccine/structure3d/render_ca_model.py benchmarks/vaccine/structure3d
Outputs in the same folder: construct_ca_model_front.png, construct_ca_model_side.png, construct_ca_model.png
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Line3DCollection  # noqa: E402

COLOURS = {"H": "#d62728", "E": "#1f77b4", "C": "#9e9e9e"}
LABELS = {"H": "helix", "E": "strand", "C": "coil"}


def load(folder):
    data = json.loads((Path(folder) / "construct_ca_model.json").read_text())
    coords = np.array(data["coords"], dtype=float)
    ss = data["ss_pred"]
    return coords, ss


def draw(ax, coords, ss, elev, azim, title):
    segments = np.stack([coords[:-1], coords[1:]], axis=1)
    # colour each bond by the residue at its start
    colours = [COLOURS[s] for s in ss[:-1]]
    ax.add_collection3d(Line3DCollection(segments, colors=colours, linewidths=2.0))
    for key, colour in COLOURS.items():
        mask = np.array([s == key for s in ss])
        if mask.any():
            ax.scatter(coords[mask, 0], coords[mask, 1], coords[mask, 2], s=4, c=colour)
    # mark the N- and C-termini
    ax.scatter(*coords[0], s=60, c="green", marker="^", label="N-terminus")
    ax.scatter(*coords[-1], s=60, c="black", marker="s", label="C-terminus")
    lo = coords.min(axis=0)
    hi = coords.max(axis=0)
    centre = (lo + hi) / 2
    half = (hi - lo).max() / 2 * 1.05
    ax.set_xlim(centre[0] - half, centre[0] + half)
    ax.set_ylim(centre[1] - half, centre[1] + half)
    ax.set_zlim(centre[2] - half, centre[2] + half)
    ax.view_init(elev=elev, azim=azim)
    ax.set_title(title)
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    ax.set_zlabel("z (Å)")


def save_single(coords, ss, elev, azim, title, path):
    fig = plt.figure(figsize=(8, 8), dpi=200)
    ax = fig.add_subplot(111, projection="3d")
    draw(ax, coords, ss, elev, azim, title)
    legend_handles = [plt.Line2D([0], [0], color=c, lw=3, label=LABELS[k]) for k, c in COLOURS.items()]
    ax.legend(handles=legend_handles, loc="upper left")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main():
    folder = Path(sys.argv[1])
    coords, ss = load(folder)
    title = "MTBV8 construct: Cα model (933 residues)"
    save_single(coords, ss, 20, -60, title + " front", folder / "construct_ca_model_front.png")
    save_single(coords, ss, 20, 30, title + " side", folder / "construct_ca_model_side.png")

    fig = plt.figure(figsize=(14, 7), dpi=200)
    ax1 = fig.add_subplot(121, projection="3d")
    ax2 = fig.add_subplot(122, projection="3d")
    draw(ax1, coords, ss, 20, -60, "Front view")
    draw(ax2, coords, ss, 20, 30, "Side view")
    handles = [plt.Line2D([0], [0], color=c, lw=3, label=LABELS[k]) for k, c in COLOURS.items()]
    fig.legend(handles=handles, loc="lower center", ncol=3)
    fig.suptitle(title + " (coloured by predicted secondary structure)")
    fig.savefig(folder / "construct_ca_model.png", bbox_inches="tight")
    plt.close(fig)
    print("wrote", folder / "construct_ca_model.png")


if __name__ == "__main__":
    main()
