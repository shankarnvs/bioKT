"""Render the ESMFold model of the MTBV8 construct to PNG, coloured by pLDDT.

Reads the Cα atoms of construct_esmfold.pdb (pLDDT is in the B-factor column) and draws the trace in 3D.
Colour scale: pLDDT >= 90 dark blue, 70-90 light blue, 50-70 yellow, < 50 orange.

Usage (repository root):
    python benchmarks/vaccine/structure3d/render_esmfold.py benchmarks/vaccine/structure3d
Outputs in the same folder: construct_esmfold_plddt.png, construct_esmfold_plddt_front.png
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Line3DCollection  # noqa: E402

BINS = [(90, "#0053d6", "pLDDT >= 90"), (70, "#65cbf3", "70-90"), (50, "#ffdb13", "50-70"), (-1, "#ff7d45", "< 50")]


def load(folder):
    xyz, plddt = [], []
    for line in (Path(folder) / "construct_esmfold.pdb").read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            plddt.append(float(line[60:66]))
    return np.array(xyz), np.array(plddt)


def colour_for(v):
    for threshold, colour, _ in BINS:
        if v >= threshold:
            return colour
    return BINS[-1][1]


def draw(ax, coords, plddt, elev, azim, title):
    segments = np.stack([coords[:-1], coords[1:]], axis=1)
    colours = [colour_for(v) for v in plddt[:-1]]
    ax.add_collection3d(Line3DCollection(segments, colors=colours, linewidths=2.2))
    ax.scatter(*coords[0], s=60, c="green", marker="^")
    ax.scatter(*coords[-1], s=60, c="black", marker="s")
    lo, hi = coords.min(axis=0), coords.max(axis=0)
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


def legend(fig):
    handles = [plt.Line2D([0], [0], color=c, lw=3, label=l) for _, c, l in BINS]
    fig.legend(handles=handles, loc="lower center", ncol=4)


def main():
    folder = Path(sys.argv[1])
    coords, plddt = load(folder)
    title = "MTBV8 construct: ESMFold model (933 residues), coloured by pLDDT"

    fig = plt.figure(figsize=(14, 7), dpi=200)
    ax1 = fig.add_subplot(121, projection="3d")
    ax2 = fig.add_subplot(122, projection="3d")
    draw(ax1, coords, plddt, 20, -60, "Front view")
    draw(ax2, coords, plddt, 20, 30, "Side view")
    legend(fig)
    fig.suptitle(title)
    fig.savefig(folder / "construct_esmfold_plddt.png", bbox_inches="tight")
    plt.close(fig)

    fig = plt.figure(figsize=(8, 8), dpi=200)
    ax = fig.add_subplot(111, projection="3d")
    draw(ax, coords, plddt, 20, -60, title)
    legend(fig)
    fig.savefig(folder / "construct_esmfold_plddt_front.png", bbox_inches="tight")
    plt.close(fig)
    print("wrote", folder / "construct_esmfold_plddt.png")


if __name__ == "__main__":
    main()
