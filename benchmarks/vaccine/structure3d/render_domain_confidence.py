"""Render the whole-construct domain model coloured by confidence: blue = high, red = low.

Colour is the source AlphaFold or ESMFold pLDDT of each residue (0-100, colour bar shown). Residues with no
source value (linkers, PADRE, His6 tag) have no confidence and are drawn in grey, not as low confidence.
Reads residues.tsv from the folder given on the command line.

Usage (repository root):
    python benchmarks/vaccine/structure3d/render_domain_confidence.py <model folder>
Outputs in the same folder: construct_domain_confidence_front.png, construct_domain_confidence_side.png
"""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Line3DCollection  # noqa: E402

CMAP = plt.cm.coolwarm_r  # low values red, high values blue
GREY = "#9e9e9e"
NORM = Normalize(vmin=0, vmax=100)


def load(folder):
    rows = list(csv.DictReader(open(folder / "residues.tsv", encoding="utf-8"), delimiter="\t"))
    coords = np.array([[float(r["x"]), float(r["y"]), float(r["z"])] for r in rows])
    plddt = [float(r["source_plddt"]) if r["segment"] != "linker_or_tag" else None for r in rows]
    return coords, plddt


def colour_of(v):
    return GREY if v is None else CMAP(NORM(v))


def draw(ax, coords, plddt, elev, azim, title):
    segs = np.stack([coords[:-1], coords[1:]], axis=1)
    colours = [colour_of(plddt[i + 1]) for i in range(len(coords) - 1)]
    ax.add_collection3d(Line3DCollection(segs, colors=colours, linewidths=2.2))
    ax.scatter(*coords[0], color="black", s=40)
    ax.scatter(*coords[-1], color="black", marker="s", s=40)
    span = (coords.max(axis=0) - coords.min(axis=0)).max() / 2
    mid = (coords.max(axis=0) + coords.min(axis=0)) / 2
    for setter, c in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), mid):
        setter(c - span, c + span)
    ax.view_init(elev=elev, azim=azim)
    ax.set_title(title)
    ax.set_xlabel("x (Å)", fontsize=8)
    ax.set_ylabel("y (Å)", fontsize=8)
    ax.set_zlabel("z (Å)", fontsize=8)
    ax.tick_params(labelsize=6)
    ax.grid(True)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor((0.96, 0.96, 0.96, 1.0))
        axis.pane.set_edgecolor((0.7, 0.7, 0.7, 1.0))


def save(coords, plddt, elev, azim, title, path):
    fig = plt.figure(figsize=(7.5, 7))
    ax = fig.add_subplot(111, projection="3d")
    draw(ax, coords, plddt, elev, azim, title)
    sm = plt.cm.ScalarMappable(norm=NORM, cmap=CMAP)
    sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, shrink=0.5, pad=0.08)
    cb.set_label("source pLDDT (blue high, red low)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    fig.text(0.02, 0.02, "grey: linker, PADRE, His6 tag (no source confidence)", fontsize=7)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main():
    folder = Path(sys.argv[1])
    coords, plddt = load(folder)
    title = f"MTBV8 domain model, confidence ({len(coords)} residues)"
    save(coords, plddt, 20, 35, title + "\nfront", folder / "construct_domain_confidence_front.png")
    save(coords, plddt, 20, 120, title + "\nside", folder / "construct_domain_confidence_side.png")
    print("wrote", folder / "construct_domain_confidence_front.png", folder / "construct_domain_confidence_side.png")


if __name__ == "__main__":
    main()
