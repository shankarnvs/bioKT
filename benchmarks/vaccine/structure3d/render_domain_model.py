"""Render the whole-construct domain model (C-alpha trace) to PNG, front and side views.

Colours show what each residue is in the model, not a prediction confidence:
  HBHA adjuvant (confident run)       blue
  epitope in a confident run          green
  free residue (linker, PADRE, tag,
  or low-confidence epitope)          grey
Reads construct_domain_model.pdb and residues.tsv from the folder given on the command line.

Usage (repository root):
    python benchmarks/vaccine/structure3d/render_domain_model.py benchmarks/vaccine/structure3d/domain_model_esmfold_hbha
Outputs in the same folder: construct_domain_model_front.png, construct_domain_model_side.png
"""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Line3DCollection  # noqa: E402

COLOURS = {"hbha": "#1f77b4", "epitope": "#2ca02c", "free": "#9e9e9e"}
LABELS = {"hbha": "HBHA adjuvant (confident run)", "epitope": "epitope in a confident run",
          "free": "free residue (linker, PADRE, tag, low-confidence epitope)"}


def load(folder):
    rows = list(csv.DictReader(open(folder / "residues.tsv", encoding="utf-8"), delimiter="\t"))
    coords = np.array([[float(r["x"]), float(r["y"]), float(r["z"])] for r in rows])
    kind = []
    for r in rows:
        if r["rigid_group"] == "-1":
            kind.append("free")
        elif r["segment"] == "HBHA":
            kind.append("hbha")
        else:
            kind.append("epitope")
    return coords, kind


def draw(ax, coords, kind, elev, azim, title):
    segs = np.stack([coords[:-1], coords[1:]], axis=1)
    colours = [COLOURS[kind[i + 1]] for i in range(len(coords) - 1)]
    ax.add_collection3d(Line3DCollection(segs, colors=colours, linewidths=2.0))
    ax.scatter(*coords[0], color="black", s=40, label="N-terminus")
    ax.scatter(*coords[-1], color="black", marker="s", s=40, label="C-terminus")
    span = (coords.max(axis=0) - coords.min(axis=0)).max() / 2
    mid = (coords.max(axis=0) + coords.min(axis=0)) / 2
    for setter, c in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), mid):
        setter(c - span, c + span)
    ax.view_init(elev=elev, azim=azim)
    ax.set_title(title)
    # coordinate frame: units are angstroms; the model is centred on its centroid (origin = centroid)
    ax.set_xlabel("x (Å)", fontsize=8)
    ax.set_ylabel("y (Å)", fontsize=8)
    ax.set_zlabel("z (Å)", fontsize=8)
    ax.tick_params(labelsize=6)
    ax.grid(True)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor((0.96, 0.96, 0.96, 1.0))
        axis.pane.set_edgecolor((0.7, 0.7, 0.7, 1.0))
    # origin marker: the centroid of the model
    ax.scatter(0, 0, 0, color="red", marker="+", s=80, label="origin (centroid)")


def save_single(coords, kind, elev, azim, title, path):
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(111, projection="3d")
    draw(ax, coords, kind, elev, azim, title)
    handles = [plt.Line2D([0], [0], color=COLOURS[k], lw=3, label=LABELS[k]) for k in ("hbha", "epitope", "free")]
    handles.append(plt.Line2D([0], [0], color="red", marker="+", ls="", label="origin (centroid)"))
    ax.legend(handles=handles, loc="upper left", fontsize=8, frameon=False)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main():
    folder = Path(sys.argv[1])
    coords, kind = load(folder)
    title = f"MTBV8 whole-construct domain model ({len(coords)} residues)"
    save_single(coords, kind, 20, 35, title + "\nfront", folder / "construct_domain_model_front.png")
    save_single(coords, kind, 20, 120, title + "\nside", folder / "construct_domain_model_side.png")
    print("wrote", folder / "construct_domain_model_front.png", folder / "construct_domain_model_side.png")


if __name__ == "__main__":
    main()
