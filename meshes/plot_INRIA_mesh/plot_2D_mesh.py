#!/usr/bin/env python3
"""
Plot a 2D ASCII .mesh file with the stored edge and vertex flags.

Written by OpenAI Codex (GPT-6.2 Sol).
"""

import argparse
from pathlib import Path


ENTITY_WIDTHS = {"Edges": 3, "Triangles": 4, "Tetrahedra": 5}


def read_mesh(input_path: Path):
    """Read the header and simplex sections of an ASCII MESH file."""
    header = {}
    sections = {}

    with input_path.open(encoding="utf-8-sig") as source:
        lines = (fields for line in source if (fields := line.partition("#")[0].split()))
        try:
            for keyword, *values in lines:
                if keyword == "End":
                    break
                if keyword not in {"MeshVersionFormatted", "Dimension", "Vertices", *ENTITY_WIDTHS}:
                    raise ValueError(f"unsupported MESH keyword {keyword!r}")
                value, = values or next(lines)
                if keyword in {"MeshVersionFormatted", "Dimension"}:
                    if keyword in header:
                        raise ValueError(f"duplicate {keyword} header")
                    header[keyword] = int(value)
                    continue
                if keyword in sections:
                    raise ValueError(f"duplicate {keyword} section")
                if header.get("Dimension") not in (2, 3):
                    raise ValueError("expected Dimension 2 or Dimension 3 before mesh data")
                widths = (ENTITY_WIDTHS[keyword],) if keyword != "Vertices" else (
                    (3, 4) if header["Dimension"] == 2 else (4,)
                )
                count = int(value)
                if count < 0:
                    raise ValueError(f"negative count in {keyword}")
                rows = []
                for _ in range(count):
                    row = next(lines)
                    if len(row) not in widths:
                        raise ValueError(f"wrong number of fields in {keyword} row {len(rows) + 1}")
                    rows.append(row)
                sections[keyword] = rows
        except StopIteration:
            raise ValueError("unexpected end of MESH data") from None

    if header.get("MeshVersionFormatted") not in (1, 2):
        raise ValueError("expected an ASCII MESH file with version 1 or 2")
    return header, sections


def plot_mesh(path, output):
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D

    header, sections = read_mesh(path)
    vertices = sections.get("Vertices")
    triangles = sections.get("Triangles")
    if not vertices or not triangles:
        raise ValueError("expected nonempty Vertices and Triangles sections")
    if sections.get("Tetrahedra") or (
        header["Dimension"] == 3 and any(float(row[2]) != 0 for row in vertices)
    ):
        raise ValueError("expected a 2D triangle mesh or a planar mesh at z = 0")

    coordinates = np.array([row[:2] for row in vertices], dtype=float)
    vertex_flags = np.array([int(row[-1]) for row in vertices])
    triangle_nodes = np.array([row[:3] for row in triangles], dtype=int) - 1
    edge_rows = np.array(sections.get("Edges", []), dtype=int).reshape(-1, 3)
    edge_nodes = edge_rows[:, :2] - 1
    edge_flags = edge_rows[:, 2]
    for connectivity in (triangle_nodes, edge_nodes):
        if np.any((connectivity < 0) | (connectivity >= len(vertices))):
            raise ValueError("mesh contains an out-of-range vertex index")

    boundary_nodes = np.zeros(len(vertices), dtype=bool)
    boundary_nodes[edge_nodes.ravel()] = True
    flags = np.union1d(edge_flags, vertex_flags)
    if len(flags) <= 10:
        palette = plt.get_cmap("tab10")
    elif len(flags) <= 20:
        palette = plt.get_cmap("tab20")
    else:
        palette = plt.get_cmap("hsv", len(flags))
    colors = {flag: palette(index) for index, flag in enumerate(flags)}

    figure, axes = plt.subplots(figsize=(11, 6), constrained_layout=True)
    axes.triplot(*coordinates.T, triangle_nodes, color="0.82", linewidth=0.5, zorder=1)
    axes.add_collection(LineCollection(
        coordinates[edge_nodes], colors=[colors[flag] for flag in edge_flags],
        linewidths=2.5, zorder=2,
    ))
    axes.scatter(
        *coordinates.T, c=[colors[flag] for flag in vertex_flags],
        s=np.where(boundary_nodes, 28, 8), edgecolors="black", linewidths=0.35, zorder=3,
    )
    handles = [
        Line2D(
            [], [], color=colors[flag], label=str(flag),
            linestyle="-" if flag in edge_flags else "None",
            marker="o" if flag in vertex_flags else "None",
            markeredgecolor="black", markersize=5,
        )
        for flag in flags
    ]
    axes.legend(handles=handles, title="Stored flags", loc="upper left", bbox_to_anchor=(1, 1))
    axes.set(title=path.name, xlabel="x", ylabel="y", aspect="equal")

    if output is None:
        plt.show()
    else:
        figure.savefig(output, dpi=180)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path, help="FEDDLib or Gmsh ASCII .mesh file")
    parser.add_argument("-o", "--output", type=Path, help="save an image instead of opening a window")
    args = parser.parse_args()
    try:
        plot_mesh(args.mesh, args.output)
    except (OSError, ValueError, ImportError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
