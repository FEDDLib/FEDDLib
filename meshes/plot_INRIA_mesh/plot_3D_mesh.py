#!/usr/bin/env python3
"""
Plot the surface of a 3D ASCII .mesh file with its stored flags.

Written by OpenAI Codex (GPT-6.2 Sol)
"""

import argparse
from collections import Counter
from itertools import combinations
from math import isfinite
from pathlib import Path

from plot_2D_mesh import read_mesh


DEFAULT_CONFIRM_ABOVE = 10_000


def indexed_entities(rows, vertex_count):
    """Yield sorted, zero-based vertex indices and the stored flag for each row."""
    for row in rows:
        nodes = tuple(sorted(int(value) - 1 for value in row[:-1]))
        if nodes[0] < 0 or nodes[-1] >= vertex_count:
            raise ValueError("mesh contains an out-of-range vertex index")
        if len(set(nodes)) != len(nodes):
            raise ValueError("mesh entity contains a repeated vertex index")
        yield nodes, int(row[-1])


def extract_surface(sections, vertex_count):
    """Map each exterior triangle to its stored flag, if one is available."""
    triangle_flags = dict(indexed_entities(sections.get("Triangles", []), vertex_count))
    tetrahedra = sections.get("Tetrahedra")
    if not tetrahedra:
        return triangle_flags

    # Sorting the vertex indices makes a shared face match in both tetrahedra.
    incidences = Counter(
        face
        for nodes, _ in indexed_entities(tetrahedra, vertex_count)
        for face in combinations(nodes, 3)
    )
    return {face: triangle_flags.get(face) for face, count in incidences.items() if count == 1}


def confirm_display(face_count):
    try:
        answer = input(
            f"The surface has {face_count:,} triangles. "
            "Displaying and rotating it may be slow. Display it anyway? [y/N] "
        )
    except EOFError:
        return False
    return answer.strip().lower() in {"y", "yes"}


def draw_surface(path, output, coordinates, vertex_flags, surface, edge_flags, volume_flags):
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection

    surface_nodes = sorted({node for face in surface for node in face})
    surface_coordinates = [coordinates[node] for node in surface_nodes]
    face_flags = {flag for flag in surface.values() if flag is not None}
    line_flags = set(edge_flags.values())
    node_flags = {vertex_flags[node] for node in surface_nodes}
    flags = sorted(face_flags | line_flags | node_flags)
    if len(flags) <= 10:
        palette = plt.get_cmap("tab10")
    elif len(flags) <= 20:
        palette = plt.get_cmap("tab20")
    else:
        palette = plt.get_cmap("hsv", len(flags))
    colors = {flag: palette(index) for index, flag in enumerate(flags)}

    figure = plt.figure(figsize=(11, 7), constrained_layout=True)
    try:
        axes = figure.add_subplot(projection="3d")
        axes.add_collection3d(Poly3DCollection(
            [[coordinates[node] for node in face] for face in surface],
            facecolors=[to_rgba(colors.get(flag, "0.85"), 0.55) for flag in surface.values()],
            edgecolors="0.35", linewidths=0.4,
        ))
        if edge_flags:
            axes.add_collection3d(Line3DCollection(
                [[coordinates[node] for node in edge] for edge in edge_flags],
                colors=[colors[flag] for flag in edge_flags.values()], linewidths=2,
            ))
        x, y, z = zip(*surface_coordinates)
        axes.scatter(
            x, y, z, c=[colors[vertex_flags[node]] for node in surface_nodes],
            s=12, edgecolors="black", linewidths=0.35, depthshade=False,
        )
        axes.auto_scale_xyz(x, y, z)
        limits = (axes.get_xlim3d(), axes.get_ylim3d(), axes.get_zlim3d())
        axes.set_box_aspect([high - low for low, high in limits])
        axes.set(title=path.name, xlabel="x", ylabel="y", zlabel="z")

        handles = [
            Line2D(
                [], [], color=colors[flag], label=str(flag),
                linestyle="-" if flag in line_flags else "None",
                marker="o" if flag in node_flags else None,
                markeredgecolor="black", markersize=5,
            )
            if flag in line_flags or flag in node_flags
            else Patch(facecolor=colors[flag], label=str(flag))
            for flag in flags
        ]
        handles.extend(
            Line2D([], [], linestyle="None", marker="None", label=f"Volume flag {flag}")
            for flag in sorted(volume_flags)
        )
        axes.legend(handles=handles, title="Stored flags", loc="upper left", bbox_to_anchor=(1, 1))

        if output is None:
            plt.show()
        else:
            figure.savefig(output, dpi=180)
    finally:
        plt.close(figure)


def plot_mesh(path, output, confirm_above=DEFAULT_CONFIRM_ABOVE):
    header, sections = read_mesh(path)
    if header.get("Dimension") != 3:
        raise ValueError("expected a Dimension 3 mesh")
    vertices = sections.get("Vertices")
    if not vertices:
        raise ValueError("expected a nonempty Vertices section")
    coordinates = [tuple(map(float, row[:3])) for row in vertices]
    if not all(isfinite(value) for point in coordinates for value in point):
        raise ValueError("vertex coordinates must be finite")
    surface = extract_surface(sections, len(vertices))
    if not surface:
        raise ValueError("mesh has no surface triangles")

    print("Numer of surface elements: ", len(surface))
    if output is None and len(surface) > confirm_above and not confirm_display(len(surface)):
        print("Plot cancelled.")
        return

    edge_flags = dict(indexed_entities(sections.get("Edges", []), len(vertices)))
    if edge_flags:
        surface_edges = {edge for face in surface for edge in combinations(face, 2)}
        edge_flags = {edge: flag for edge, flag in edge_flags.items() if edge in surface_edges}
    vertex_flags = [int(row[-1]) for row in vertices]
    volume_flags = {int(row[-1]) for row in sections.get("Tetrahedra", [])}
    draw_surface(path, output, coordinates, vertex_flags, surface, edge_flags, volume_flags)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path, help="FEDDLib or Gmsh ASCII .mesh file")
    parser.add_argument("-o", "--output", type=Path, help="save an image instead of opening a window")
    parser.add_argument(
        "--confirm-above", type=int, default=DEFAULT_CONFIRM_ABOVE, metavar="TRIANGLES",
        help="ask before displaying surfaces with more triangles than this (default: %(default)s)",
    )
    args = parser.parse_args()
    if args.confirm_above < 0:
        parser.error("--confirm-above must be nonnegative")
    try:
        plot_mesh(args.mesh, args.output, args.confirm_above)
    except (OSError, ValueError, ImportError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
