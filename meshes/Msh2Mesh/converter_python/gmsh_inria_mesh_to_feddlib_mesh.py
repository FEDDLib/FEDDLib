#!/usr/bin/env python3
"""Convert a Gmsh exported ASCII INRIA .mesh file with linear elements to FEDDLib's mesh format.

Usage: python3 gmsh_inria_mesh_to_feddlib_mesh.py input.mesh output.mesh

This script replaces the mesh vertex flags with the mesh element flags.

Scenario: 
If a .mesh file was exported with the Gmsh geo file command 
"Mesh.SaveElementTagType = 2", the element flags will contain "physical" tags,
and the vertex flags will contain "elementary" tags.
The script replaces Gmsh elementary mesh tags stored in the vertex flags with
Gmsh physical mesh tags stored in the element flags.

Example:
  Assumption:
  * 2D geometry
  * Gmsh elementary mesh tags are stored in the vertex flags.
  * Gmsh physical mesh tags are stored in the element flags.
  If a wall is made up of 4 line segments, the original mesh file has 4 elementary tags.
  But the wall is only one physical thing with one physical tag.
  This information is also encoded in the mesh file (in the element flags, but not in the vertex flags).
  This script replaces the elementary tags of the vertices with the physical tags.

Element types (linear P and Q elements):
  edge:    Edges
  surface: Triangles, Quadrilaterals
  volume:  Tetrahedra, Hexahedra
FEDDLib's mesh reader currently reads only Edges, Triangles and Tetrahedra.

Vertex flags are assigned by dimension: first, every vertex gets the tags of the
volume elements it belongs to, then the tags of its surface elements, and finally
the tags of its edge elements, each overwriting the previous ones. 
If there are multiple elements of the same dimension that share a vertex, 
the tags are written from the largest tag to the smallest tag, so the smallest
tag wins. A vertex that belongs to no element receives the flag -1.

With --no-dimension-order, the dimension is ignored instead: every vertex gets
the smallest tag of all elements (edge, surface, and volume) that contain it.

Checks (FEDDLib treats a vertex as a boundary vertex if its flag is smaller
than the volume ID, the tag of the volume elements):
* Every volume element tag must be larger than every edge and surface element tag.
  (In 2D, the surface elements are the volume elements.)
* Every vertex must belong to at least one element.
If a check fails, the output file is still written, the problems are listed
at the end, and the exit code is 1.

Note:
Elementary tags stored in the flags of vertices cannot reliably be attributed to
a specific element. A corner vertex may not store a surface element's tag but that
of a volume element. One must assume that a vertex receives any tag of the
elements that share this vertex.

Use --tag ELEMENT:OLD=NEW to change (physical) element tags before the vertex flags are assigned.
Afterwards, these element tags will also be written to the vertex flags.
ELEMENT is one of edge, surface, or volume (the element types above). OLD is a tag
as it appears in the input file, NEW is the tag to write instead. To give several
old tags the same new tag, list them separated by commas. Repeat --tag for
other element types or other new tags. Tags that no --tag mentions stay as they are.
Example:
  --tag edge:2,3,4,6=10 --tag edge:1=20 --tag surface:1=0
gives the edges with tags 2, 3, 4 and 6 the tag 10, the edges with tag 1 the
tag 20, and the surface elements with tag 1 the tag 0.

Written by OpenAI Codex (GPT-6.2 Sol) and Anthropic Claude Code (Opus 5.5).
Documentation partly rewritten by a human ;-)
"""

import argparse
import sys
from pathlib import Path


# Number of fields per row (vertex indices plus tag) and dimension of each element type.
ENTITY_WIDTHS = {"Edges": 3, "Triangles": 4, "Quadrilaterals": 5, "Tetrahedra": 5, "Hexahedra": 9}
ENTITY_DIMENSIONS = {"Edges": 1, "Triangles": 2, "Quadrilaterals": 2, "Tetrahedra": 3, "Hexahedra": 3}


def read_mesh(input_path: Path):
    """Read the header and element sections of an ASCII MESH file."""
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


def convert_mesh(input_path: Path, output_path: Path, tag_map=None, dimension_order=True) -> list:
    """Write a new FEDDLib mesh without modifying the input; return a list of problems found."""
    if tag_map is None:
        tag_map = {}
    header, sections = read_mesh(input_path)
    vertices = sections.get("Vertices", [])
    if not vertices:
        raise ValueError("expected a nonempty Vertices section")
    for row in vertices:
        if len(row) == 3:
            row.insert(2, "0")
        for coordinate in row[:3]:
            float(coordinate)
        int(row[-1])

    def present(dim):
        """Element types of dimension dim that occur in the mesh."""
        return [keyword for keyword, d in ENTITY_DIMENSIONS.items() if d == dim and sections.get(keyword)]

    dimension = 3 if present(3) else 2
    if dimension == 2 and any(float(row[2]) != 0 for row in vertices):
        raise ValueError("2D mesh must lie in the xy-plane (z = 0)")
    if dimension == 3 and header["Dimension"] != 3:
        raise ValueError("volume elements require Dimension 3")
    for dim in ((1, 2) if dimension == 2 else (2, 3)):
        if not present(dim):
            names = " or ".join(keyword for keyword, d in ENTITY_DIMENSIONS.items() if d == dim)
            raise ValueError(f"expected a nonempty {names} section")

    # Apply --tag changes to the element tags and check the vertex indices.
    for keyword in ENTITY_WIDTHS:
        for row in sections.get(keyword, []):
            original_tag = int(row[-1])
            row[-1] = str(tag_map.get((ENTITY_DIMENSIONS[keyword], original_tag), original_tag))
            for value in row[:-1]:
                if not 1 <= int(value) <= len(vertices):
                    raise ValueError(f"out-of-range vertex index in {keyword}")

    vertex_flags = [None] * len(vertices)
    if dimension_order:
        # Volume, then surface, then edge tags; within one dimension from the largest
        # to the smallest tag. Each write overwrites the previous flag of the vertex.
        for dim in (3, 2, 1):
            rows_by_tag = {}
            for keyword in present(dim):
                for row in sections[keyword]:
                    rows_by_tag.setdefault(int(row[-1]), []).append(row)
            for tag in sorted(rows_by_tag, reverse=True):
                for row in rows_by_tag[tag]:
                    for value in row[:-1]:
                        vertex_flags[int(value) - 1] = tag
    else:
        # The smallest tag of all elements that contain the vertex, whatever their dimension.
        for keyword in ENTITY_WIDTHS:
            for row in sections.get(keyword, []):
                tag = int(row[-1])
                for value in row[:-1]:
                    index = int(value) - 1
                    if vertex_flags[index] is None or tag < vertex_flags[index]:
                        vertex_flags[index] = tag

    for row, flag in zip(vertices, vertex_flags):
        row[-1] = str(flag if flag is not None else -1)

    problems = []
    volume_tags = {int(row[-1]) for keyword in present(dimension) for row in sections[keyword]}
    boundary_tags = {
        int(row[-1])
        for dim in range(1, dimension) for keyword in present(dim)
        for row in sections[keyword]
    }
    if boundary_tags and max(boundary_tags) >= min(volume_tags):
        problems.append(
            f"volume element tag(s) {sorted(volume_tags)} not larger than all boundary tags "
            f"{sorted(boundary_tags)}; FEDDLib expects boundary vertex flags < volume ID "
            "(use --tag or explicit tags in the .geo file)"
        )
    orphans = [number for number, flag in enumerate(vertex_flags, start=1) if flag is None]
    if orphans:
        shown = ", ".join(map(str, orphans[:10])) + (", ..." if len(orphans) > 10 else "")
        problems.append(f"{len(orphans)} vertex/vertices belong to no element and got the flag -1: {shown}")

    with output_path.open("x", encoding="utf-8", newline="\n") as output:
        # Match FEDDLib's exporter, including the z coordinate in 2D.
        output.write(f"MeshVersionFormatted 2\n\nDimension {dimension}\n")
        for keyword in ("Vertices", *ENTITY_WIDTHS):
            if keyword in sections:
                rows = sections[keyword]
                output.write(f"\n{keyword}\n{len(rows)}\n")
                for row in rows:
                    output.write(" ".join(row) + "\n")
        output.write("\nEnd\n")
    return problems


# Element type names for --tag and their dimension.
ELEMENT_TYPES = {"edge": 1, "surface": 2, "volume": 3}


def parse_tag_mapping(value):
    """Parse ELEMENT:OLD[,OLD...]=NEW into [((dimension, old), new), ...]."""
    try:
        element, mapping = value.split(":")
        originals, replacement = mapping.split("=")
        replacement = int(replacement)
        if element in ELEMENT_TYPES:
            return [((ELEMENT_TYPES[element], int(old)), replacement) for old in originals.split(",")]
    except ValueError:
        pass
    raise argparse.ArgumentTypeError(
        f"expected ELEMENT:OLD=NEW or ELEMENT:OLD,OLD,...=NEW with ELEMENT one of {', '.join(ELEMENT_TYPES)}"
    )


class HelpOnErrorParser(argparse.ArgumentParser):
    """Print the full help, not just the usage line, when the arguments are invalid."""

    def error(self, message):
        self.print_help(sys.stderr)
        self.exit(2, f"\n{self.prog}: error: {message}\n")


def main() -> None:
    summary, _, details = __doc__.partition("\n\n")
    epilog = details.split("\n\n", 1)[1].rpartition("\n\n")[0]  # drop usage line and credit
    parser = HelpOnErrorParser(
        description=summary, epilog=epilog, add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--help", action="help", help="show this help message and exit")
    parser.add_argument("input", type=Path, help="Gmsh ASCII .mesh file")
    parser.add_argument("output", type=Path, help="new FEDDLib .mesh file")
    parser.add_argument(
        "--tag", action="extend", type=parse_tag_mapping, default=[], metavar="ELEMENT:OLD[,OLD...]=NEW",
        help="change element tags before assigning vertex flags; ELEMENT is edge, surface or volume "
        "(repeatable, see below)",
    )
    parser.add_argument(
        "--no-dimension-order", action="store_true",
        help="give each vertex the smallest tag of all elements that contain it, "
        "whatever their dimension (see below)",
    )
    args = parser.parse_args()
    try:
        problems = convert_mesh(args.input, args.output, dict(args.tag), not args.no_dimension_order)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")
    if problems:
        for problem in problems:
            print(f"{parser.prog}: warning: {problem}", file=sys.stderr)
        parser.exit(1, f"{parser.prog}: {args.output} was written anyway\n")


if __name__ == "__main__":
    main()
