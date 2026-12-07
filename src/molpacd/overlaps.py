"""Push apart near-coincident atoms so energy minimization can start.

Packed systems -- membranes built with packmol-memgen, solvent boxes, molecules inserted
into an already solvated system -- sometimes contain atoms of different residues that
nearly coincide: a hydrogen of one lipid tail 0.05 A from a carbon of another. The force
between them is not finite in single precision, so GROMACS stops within a few steps with
"the force on at least one atom is not finite", and minimization never gets going.

Every pair of atoms from *different* residues closer than ``min_distance`` is pushed apart
symmetrically along the line joining them, repeatedly until no such pair is left.
Minimization then removes the remaining strain.

Atoms of the same residue are never moved against each other, and ``min_distance`` is
capped at 1.0 A, below the shortest bond between residues (about 1.33 A), so bonded
neighbours are never pushed. Only the coordinates of moved atoms are rewritten; every
other character of the file is kept.

This does not detect or fix ring piercing -- a lipid tail threaded through a sterol or
aromatic ring -- because there the atoms do not overlap and minimization cannot untangle it.
"""

from __future__ import annotations

import collections
import math
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Sequence, Set, Tuple

from molpacd.models import OverlapOptions, OverlapPair, OverlapResult, validate_overlap_options

CELL = 2.0  # Angstrom; grid cell size for the neighbour search
MAX_REPORTED_PAIRS = 50

Coord = List[float]


class _Frame:
    """Atom coordinates in Angstrom, lifted out of a GRO or PDB file.

    ``lines`` is the whole file; ``indices[k]`` is the line holding atom ``k``, so moved
    coordinates can be written back into the original text without touching anything else.
    """

    def __init__(
        self,
        lines: List[str],
        indices: List[int],
        coords: List[Coord],
        residues: List[str],
        labels: List[str],
        box: Optional[List[float]],
        fmt: str,
    ) -> None:
        self.lines = lines
        self.indices = indices
        self.coords = coords
        self.residues = residues
        self.labels = labels
        self.box = box
        self.fmt = fmt


def _read_gro(path: Path) -> _Frame:
    lines = path.read_text().splitlines(keepends=True)
    try:
        count = int(lines[1])
    except (IndexError, ValueError) as exc:
        raise ValueError(f"{path} is not a valid GRO file ({exc})") from exc
    # Title, count, one line per atom, box.
    if count < 0 or len(lines) < count + 3:
        raise ValueError(
            f"{path} declares {count} atoms but contains {max(len(lines) - 3, 0)}"
        )

    body = lines[2 : 2 + count]
    try:
        box: Optional[List[float]] = [float(v) * 10 for v in lines[2 + count].split()[:3]]
        coords = [
            [float(ln[20:28]) * 10, float(ln[28:36]) * 10, float(ln[36:44]) * 10] for ln in body
        ]
    except ValueError as exc:
        raise ValueError(f"{path} is not a valid GRO file ({exc})") from exc
    if box is not None and (len(box) != 3 or any(value <= 0 for value in box)):
        box = None
    residues = [ln[0:10] for ln in body]
    labels = [
        f"{ln[0:5].strip()}{ln[5:10].strip()}:{ln[10:15].strip()}({k + 1})"
        for k, ln in enumerate(body)
    ]
    return _Frame(lines, list(range(2, 2 + count)), coords, residues, labels, box, "gro")


def _read_pdb(path: Path) -> _Frame:
    lines = path.read_text().splitlines(keepends=True)
    indices: List[int] = []
    coords: List[Coord] = []
    residues: List[str] = []
    labels: List[str] = []
    box: Optional[List[float]] = None
    for index, line in enumerate(lines):
        if line.startswith("CRYST1"):
            try:
                edges = [float(line[6:15]), float(line[15:24]), float(line[24:33])]
            except ValueError:
                edges = []
            if len(edges) == 3 and all(value > 0 for value in edges):
                box = edges
            continue
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except ValueError as exc:
            raise ValueError(f"{path} line {index + 1} has unreadable coordinates ({exc})") from exc
        indices.append(index)
        residues.append(line[17:27])  # resname + chain + residue number + insertion code
        labels.append(
            f"{line[17:20].strip()}{line[22:26].strip()}:{line[12:16].strip()}({len(labels) + 1})"
        )
    if not indices:
        raise ValueError(f"{path} contains no ATOM or HETATM records")
    return _Frame(lines, indices, coords, residues, labels, box, "pdb")


def _read_frame(path: Path) -> _Frame:
    suffix = path.suffix.lower()
    if suffix == ".gro":
        return _read_gro(path)
    if suffix in {".pdb", ".ent"}:
        return _read_pdb(path)
    raise ValueError(f"unsupported structure format for {path}; expected GRO or PDB")


def _write_frame(frame: _Frame, path: Path, moved: Sequence[int]) -> None:
    lines = list(frame.lines)
    for k in moved:
        line = lines[frame.indices[k]]
        x, y, z = frame.coords[k]
        if frame.fmt == "gro":
            lines[frame.indices[k]] = (
                f"{line[:20]}{x / 10:8.3f}{y / 10:8.3f}{z / 10:8.3f}{line[44:]}"
            )
        else:
            lines[frame.indices[k]] = f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"
    path.write_text("".join(lines))


def _close_pairs(
    coords: Sequence[Coord],
    residues: Sequence[str],
    box: Optional[Sequence[float]],
    limit: float,
) -> Iterator[Tuple[int, int, Coord, float]]:
    """Atom pairs of different residues closer than ``limit``, under the minimum image."""
    extent = (
        list(box)
        if box
        else [
            max(max(c[i] for c in coords) - min(c[i] for c in coords), CELL) + 2 * CELL
            for i in range(3)
        ]
    )
    dims = [max(int(edge // CELL), 1) for edge in extent]
    grid: Dict[Tuple[int, int, int], List[int]] = collections.defaultdict(list)
    origin = [min(c[i] for c in coords) for i in range(3)]
    for k, position in enumerate(coords):
        shift = [0.0, 0.0, 0.0] if box else origin
        cell = [
            int(((position[i] - shift[i]) % extent[i]) // CELL) % dims[i] for i in range(3)
        ]
        grid[(cell[0], cell[1], cell[2])].append(k)

    offsets = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    seen = set()
    for key, members in grid.items():
        for offset in offsets:
            neighbour = [(key[i] + offset[i]) % dims[i] for i in range(3)]
            other = grid.get((neighbour[0], neighbour[1], neighbour[2]), [])
            for a in members:
                for b in other:
                    if b <= a or residues[a] == residues[b] or (a, b) in seen:
                        continue
                    delta = [coords[a][i] - coords[b][i] for i in range(3)]
                    if box:
                        delta = [
                            delta[i] - extent[i] * round(delta[i] / extent[i]) for i in range(3)
                        ]
                    distance = math.sqrt(sum(value * value for value in delta))
                    if distance < limit:
                        seen.add((a, b))
                        yield a, b, delta, distance


def relieve_overlaps(
    input_path: Path,
    output_path: Path,
    options: Optional[OverlapOptions] = None,
) -> OverlapResult:
    """Push overlapping atoms apart and write the structure, keeping the rest of the file."""
    options = options or OverlapOptions()
    validate_overlap_options(options)

    frame = _read_frame(Path(input_path))
    limit = options.min_distance - 1e-3
    start = [list(position) for position in frame.coords]
    initial = sorted(
        _close_pairs(frame.coords, frame.residues, frame.box, limit), key=lambda pair: pair[3]
    )

    moved: Set[int] = set()
    pair_moves = 0
    passes = 0
    pairs = list(_close_pairs(frame.coords, frame.residues, frame.box, limit))
    while pairs and passes < options.max_passes:
        for a, b, delta, distance in pairs:
            unit = (
                [value / distance for value in delta] if distance > 1e-6 else [1.0, 0.0, 0.0]
            )  # exactly coincident atoms are separated along x
            shift = (options.min_distance - distance) / 2 + 1e-3
            for i in range(3):
                frame.coords[a][i] += unit[i] * shift
                frame.coords[b][i] -= unit[i] * shift
            moved.update((a, b))
        pair_moves += len(pairs)
        passes += 1
        pairs = list(_close_pairs(frame.coords, frame.residues, frame.box, limit))
    if pairs:
        raise ValueError(
            f"atoms closer than {options.min_distance} A remain after {options.max_passes} passes"
        )

    _write_frame(frame, Path(output_path), sorted(moved))

    closest = min(
        (distance for *_, distance in _close_pairs(frame.coords, frame.residues, frame.box, 1.0)),
        default=None,
    )
    largest = max(
        (math.dist(frame.coords[k], start[k]) for k in moved),
        default=0.0,
    )
    return OverlapResult(
        atom_count=len(frame.coords),
        min_distance=options.min_distance,
        initial_pairs=[
            OverlapPair(first=frame.labels[a], second=frame.labels[b], distance=distance)
            for a, b, _, distance in initial[:MAX_REPORTED_PAIRS]
        ],
        initial_pair_count=len(initial),
        pair_moves=pair_moves,
        passes=passes,
        moved_atom_count=len(moved),
        largest_displacement=largest,
        closest_remaining=closest,
    )


def format_overlap_report(result: OverlapResult) -> str:
    """The human-readable report, listing what overlapped and what moved."""
    out = [
        f"Atoms: {result.atom_count}\n",
        f"Minimum distance between atoms of different residues: {result.min_distance} A\n\n",
    ]
    if result.initial_pair_count:
        out.append(
            f"{result.initial_pair_count} pairs closer than {result.min_distance} A in the input:\n"
        )
        for pair in result.initial_pairs:
            out.append(f"  {pair.distance:6.3f} A  {pair.first} -- {pair.second}\n")
        remaining = result.initial_pair_count - len(result.initial_pairs)
        if remaining > 0:
            out.append(f"  ... {remaining} more\n")
        out.append(
            f"\n{result.pair_moves} pair moves in {result.passes} pass(es), "
            f"{result.moved_atom_count} atoms moved, "
            f"largest displacement {result.largest_displacement:.2f} A\n"
        )
    else:
        out.append("No overlapping atoms found; structure unchanged.\n")
    out.append(
        "Closest pair of atoms of different residues now: "
        + (
            f"{result.closest_remaining:.2f} A\n"
            if result.closest_remaining is not None
            else "> 1.00 A\n"
        )
    )
    return "".join(out)
