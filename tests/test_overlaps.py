from __future__ import annotations

import math
from pathlib import Path
from typing import List, Tuple

import pytest

from molpacd.models import OverlapOptions
from molpacd.overlaps import format_overlap_report, relieve_overlaps

# Three residues: a water whose oxygen sits exactly on a lipid carbon, a near miss between
# their hydrogens, and a pair that is close but not overlapping.
ATOMS: List[Tuple[int, str, str, Tuple[float, float, float]]] = [
    (1, "POPC", "C14", (10.000, 10.000, 10.000)),
    (1, "POPC", "H4S", (10.900, 10.000, 10.000)),
    (1, "POPC", "C15", (8.500, 10.000, 10.000)),
    (2, "WAT", "O", (10.000, 10.000, 10.000)),
    (2, "WAT", "H1", (10.960, 10.000, 10.000)),
    (2, "WAT", "H2", (10.000, 10.960, 10.000)),
    (3, "LYS", "NZ", (20.000, 20.000, 20.000)),
    (3, "LYS", "HZ1", (20.960, 20.000, 20.000)),
]


def _write_gro(path: Path) -> None:
    lines = ["overlap fixture\n", f"{len(ATOMS)}\n"]
    for serial, (res_seq, resname, name, (x, y, z)) in enumerate(ATOMS, start=1):
        lines.append(
            f"{res_seq:>5}{resname:<5}{name:>5}{serial:>5}{x / 10:8.3f}{y / 10:8.3f}{z / 10:8.3f}\n"
        )
    lines.append("   4.00000   4.00000   4.00000\n")
    path.write_text("".join(lines))


def _write_pdb(path: Path, cryst: bool = True) -> None:
    lines = ["REMARK    overlap fixture\n"]
    if cryst:
        lines.append("CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1           1\n")
    for serial, (res_seq, resname, name, (x, y, z)) in enumerate(ATOMS, start=1):
        lines.append(
            f"ATOM  {serial:>5} {name:<4}{resname:>3} A{res_seq:>4}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {name[0]:>2}\n"
        )
    lines.append("END\n")
    path.write_text("".join(lines))


def _coords(path: Path) -> List[Tuple[float, float, float]]:
    if path.suffix == ".gro":
        body = path.read_text().splitlines()[2:-1]
        return [
            (float(ln[20:28]) * 10, float(ln[28:36]) * 10, float(ln[36:44]) * 10) for ln in body
        ]
    return [
        (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
        for ln in path.read_text().splitlines()
        if ln.startswith(("ATOM", "HETATM"))
    ]


def _closest_between_residues(coords: List[Tuple[float, float, float]]) -> float:
    best = math.inf
    for i, first in enumerate(coords):
        for j, second in enumerate(coords):
            if j <= i or ATOMS[i][0] == ATOMS[j][0]:
                continue
            best = min(best, math.dist(first, second))
    return best


@pytest.mark.parametrize("suffix", [".gro", ".pdb"])
def test_coincident_atoms_are_pushed_to_the_requested_distance(tmp_path: Path, suffix: str) -> None:
    source = tmp_path / f"in{suffix}"
    target = tmp_path / f"out{suffix}"
    (_write_gro if suffix == ".gro" else _write_pdb)(source)

    result = relieve_overlaps(source, target, OverlapOptions(min_distance=0.5))

    assert result.atom_count == len(ATOMS)
    assert result.initial_pair_count >= 1
    assert result.moved_atom_count >= 2
    # The exact overlap is the first pair reported, and it is between the two residues.
    assert result.initial_pairs[0].distance == pytest.approx(0.0, abs=1e-3)
    assert _closest_between_residues(_coords(target)) >= 0.5 - 1e-3
    assert result.closest_remaining is not None


def test_atoms_of_the_same_residue_are_never_pushed_apart(tmp_path: Path) -> None:
    source = tmp_path / "in.gro"
    target = tmp_path / "out.gro"
    _write_gro(source)
    relieve_overlaps(source, target, OverlapOptions(min_distance=1.0))

    moved = _coords(target)
    # LYS NZ and HZ1 are 0.96 A apart, below the 1.0 A threshold, but share a residue.
    assert math.dist(moved[6], moved[7]) == pytest.approx(0.96, abs=1e-2)


def test_structure_without_overlaps_is_left_alone(tmp_path: Path) -> None:
    source = tmp_path / "in.gro"
    target = tmp_path / "out.gro"
    _write_gro(source)
    relieve_overlaps(source, target, OverlapOptions(min_distance=0.5))

    settled = tmp_path / "settled.gro"
    result = relieve_overlaps(target, settled, OverlapOptions(min_distance=0.5))

    assert result.initial_pair_count == 0
    assert result.moved_atom_count == 0
    assert result.passes == 0
    assert settled.read_text() == target.read_text()
    assert "No overlapping atoms found; structure unchanged." in format_overlap_report(result)


def test_everything_but_the_moved_coordinates_is_preserved(tmp_path: Path) -> None:
    source = tmp_path / "in.pdb"
    target = tmp_path / "out.pdb"
    _write_pdb(source)
    relieve_overlaps(source, target, OverlapOptions(min_distance=0.5))

    before = source.read_text().splitlines()
    after = target.read_text().splitlines()
    assert len(before) == len(after)
    for old, new in zip(before, after, strict=True):
        if not old.startswith("ATOM"):
            assert old == new
        else:
            # Only columns 31-54, the coordinates, may differ.
            assert old[:30] == new[:30] and old[54:] == new[54:]


def test_a_pdb_without_cryst1_is_handled(tmp_path: Path) -> None:
    source = tmp_path / "in.pdb"
    target = tmp_path / "out.pdb"
    _write_pdb(source, cryst=False)

    result = relieve_overlaps(source, target, OverlapOptions(min_distance=0.5))
    assert result.initial_pair_count >= 1
    assert _closest_between_residues(_coords(target)) >= 0.5 - 1e-3


def test_report_lists_the_overlapping_pairs(tmp_path: Path) -> None:
    source = tmp_path / "in.gro"
    _write_gro(source)
    result = relieve_overlaps(source, tmp_path / "out.gro", OverlapOptions(min_distance=0.5))

    report = format_overlap_report(result)
    assert f"Atoms: {len(ATOMS)}" in report
    assert "pairs closer than 0.5 A in the input" in report
    assert "1POPC:C14(1) -- 2WAT:O(4)" in report
    assert "pair moves in" in report
    assert "Closest pair of atoms of different residues now:" in report


def test_invalid_options_and_formats_are_rejected(tmp_path: Path) -> None:
    source = tmp_path / "in.gro"
    _write_gro(source)
    target = tmp_path / "out.gro"

    with pytest.raises(ValueError, match="at most 1.0 A"):
        relieve_overlaps(source, target, OverlapOptions(min_distance=1.5))
    with pytest.raises(ValueError, match="at most 1.0 A"):
        relieve_overlaps(source, target, OverlapOptions(min_distance=0.0))
    with pytest.raises(ValueError, match="max_passes"):
        relieve_overlaps(source, target, OverlapOptions(max_passes=0))

    unsupported = tmp_path / "in.xyz"
    unsupported.write_text("nope\n")
    with pytest.raises(ValueError, match="unsupported structure format"):
        relieve_overlaps(unsupported, target)


def test_malformed_inputs_are_reported(tmp_path: Path) -> None:
    target = tmp_path / "out.gro"

    unreadable = tmp_path / "short.gro"
    unreadable.write_text("title\nnot-a-number\n")
    with pytest.raises(ValueError, match="not a valid GRO file"):
        relieve_overlaps(unreadable, target)

    miscounted = tmp_path / "count.gro"
    miscounted.write_text(
        "title\n2\n    1WAT      O    1   1.000   1.000   1.000\n   4.0   4.0   4.0\n"
    )
    with pytest.raises(ValueError, match="declares 2 atoms but contains 1"):
        relieve_overlaps(miscounted, target)

    bad_coords = tmp_path / "coords.gro"
    bad_coords.write_text(
        "title\n1\n    1WAT      O    1     xxx     yyy     zzz\n   4.0   4.0   4.0\n"
    )
    with pytest.raises(ValueError, match="not a valid GRO file"):
        relieve_overlaps(bad_coords, target)

    empty = tmp_path / "empty.pdb"
    empty.write_text("REMARK nothing here\nEND\n")
    with pytest.raises(ValueError, match="no ATOM or HETATM"):
        relieve_overlaps(empty, tmp_path / "out.pdb")
