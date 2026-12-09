from __future__ import annotations

from pathlib import Path
from typing import List, Set, Tuple

import numpy as np
import pytest

from molpacd.chain_breaks import cap_chain_breaks, find_chain_breaks, measure_backbone_geometry
from molpacd.geometry import bond_angle, dihedral_angle, place_atom_nerf
from molpacd.io import read_structure, write_structure
from molpacd.models import AtomRecord, ChainBreakOptions, StructureData

FIXTURE = Path(__file__).parent / "data" / "2iww.pdb"


def _drop_residues(structure: StructureData, first: int, last: int) -> StructureData:
    """Remove a stretch of residues, which is what an unmodelled loop looks like."""
    kept = [atom for atom in structure.atoms if not first <= atom.res_seq <= last]
    return structure.with_atoms(kept)


def _coord(structure: StructureData, resname: str, name: str) -> np.ndarray:
    for atom in structure.atoms:
        if atom.resname == resname and atom.name == name:
            return atom.coord
    raise AssertionError(f"{resname}:{name} not found")


def _residue_order(structure: StructureData) -> List[Tuple[int, str]]:
    seen: List[Tuple[int, str]] = []
    for atom in structure.atoms:
        key = (atom.res_seq, atom.resname)
        if not seen or seen[-1] != key:
            seen.append(key)
    return seen


def test_intact_structure_has_no_breaks_and_measures_its_own_geometry() -> None:
    structure = read_structure(FIXTURE)

    assert find_chain_breaks(structure) == []

    geometry = measure_backbone_geometry(structure)
    assert geometry.source == "measured"
    assert geometry.sample_size > 200
    # A real peptide bond, found without being told what one looks like.
    assert geometry.c_n == pytest.approx(1.33, abs=0.02)
    assert geometry.ca_c_n == pytest.approx(116.2, abs=2.0)
    assert geometry.c_n_ca == pytest.approx(121.7, abs=2.0)
    assert geometry.o_c_n_ca == pytest.approx(0.0, abs=10.0)


def test_capping_an_intact_structure_changes_nothing() -> None:
    structure = read_structure(FIXTURE)
    capped, result = cap_chain_breaks(structure)

    assert result.added_count == 0
    assert result.capped == []
    assert capped.atoms == structure.atoms


def test_missing_loop_is_detected_and_capped() -> None:
    structure = _drop_residues(read_structure(FIXTURE), 40, 60)

    breaks = find_chain_breaks(structure)
    assert len(breaks) == 1
    assert (breaks[0].before_res_seq, breaks[0].after_res_seq) == (39, 61)
    assert breaks[0].distance > 2.0

    capped, result = cap_chain_breaks(structure)
    assert result.added_count == 5
    assert [item.nme_res_seq for item in result.capped] == [40]
    assert [item.ace_res_seq for item in result.capped] == [60]

    order = _residue_order(capped)
    assert (40, "NME") in order and (60, "ACE") in order
    assert order.index((39, order[order.index((40, "NME")) - 1][1])) >= 0
    # The caps are inserted between the two sides of the break, not appended at the end.
    assert order[order.index((40, "NME")) + 1] == (60, "ACE")


def test_capping_is_repeatable() -> None:
    structure = _drop_residues(read_structure(FIXTURE), 40, 60)
    capped, _ = cap_chain_breaks(structure)

    assert find_chain_breaks(capped) == []
    again, result = cap_chain_breaks(capped)
    assert result.added_count == 0
    assert again.atoms == capped.atoms


def test_cap_geometry_matches_the_measured_peptide_bond() -> None:
    structure = _drop_residues(read_structure(FIXTURE), 40, 60)
    geometry = measure_backbone_geometry(structure)
    capped, result = cap_chain_breaks(structure)

    nme_n = _coord(capped, "NME", "N")
    nme_ch3 = _coord(capped, "NME", "C")  # AmberTools >= 24.8 names the NME methyl carbon "C"
    ace_c = _coord(capped, "ACE", "C")
    ace_o = _coord(capped, "ACE", "O")
    ace_ch3 = _coord(capped, "ACE", "CH3")

    before_c = next(a.coord for a in structure.atoms if a.res_seq == 39 and a.name == "C")
    before_ca = next(a.coord for a in structure.atoms if a.res_seq == 39 and a.name == "CA")
    after_n = next(a.coord for a in structure.atoms if a.res_seq == 61 and a.name == "N")
    after_ca = next(a.coord for a in structure.atoms if a.res_seq == 61 and a.name == "CA")

    assert float(np.linalg.norm(nme_n - before_c)) == pytest.approx(geometry.c_n, abs=1e-6)
    assert float(np.linalg.norm(ace_c - after_n)) == pytest.approx(geometry.c_n, abs=1e-6)
    assert bond_angle(before_ca, before_c, nme_n) == pytest.approx(geometry.ca_c_n, abs=1e-6)
    assert bond_angle(ace_c, after_n, after_ca) == pytest.approx(geometry.c_n_ca, abs=1e-6)
    # Both cap methyls sit anti to the flanking CA: a trans peptide bond.
    assert abs(dihedral_angle(before_ca, before_c, nme_n, nme_ch3)) == pytest.approx(
        180.0, abs=1e-4
    )
    assert abs(dihedral_angle(after_ca, after_n, ace_c, ace_ch3)) == pytest.approx(180.0, abs=1e-4)
    assert dihedral_angle(ace_o, ace_c, after_n, after_ca) == pytest.approx(
        geometry.o_c_n_ca, abs=1e-4
    )
    assert result.capped[0].min_clearance > 2.0


def test_nme_follows_the_real_psi_of_the_capped_residue() -> None:
    """The carbonyl oxygen fixes where the next nitrogen goes, so nothing is assumed."""
    structure = _drop_residues(read_structure(FIXTURE), 40, 60)
    capped, _ = cap_chain_breaks(structure)

    n39, ca39, c39, o39 = (
        next(a.coord for a in structure.atoms if a.res_seq == 39 and a.name == name)
        for name in ("N", "CA", "C", "O")
    )
    nme_n = _coord(capped, "NME", "N")
    separation = dihedral_angle(n39, ca39, c39, nme_n) - dihedral_angle(n39, ca39, c39, o39)
    assert abs((separation + 180.0) % 360.0 - 180.0) == pytest.approx(180.0, abs=1e-4)


def test_ace_orientation_is_chosen_for_clearance_and_can_be_fixed() -> None:
    """Auto picks a roomy, backbone-like orientation; an explicit phi is honoured as given."""
    structure = _drop_residues(read_structure(FIXTURE), 40, 60)

    auto, auto_result = cap_chain_breaks(structure)
    item = auto_result.capped[0]
    assert item.min_clearance >= ChainBreakOptions().min_clearance
    assert -180.0 <= item.ace_phi < 180.0

    fixed, fixed_result = cap_chain_breaks(structure, ChainBreakOptions(ace_phi=120.0))
    assert fixed_result.capped[0].ace_phi == 120.0
    assert not np.allclose(_coord(auto, "ACE", "C"), _coord(fixed, "ACE", "C"))


def test_ace_orientation_falls_back_to_the_roomiest_when_nothing_clears() -> None:
    """An unreachable clearance must still produce a cap, in the best place available."""
    structure = _drop_residues(read_structure(FIXTURE), 40, 60)

    strict = cap_chain_breaks(structure, ChainBreakOptions(min_clearance=99.0))[1].capped[0]
    assert strict.min_clearance < 99.0
    # It is the best of the scan, so no other orientation beats it.
    for phi in range(-180, 180, 15):
        other = cap_chain_breaks(structure, ChainBreakOptions(ace_phi=float(phi)))[1].capped[0]
        assert other.min_clearance <= strict.min_clearance + 1e-9


def test_two_breaks_are_capped_independently() -> None:
    structure = _drop_residues(_drop_residues(read_structure(FIXTURE), 40, 60), 120, 140)

    result = cap_chain_breaks(structure)[1]
    assert len(result.capped) == 2
    assert result.added_count == 10
    assert {item.nme_res_seq for item in result.capped} == {40, 120}


def test_consecutive_numbering_falls_back_to_insertion_codes() -> None:
    """A break with no numbering gap still gets a slot, placed by file order."""
    structure = read_structure(FIXTURE)
    renumbered = structure.with_atoms(
        [
            atom
            if atom.res_seq < 61
            else AtomRecord(**{**vars(atom), "res_seq": atom.res_seq - 21})
            for atom in _drop_residues(structure, 40, 60).atoms
        ]
    )

    breaks = find_chain_breaks(renumbered)
    assert len(breaks) == 1
    assert (breaks[0].before_res_seq, breaks[0].after_res_seq) == (39, 40)

    result = cap_chain_breaks(renumbered)[1]
    item = result.capped[0]
    assert (item.nme_res_seq, item.nme_insertion_code) == (39, "A")
    assert (item.ace_res_seq, item.ace_insertion_code) == (39, "B")


def test_chain_option_restricts_detection() -> None:
    structure = _drop_residues(read_structure(FIXTURE), 40, 60)

    assert find_chain_breaks(structure, ChainBreakOptions(chain="A"))
    assert find_chain_breaks(structure, ChainBreakOptions(chain="B")) == []
    assert cap_chain_breaks(structure, ChainBreakOptions(chain="B"))[1].added_count == 0


def test_max_bond_controls_what_counts_as_a_break() -> None:
    structure = read_structure(FIXTURE)
    # Set below real peptide bonds, ordinary bonds start being reported as breaks.
    many = find_chain_breaks(structure, ChainBreakOptions(max_bond=1.34))
    assert len(many) > 20
    assert find_chain_breaks(structure, ChainBreakOptions(max_bond=1.40)) == []

    with pytest.raises(ValueError, match="greater than a peptide bond"):
        find_chain_breaks(structure, ChainBreakOptions(max_bond=1.0))


def test_small_structures_fall_back_to_standard_geometry() -> None:
    structure = read_structure(FIXTURE)
    kept = [atom for atom in structure.atoms if atom.res_seq <= 5]
    geometry = measure_backbone_geometry(structure.with_atoms(kept))

    assert geometry.source == "standard"
    assert geometry.sample_size < 10
    assert geometry.c_n == pytest.approx(1.329)


def test_invalid_options_are_rejected() -> None:
    structure = read_structure(FIXTURE)
    with pytest.raises(ValueError, match="min_clearance"):
        cap_chain_breaks(structure, ChainBreakOptions(min_clearance=-1.0))
    with pytest.raises(ValueError, match="ace_phi"):
        cap_chain_breaks(structure, ChainBreakOptions(ace_phi=400.0))


def test_capped_structure_round_trips_through_a_file(tmp_path: Path) -> None:
    structure = _drop_residues(read_structure(FIXTURE), 40, 60)
    capped, result = cap_chain_breaks(structure)

    path = tmp_path / "capped.pdb"
    write_structure(capped, path)
    reloaded = read_structure(path)

    assert find_chain_breaks(reloaded) == []
    assert "A:39-61" in capped.metadata["chain_breaks"]
    # Serials are renumbered so the inserted atoms do not duplicate existing ones.
    serials: Set[int] = {atom.serial for atom in capped.atoms}
    assert len(serials) == len(capped.atoms)
    assert result.geometry.source == "measured"


def test_place_atom_nerf_rejects_degenerate_input() -> None:
    a = np.array([0.0, 0.0, 0.0])
    b = np.array([1.0, 0.0, 0.0])
    c = np.array([2.0, 0.0, 0.0])
    with pytest.raises(ValueError, match="collinear"):
        place_atom_nerf(a, b, c, 1.3, 120.0, 180.0)
    with pytest.raises(ValueError, match="coincident"):
        place_atom_nerf(a, b, b, 1.3, 120.0, 180.0)
    with pytest.raises(ValueError, match="bond length"):
        place_atom_nerf(a, b, np.array([1.0, 1.0, 0.0]), 0.0, 120.0, 180.0)
    with pytest.raises(ValueError, match="coincident"):
        bond_angle(a, a, c)
    with pytest.raises(ValueError, match="coincident"):
        dihedral_angle(a, b, b, c)


def test_real_chain_termini_are_never_capped() -> None:
    """The ends of a chain have no neighbour on one side, so they cannot form a pair."""
    structure = read_structure(FIXTURE)

    assert find_chain_breaks(structure) == []
    assert cap_chain_breaks(structure)[1].added_count == 0


def test_separate_chains_are_not_joined() -> None:
    """Two chains meeting in the file are two molecules, not a gap in one."""
    structure = read_structure(FIXTURE)
    first = [atom for atom in structure.atoms if 20 <= atom.res_seq <= 40]
    second = [
        AtomRecord(**{**vars(atom), "chain_id": "B"})
        for atom in structure.atoms
        if 200 <= atom.res_seq <= 220
    ]

    assert find_chain_breaks(structure.with_atoms(first + second)) == []


def test_backwards_numbering_is_a_new_molecule_not_a_gap() -> None:
    """Two molecules sharing a chain identifier, the second renumbered from 1.

    Their real termini must keep their charges rather than be capped, and the giveaway is
    the residue number going down, which a gap in one chain never does.
    """
    structure = read_structure(FIXTURE)
    first = [atom for atom in structure.atoms if 20 <= atom.res_seq <= 40]
    second = [
        AtomRecord(**{**vars(atom), "res_seq": atom.res_seq - 199})
        for atom in structure.atoms
        if 200 <= atom.res_seq <= 220
    ]
    joined = structure.with_atoms(first + second)

    assert find_chain_breaks(joined) == []
    assert cap_chain_breaks(joined)[1].added_count == 0


def _two_molecules_sharing_chain_a(structure: StructureData) -> List[AtomRecord]:
    """Residues 20-40 and 200-220 written as one chain, numbered as one continuous run.

    Without a TER this is indistinguishable from a single chain with a gap in it: the
    numbering runs forward throughout, which is exactly what renumbering a structure
    produces.
    """
    first = [atom for atom in structure.atoms if 20 <= atom.res_seq <= 40]
    second = [
        AtomRecord(**{**vars(atom), "res_seq": atom.res_seq - 159})
        for atom in structure.atoms
        if 200 <= atom.res_seq <= 220
    ]
    return first + second


def test_ter_record_separates_molecules_that_share_a_chain_identifier() -> None:
    structure = read_structure(FIXTURE)
    atoms = _two_molecules_sharing_chain_a(structure)
    end_of_first = max(atom.res_seq for atom in atoms if atom.res_seq <= 40)
    terminator = (atoms[0].model, atoms[0].chain_id, end_of_first, "")

    without_ter = structure.with_atoms(atoms)
    with_ter = StructureData(
        atoms=atoms,
        source_format="pdb",
        chain_terminators=frozenset({terminator}),
    )

    # The numbering gives nothing away here, so the TER is the only thing that can.
    assert len(find_chain_breaks(without_ter)) == 1
    assert find_chain_breaks(with_ter) == []
    assert cap_chain_breaks(with_ter)[1].added_count == 0


def test_ter_records_are_read_from_file_and_written_back(tmp_path: Path) -> None:
    """A TER must survive a round trip, or the second pass would fuse the molecules."""
    structure = read_structure(FIXTURE)
    atoms = _two_molecules_sharing_chain_a(structure)
    end_of_first = max(atom.res_seq for atom in atoms if atom.res_seq <= 40)
    source = tmp_path / "two.pdb"
    write_structure(
        StructureData(
            atoms=atoms,
            source_format="pdb",
            chain_terminators=frozenset({(atoms[0].model, atoms[0].chain_id, end_of_first, "")}),
        ),
        source,
    )

    assert sum(line.startswith("TER") for line in source.read_text().splitlines()) == 1

    reread = read_structure(source)
    assert reread.chain_terminators == {(1, "A", end_of_first, "")}
    assert find_chain_breaks(reread) == []

    # Capping writes the structure out again; the TER must still be there afterwards.
    capped, _ = cap_chain_breaks(reread)
    destination = tmp_path / "capped.pdb"
    write_structure(capped, destination)
    assert sum(line.startswith("TER") for line in destination.read_text().splitlines()) == 1
    assert find_chain_breaks(read_structure(destination)) == []


def test_a_ter_does_not_hide_a_real_gap_elsewhere(tmp_path: Path) -> None:
    """A TER ends only its own residue's molecule, not every pair in the chain."""
    gapped = _drop_residues(read_structure(FIXTURE), 100, 104)
    last = gapped.atoms[-1]
    with_trailing_ter = StructureData(
        atoms=list(gapped.atoms),
        source_format="pdb",
        chain_terminators=frozenset({(last.model, last.chain_id, last.res_seq, "")}),
    )

    assert len(find_chain_breaks(with_trailing_ter)) == 1
