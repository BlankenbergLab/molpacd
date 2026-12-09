"""Detect and cap backbone chain breaks with ACE/NME.

A structure with an unmodelled loop has two backbone ends that are far apart but still
numbered as neighbours. ``tleap`` does not see a gap: it sees consecutive residues and
makes a bond, logging ``There is a bond of N angstroms between C and N atoms`` and then
``Ignoring the warning from Unit Checking``. Minimization afterwards drags the two ends
together, which deforms whatever sits between them -- silently, because the structure
still looks reasonable.

Capping the break writes an NME on the residue before it and an ACE on the residue after,
so the chain is split into two neutrally terminated pieces and no bond is made. The cap
atoms are placed from the peptide-bond internal coordinates measured on the structure
itself, so the caps sit in the same geometry as the rest of the backbone.

Cap hydrogens are not written: ``pdb4amber``/``tleap`` and equivalent tools add them from
the ACE and NME templates.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Dict, FrozenSet, List, Optional, Sequence, Set, Tuple

import numpy as np
from numpy.typing import NDArray

from molpacd.geometry import bond_angle, dihedral_angle, place_atom_nerf
from molpacd.models import (
    ACE_C_CH3,
    ACE_C_O,
    NME_N_CH3,
    STANDARD_BACKBONE,
    AtomRecord,
    BackboneGeometry,
    CappedBreak,
    ChainBreak,
    ChainBreakOptions,
    ChainBreakResult,
    StructureData,
    normalize_chain_id,
    validate_chain_break_options,
)
from molpacd.names import normalize_residue_name

# Minimum number of intact peptide bonds before the structure's own geometry is trusted
# instead of the standard values. Below this a few distorted residues would dominate.
MIN_GEOMETRY_SAMPLES = 10

# Trans peptide bond. Both cap methyls sit anti to the flanking CA across the C-N bond.
OMEGA_TRANS = 180.0

# Preferred phi when several are sterically equivalent: the ACE methyl then occupies
# roughly where the missing residue's CA would sit in a helix.
PREFERRED_ACE_PHI = -63.0
PHI_SCAN_STEP = 5.0

ResidueKey = Tuple[int, str, int, str]


class _Residue:
    """One residue's atoms, indexed by atom name, with its position in the atom list."""

    __slots__ = (
        "key",
        "chain_id",
        "res_seq",
        "insertion_code",
        "resname",
        "atoms",
        "first",
        "last",
    )

    def __init__(self, key: ResidueKey, atom: AtomRecord, index: int) -> None:
        self.key = key
        self.chain_id = atom.chain_id
        self.res_seq = atom.res_seq
        self.insertion_code = atom.insertion_code
        self.resname = atom.resname.upper()
        self.atoms: Dict[str, AtomRecord] = {}
        self.first = index
        self.last = index

    def add(self, atom: AtomRecord, index: int) -> None:
        self.atoms.setdefault(atom.name.strip().upper(), atom)
        self.last = max(self.last, index)

    @property
    def is_amino_acid(self) -> bool:
        return {"N", "CA", "C"} <= set(self.atoms)

    def coord(self, name: str) -> NDArray[np.float64]:
        return self.atoms[name].coord


def _group_residues(atoms: Sequence[AtomRecord]) -> List[_Residue]:
    residues: List[_Residue] = []
    by_key: Dict[ResidueKey, _Residue] = {}
    for index, atom in enumerate(atoms):
        key = (atom.model, atom.chain_id, atom.res_seq, atom.insertion_code)
        residue = by_key.get(key)
        if residue is None:
            residue = _Residue(key, atom, index)
            by_key[key] = residue
            residues.append(residue)
        residue.add(atom, index)
    return residues


def _consecutive_pairs(
    residues: Sequence[_Residue],
    chain: Optional[str],
    terminators: FrozenSet[ResidueKey] = frozenset(),
) -> List[Tuple[_Residue, _Residue]]:
    """Residue pairs that are neighbours in the same chain of the same model.

    Only pairs of amino acids are returned, which is also what makes capping repeatable:
    ACE has no N or CA and NME has no CA or C, so once a break is capped its two sides are
    no longer neighbours of each other and the caps themselves are never paired.

    The first and last residue of a chain are never in a pair, so a real terminus is never
    mistaken for one side of a break. Three further things end a pair, all of them aimed at
    two separate molecules that share one chain identifier, whose facing termini otherwise
    look exactly like the two sides of a gap:

    * a TER record after the first residue, which says outright that the molecule ends there;
    * numbering that does not run forward, since a gap skips numbers but never returns to a
      lower one, which is how such a file is usually written;
    * a different chain identifier or model.

    A file whose molecules share a chain identifier, carry no TER, and are numbered as one
    continuous run is indistinguishable from a single molecule with a gap, and renumbering
    a structure (tleap, pdb4amber, gmx) produces exactly that. Cap before renumbering, or
    keep the TER records.
    """
    pairs: List[Tuple[_Residue, _Residue]] = []
    for first, second in zip(residues, residues[1:], strict=False):
        if first.key[0] != second.key[0] or first.chain_id != second.chain_id:
            continue
        if chain is not None and first.chain_id != chain:
            continue
        if not (first.is_amino_acid and second.is_amino_acid):
            continue
        if first.key in terminators:
            continue
        if (second.res_seq, second.insertion_code) <= (first.res_seq, first.insertion_code):
            continue
        pairs.append((first, second))
    return pairs


def _peptide_distance(first: _Residue, second: _Residue) -> float:
    return float(np.linalg.norm(second.coord("N") - first.coord("C")))


def measure_backbone_geometry(
    structure: StructureData, options: Optional[ChainBreakOptions] = None
) -> BackboneGeometry:
    """Peptide-bond internal coordinates of this structure, or the standard ones.

    Measured over every intact consecutive residue pair, using the median so that a few
    strained residues do not move the result. Every chain is measured even when capping is
    restricted to one: the peptide bond is the same throughout, and a short chain on its own
    would fall back to standard values for no good reason.
    """
    options = options or ChainBreakOptions()
    residues = _group_residues(structure.atoms)
    samples: List[Tuple[float, float, float, float, float]] = []
    for first, second in _consecutive_pairs(residues, None, structure.chain_terminators):
        distance = _peptide_distance(first, second)
        if distance > options.max_bond:
            continue
        if "O" not in first.atoms:
            continue
        samples.append(
            (
                distance,
                bond_angle(first.coord("CA"), first.coord("C"), second.coord("N")),
                bond_angle(first.coord("C"), second.coord("N"), second.coord("CA")),
                bond_angle(first.coord("O"), first.coord("C"), second.coord("N")),
                dihedral_angle(
                    first.coord("O"), first.coord("C"), second.coord("N"), second.coord("CA")
                ),
            )
        )

    if len(samples) < MIN_GEOMETRY_SAMPLES:
        return BackboneGeometry(
            c_n=STANDARD_BACKBONE["c_n"],
            ca_c_n=STANDARD_BACKBONE["ca_c_n"],
            c_n_ca=STANDARD_BACKBONE["c_n_ca"],
            o_c_n=STANDARD_BACKBONE["o_c_n"],
            o_c_n_ca=STANDARD_BACKBONE["o_c_n_ca"],
            sample_size=len(samples),
            source="standard",
        )

    values = np.array(samples, dtype=float)
    return BackboneGeometry(
        c_n=float(np.median(values[:, 0])),
        ca_c_n=float(np.median(values[:, 1])),
        c_n_ca=float(np.median(values[:, 2])),
        o_c_n=float(np.median(values[:, 3])),
        o_c_n_ca=float(np.median(values[:, 4])),
        sample_size=len(samples),
        source="measured",
    )


def _detect(
    residues: Sequence[_Residue],
    options: ChainBreakOptions,
    terminators: FrozenSet[ResidueKey] = frozenset(),
) -> List[Tuple[ChainBreak, _Residue, _Residue]]:
    chain = normalize_chain_id(options.chain, default=None)
    found: List[Tuple[ChainBreak, _Residue, _Residue]] = []
    for first, second in _consecutive_pairs(residues, chain, terminators):
        distance = _peptide_distance(first, second)
        if distance <= options.max_bond:
            continue
        found.append(
            (
                ChainBreak(
                    chain_id=first.chain_id,
                    before_res_seq=first.res_seq,
                    before_resname=first.resname,
                    after_res_seq=second.res_seq,
                    after_resname=second.resname,
                    distance=distance,
                ),
                first,
                second,
            )
        )
    return found


def find_chain_breaks(
    structure: StructureData, options: Optional[ChainBreakOptions] = None
) -> List[ChainBreak]:
    """Consecutive residue pairs whose peptide bond is too long to be real."""
    options = options or ChainBreakOptions()
    validate_chain_break_options(options)
    residues = _group_residues(structure.atoms)
    return [item[0] for item in _detect(residues, options, structure.chain_terminators)]


def _place_nme(
    before: _Residue, geometry: BackboneGeometry
) -> Tuple[NDArray[np.float64], NDArray[np.float64]]:
    """NME nitrogen and methyl carbon, continuing the real psi of the capped residue.

    The carbonyl oxygen is anti to the next nitrogen across psi, so the residue's own O
    fixes where the NME nitrogen has to go; nothing is assumed.
    """
    n_atom, ca_atom, c_atom = before.coord("N"), before.coord("CA"), before.coord("C")
    psi = dihedral_angle(n_atom, ca_atom, c_atom, before.coord("O")) + 180.0
    nme_n = place_atom_nerf(n_atom, ca_atom, c_atom, geometry.c_n, geometry.ca_c_n, psi)
    nme_ch3 = place_atom_nerf(ca_atom, c_atom, nme_n, NME_N_CH3, geometry.c_n_ca, OMEGA_TRANS)
    return nme_n, nme_ch3


def _place_ace(
    after: _Residue, geometry: BackboneGeometry, phi: float
) -> Tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """ACE methyl, carbonyl carbon and oxygen, built backwards off the capped residue."""
    n_atom, ca_atom, c_atom = after.coord("N"), after.coord("CA"), after.coord("C")
    ace_c = place_atom_nerf(c_atom, ca_atom, n_atom, geometry.c_n, geometry.c_n_ca, phi)
    ace_ch3 = place_atom_nerf(ca_atom, n_atom, ace_c, ACE_C_CH3, geometry.ca_c_n, OMEGA_TRANS)
    ace_o = place_atom_nerf(ca_atom, n_atom, ace_c, ACE_C_O, geometry.o_c_n, geometry.o_c_n_ca)
    return ace_ch3, ace_c, ace_o


def _clearance(positions: Sequence[NDArray[np.float64]], obstacles: NDArray[np.float64]) -> float:
    if obstacles.size == 0:
        return float("inf")
    return min(
        float(np.min(np.linalg.norm(obstacles - position, axis=1))) for position in positions
    )


def _choose_ace_phi(
    after: _Residue,
    geometry: BackboneGeometry,
    obstacles: NDArray[np.float64],
    min_clearance: float,
) -> Tuple[float, float]:
    """Pick the ACE orientation with room around it.

    The capped residue has no preceding residue, so its phi is not determined by the
    structure and the cap may be turned freely about the N-CA bond. Every orientation is
    scored by how close it puts the three cap atoms to the rest of the structure; among
    those with enough room the one nearest a helical phi is taken, so the choice is
    reproducible rather than merely the first that fits.
    """
    scored: List[Tuple[float, float]] = []
    phi = -180.0
    while phi < 180.0:
        clearance = _clearance(list(_place_ace(after, geometry, phi)), obstacles)
        scored.append((phi, clearance))
        phi += PHI_SCAN_STEP

    acceptable = [(value, clearance) for value, clearance in scored if clearance >= min_clearance]
    if acceptable:
        return min(acceptable, key=lambda item: abs(item[0] - PREFERRED_ACE_PHI))
    return max(scored, key=lambda item: item[1])


def _free_slot(
    used: Dict[str, Set[Tuple[int, str]]], chain_id: str, preferred: int, fallback: int
) -> Tuple[int, str]:
    """A residue slot for a cap: the preferred number, else an insertion code.

    A break whose two sides are numbered consecutively leaves no free number between
    them, so the cap is given the preceding residue's number and the next free insertion
    code. Order in the file, not the number, is what tleap and pdb4amber read.
    """
    taken = used.setdefault(chain_id, set())
    if (preferred, "") not in taken:
        taken.add((preferred, ""))
        return preferred, ""
    for code in "ABCDEFGHIJKLMNOPQRSTUVWXYZ":
        if (fallback, code) not in taken:
            taken.add((fallback, code))
            return fallback, code
    raise ValueError(f"no free residue slot for a cap near residue {fallback} of chain {chain_id}")


def _cap_atom(
    name: str,
    element: str,
    resname: str,
    template: AtomRecord,
    res_seq: int,
    insertion_code: str,
    position: NDArray[np.float64],
) -> AtomRecord:
    return AtomRecord(
        record="ATOM",
        serial=0,
        name=name,
        resname=resname,
        chain_id=template.chain_id,
        res_seq=res_seq,
        insertion_code=insertion_code,
        x=float(position[0]),
        y=float(position[1]),
        z=float(position[2]),
        occupancy=1.0,
        bfactor=0.0,
        element=element,
        altloc="",
        model=template.model,
    )


def cap_chain_breaks(
    structure: StructureData, options: Optional[ChainBreakOptions] = None
) -> Tuple[StructureData, ChainBreakResult]:
    """Write ACE/NME caps into every detected chain break."""
    options = options or ChainBreakOptions()
    validate_chain_break_options(options)
    nme_resname = normalize_residue_name(options.nme_resname)
    ace_resname = normalize_residue_name(options.ace_resname)

    geometry = measure_backbone_geometry(structure, options)
    residues = _group_residues(structure.atoms)
    detected = _detect(residues, options, structure.chain_terminators)
    breaks = [item[0] for item in detected]
    if not detected:
        return structure, ChainBreakResult(breaks=[], capped=[], added_count=0, geometry=geometry)

    used: Dict[str, Set[Tuple[int, str]]] = {}
    for residue in residues:
        used.setdefault(residue.chain_id, set()).add((residue.res_seq, residue.insertion_code))

    coords = np.array([[atom.x, atom.y, atom.z] for atom in structure.atoms], dtype=float)
    insert_after: Dict[int, List[AtomRecord]] = {}
    insert_before: Dict[int, List[AtomRecord]] = {}
    capped: List[CappedBreak] = []

    for chain_break, before, after in detected:
        nme_n, nme_ch3 = _place_nme(before, geometry)
        nme_seq, nme_code = _free_slot(used, before.chain_id, before.res_seq + 1, before.res_seq)
        nme_atoms = [
            _cap_atom("N", "N", nme_resname, before.atoms["C"], nme_seq, nme_code, nme_n),
            # The methyl carbon is written as "C": AmberTools renamed the NME template
            # at some point between 21.10 (N, H, CH3, HH31-33) and 24.8 (N, H, C, H1-3),
            # and tleap >= 24.8 cannot type an NME whose methyl carbon is called "CH3".
            # ACE was not renamed and keeps "CH3" below.
            _cap_atom("C", "C", nme_resname, before.atoms["C"], nme_seq, nme_code, nme_ch3),
        ]

        # The ACE is scored against everything but its own residue, the NME included, so
        # the two caps of one break cannot be placed on top of each other.
        obstacles = np.vstack(
            [
                np.delete(coords, list(range(after.first, after.last + 1)), axis=0),
                np.array([nme_n, nme_ch3], dtype=float),
            ]
        )
        if options.ace_phi is None:
            phi, clearance = _choose_ace_phi(after, geometry, obstacles, options.min_clearance)
        else:
            phi = options.ace_phi
            clearance = _clearance(list(_place_ace(after, geometry, phi)), obstacles)

        ace_ch3, ace_c, ace_o = _place_ace(after, geometry, phi)
        ace_seq, ace_code = _free_slot(used, after.chain_id, after.res_seq - 1, before.res_seq)
        ace_atoms = [
            _cap_atom("CH3", "C", ace_resname, after.atoms["N"], ace_seq, ace_code, ace_ch3),
            _cap_atom("C", "C", ace_resname, after.atoms["N"], ace_seq, ace_code, ace_c),
            _cap_atom("O", "O", ace_resname, after.atoms["N"], ace_seq, ace_code, ace_o),
        ]

        insert_after.setdefault(before.last, []).extend(nme_atoms)
        insert_before.setdefault(after.first, []).extend(ace_atoms)
        capped.append(
            CappedBreak(
                chain_id=chain_break.chain_id,
                before_res_seq=chain_break.before_res_seq,
                after_res_seq=chain_break.after_res_seq,
                distance=chain_break.distance,
                nme_res_seq=nme_seq,
                nme_insertion_code=nme_code,
                ace_res_seq=ace_seq,
                ace_insertion_code=ace_code,
                ace_phi=phi,
                min_clearance=clearance,
            )
        )

    atoms: List[AtomRecord] = []
    for index, atom in enumerate(structure.atoms):
        atoms.extend(insert_before.get(index, []))
        atoms.append(atom)
        atoms.extend(insert_after.get(index, []))
    atoms = [replace(atom, serial=serial) for serial, atom in enumerate(atoms, start=1)]

    metadata = dict(structure.metadata)
    metadata["chain_breaks"] = " ".join(
        f"{item.chain_id}:{item.before_res_seq}-{item.after_res_seq}" for item in capped
    )
    return structure.with_atoms(atoms, metadata=metadata), ChainBreakResult(
        breaks=breaks,
        capped=capped,
        added_count=5 * len(capped),
        geometry=geometry,
    )
