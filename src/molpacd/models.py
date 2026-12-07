from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, FrozenSet, List, Literal, Optional, Tuple

import numpy as np
from numpy.typing import NDArray

Selection = Literal["ca", "backbone", "all"]
Sides = Literal["both", "positive", "negative"]


@dataclass(frozen=True)
class AtomRecord:
    record: str
    serial: int
    name: str
    resname: str
    chain_id: str
    res_seq: int
    x: float
    y: float
    z: float
    occupancy: float = 1.0
    bfactor: float = 0.0
    element: str = ""
    altloc: str = ""
    insertion_code: str = ""
    model: int = 1

    @property
    def coord(self) -> NDArray[np.float64]:
        return np.array([self.x, self.y, self.z], dtype=float)


@dataclass(frozen=True)
class StructureData:
    atoms: List[AtomRecord]
    source_format: Literal["pdb", "cif"]
    header_lines: List[str] = field(default_factory=list)
    metadata: Dict[str, str] = field(default_factory=dict)
    #: Residues that a TER record marks as the last one of a molecule, keyed the
    #: same way as an atom: (model, chain_id, res_seq, insertion_code). Two molecules
    #: that share a chain identifier are otherwise indistinguishable from one molecule
    #: with a gap in it, so this is what keeps their real termini from being capped
    #: together. Empty for mmCIF, which has no TER record and names its molecules.
    chain_terminators: FrozenSet[Tuple[int, str, int, str]] = frozenset()

    def residue_names(self) -> set[str]:
        return {atom.resname.upper() for atom in self.atoms}

    def model_ids(self) -> set[int]:
        return {atom.model for atom in self.atoms}

    def with_atoms(
        self,
        atoms: List[AtomRecord],
        metadata: Optional[Dict[str, str]] = None,
    ) -> "StructureData":
        return StructureData(
            atoms=atoms,
            source_format=self.source_format,
            header_lines=list(self.header_lines),
            metadata=dict(self.metadata if metadata is None else metadata),
            chain_terminators=self.chain_terminators,
        )


@dataclass(frozen=True)
class CapOptions:
    axis: str = "auto"
    selection: Selection = "ca"
    sides: Sides = "both"
    spacing: float = 2.8
    radius_scale: float = 1.0
    window: float = 6.0
    min_atoms: int = 12
    chain: str = "Z"
    resname: Optional[str] = None
    atom_name: str = "O"
    element: str = "O"
    seed: Optional[int] = None
    min_clearance: float = 1.4
    shared_radius: bool = True
    inversion: float = 0.0


@dataclass(frozen=True)
class Opening:
    side: Literal["negative", "positive"]
    atom_count: int
    centroid: Tuple[float, float, float]
    radius: float
    projection: float


@dataclass(frozen=True)
class AnalysisResult:
    axis: Tuple[float, float, float]
    center: Tuple[float, float, float]
    negative: Opening
    positive: Opening


@dataclass(frozen=True)
class CapSideResult:
    side: Literal["negative", "positive"]
    requested_count: int
    added_count: int
    skipped_collision_count: int
    centroid: Tuple[float, float, float]
    radius: float


@dataclass(frozen=True)
class CapResult:
    resname: str
    chain: str
    atom_name: str
    added_count: int
    analysis: AnalysisResult
    sides: List[CapSideResult]
    serial_start: Optional[int] = None
    serial_end: Optional[int] = None
    res_seq_start: Optional[int] = None
    res_seq_end: Optional[int] = None


@dataclass(frozen=True)
class RemoveResult:
    removed_count: int
    resname: str
    chain: Optional[str]
    atom_name: Optional[str]


@dataclass(frozen=True)
class CavityLipidOptions:
    cavity_radius: Optional[float] = None
    margin: float = 2.0
    lipid_fragments_json: Optional[str] = None


@dataclass(frozen=True)
class CavityLipidResult:
    total_lipid_residues: int
    removed_lipid_residues: int
    kept_lipid_residues: int
    center: Tuple[float, float, float]
    axis: Tuple[float, float, float]
    inner_radius: float
    outer_radius: float
    z_min: float
    z_max: float
    margin: float


def validate_cavity_lipid_options(options: CavityLipidOptions) -> None:
    if options.margin < 0:
        raise ValueError("margin must be zero or greater")
    if options.cavity_radius is not None and options.cavity_radius <= 0:
        raise ValueError("cavity_radius must be greater than zero")


def validate_cap_options(options: CapOptions) -> None:
    if options.selection not in {"ca", "backbone", "all"}:
        raise ValueError("selection must be one of ca, backbone, or all")
    if options.sides not in {"both", "negative", "positive"}:
        raise ValueError("sides must be one of both, negative, or positive")
    if options.spacing <= 0:
        raise ValueError("spacing must be greater than zero")
    if options.radius_scale <= 0:
        raise ValueError("radius scale must be greater than zero")
    if options.window <= 0:
        raise ValueError("window must be greater than zero")
    if options.min_atoms < 3:
        raise ValueError("min_atoms must be at least 3")
    if options.min_clearance < 0:
        raise ValueError("min_clearance must be zero or greater")
    if not isinstance(options.shared_radius, bool):
        raise ValueError("shared_radius must be a boolean")
    if options.inversion < 0:
        raise ValueError("inversion must be zero or greater")
    normalize_chain_id(options.chain)
    atom_name = normalize_atom_name(options.atom_name)
    normalize_element(options.element, atom_name or "")


def normalize_chain_id(chain: Optional[str], default: Optional[str] = "Z") -> Optional[str]:
    cleaned = (chain or "").strip()
    if not cleaned:
        return default
    if len(cleaned) != 1:
        raise ValueError("chain identifier must be exactly one non-whitespace character")
    return cleaned


def normalize_atom_name(atom_name: Optional[str], default: Optional[str] = "O") -> Optional[str]:
    cleaned = (atom_name or "").strip().upper()
    if not cleaned:
        return default
    if len(cleaned) > 4 or any(char.isspace() for char in cleaned):
        raise ValueError("atom name must be 1 to 4 non-whitespace characters")
    return cleaned


def normalize_element(element: str, atom_name: str) -> str:
    cleaned = element.strip().upper()
    if not cleaned:
        cleaned = atom_name.strip().upper()[:1]
    if not 1 <= len(cleaned) <= 2 or not cleaned.isalpha():
        raise ValueError("element must be a 1 or 2 letter chemical symbol")
    return cleaned


# Standard protein backbone internal coordinates, used when a structure is too small to
# supply its own. Values are the ff14SB/Engh-Huber equilibrium geometry.
STANDARD_BACKBONE = {
    "c_n": 1.329,
    "ca_c_n": 116.2,
    "c_n_ca": 121.7,
    "o_c_n": 123.0,
    "o_c_n_ca": 0.0,
}
ACE_C_CH3 = 1.522
ACE_C_O = 1.229
NME_N_CH3 = 1.449


@dataclass(frozen=True)
class BackboneGeometry:
    """Internal coordinates of the peptide bond, measured or standard."""

    c_n: float
    ca_c_n: float
    c_n_ca: float
    o_c_n: float
    o_c_n_ca: float
    sample_size: int
    source: Literal["measured", "standard"]


@dataclass(frozen=True)
class ChainBreakOptions:
    max_bond: float = 2.0
    chain: Optional[str] = None
    ace_phi: Optional[float] = None
    # Non-bonded heavy atoms in contact sit near 3.4 A; below about 3 A a cap is strained
    # rather than merely close, so that is where an orientation stops being acceptable.
    min_clearance: float = 3.0
    nme_resname: str = "NME"
    ace_resname: str = "ACE"


@dataclass(frozen=True)
class ChainBreak:
    chain_id: str
    before_res_seq: int
    before_resname: str
    after_res_seq: int
    after_resname: str
    distance: float


@dataclass(frozen=True)
class CappedBreak:
    chain_id: str
    before_res_seq: int
    after_res_seq: int
    distance: float
    nme_res_seq: int
    nme_insertion_code: str
    ace_res_seq: int
    ace_insertion_code: str
    ace_phi: float
    min_clearance: float


@dataclass(frozen=True)
class ChainBreakResult:
    breaks: List[ChainBreak]
    capped: List[CappedBreak]
    added_count: int
    geometry: BackboneGeometry


@dataclass(frozen=True)
class OverlapOptions:
    min_distance: float = 0.5
    max_passes: int = 20


@dataclass(frozen=True)
class OverlapPair:
    first: str
    second: str
    distance: float


@dataclass(frozen=True)
class OverlapResult:
    atom_count: int
    min_distance: float
    initial_pairs: List[OverlapPair]
    initial_pair_count: int
    pair_moves: int
    passes: int
    moved_atom_count: int
    largest_displacement: float
    closest_remaining: Optional[float]


def validate_chain_break_options(options: ChainBreakOptions) -> None:
    if options.max_bond <= STANDARD_BACKBONE["c_n"]:
        raise ValueError(
            f"max_bond must be greater than a peptide bond ({STANDARD_BACKBONE['c_n']} A)"
        )
    if options.min_clearance < 0:
        raise ValueError("min_clearance must be zero or greater")
    if options.ace_phi is not None and not -180.0 <= options.ace_phi <= 180.0:
        raise ValueError("ace_phi must be between -180 and 180 degrees")
    normalize_chain_id(options.chain, default=None)


def validate_overlap_options(options: OverlapOptions) -> None:
    if not 0 < options.min_distance <= 1.0:
        raise ValueError(
            "min_distance must be greater than zero and at most 1.0 A, "
            "which is below the shortest bond between residues (about 1.33 A)"
        )
    if options.max_passes < 1:
        raise ValueError("max_passes must be at least one")
