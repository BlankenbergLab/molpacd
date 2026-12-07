from __future__ import annotations

from typing import Iterable, List, Sequence, Tuple

import numpy as np
from numpy.typing import NDArray

from molpacd.models import AtomRecord, CapOptions, Opening

BACKBONE_NAMES = {"N", "CA", "C", "O"}


def coords_from_atoms(atoms: Sequence[AtomRecord]) -> NDArray[np.float64]:
    if not atoms:
        raise ValueError("no atoms selected for analysis")
    return np.array([[atom.x, atom.y, atom.z] for atom in atoms], dtype=float)


def select_atoms(atoms: Iterable[AtomRecord], options: CapOptions) -> List[AtomRecord]:
    selected: List[AtomRecord] = []

    for atom in atoms:
        if options.selection in {"ca", "backbone"} and atom.record != "ATOM":
            continue
        if options.selection == "ca" and atom.name.strip().upper() != "CA":
            continue
        if options.selection == "backbone" and atom.name.strip().upper() not in BACKBONE_NAMES:
            continue
        selected.append(atom)

    if len(selected) < 3:
        raise ValueError(
            f"selection {options.selection!r} produced {len(selected)} atoms; at least 3 required"
        )
    return selected


def normalize_vector(vector: NDArray[np.float64]) -> NDArray[np.float64]:
    norm = float(np.linalg.norm(vector))
    if norm == 0:
        raise ValueError("axis vector must not be zero")
    return vector / norm


def parse_axis(axis: str, coords: NDArray[np.float64]) -> NDArray[np.float64]:
    axis_value = axis.strip().lower()
    if axis_value == "auto":
        centered = coords - np.mean(coords, axis=0)
        covariance = np.cov(centered, rowvar=False)
        eigenvalues, eigenvectors = np.linalg.eigh(covariance)
        vector = eigenvectors[:, int(np.argmax(eigenvalues))]
        largest_component = int(np.argmax(np.abs(vector)))
        if vector[largest_component] < 0:
            vector = -vector
        return normalize_vector(vector)
    if axis_value == "x":
        return np.array([1.0, 0.0, 0.0])
    if axis_value == "y":
        return np.array([0.0, 1.0, 0.0])
    if axis_value == "z":
        return np.array([0.0, 0.0, 1.0])

    parts = axis.replace(",", " ").split()
    if len(parts) != 3:
        raise ValueError("axis must be auto, x, y, z, or a 3-value vector such as 0,0,1")
    try:
        vector = np.array([float(part) for part in parts], dtype=float)
    except ValueError as exc:
        raise ValueError("axis vector must contain numeric values") from exc
    return normalize_vector(vector)


def analyze_openings(
    atoms: Sequence[AtomRecord],
    options: CapOptions,
) -> Tuple[NDArray[np.float64], NDArray[np.float64], Opening, Opening]:
    coords = coords_from_atoms(atoms)
    center = np.mean(coords, axis=0)
    axis = parse_axis(options.axis, coords)
    projections = np.dot(coords - center, axis)

    negative = _opening_from_projection(
        coords=coords,
        center=center,
        axis=axis,
        projections=projections,
        side="negative",
        window=options.window,
        min_atoms=options.min_atoms,
    )
    positive = _opening_from_projection(
        coords=coords,
        center=center,
        axis=axis,
        projections=projections,
        side="positive",
        window=options.window,
        min_atoms=options.min_atoms,
    )
    return axis, center, negative, positive


def _opening_from_projection(
    coords: NDArray[np.float64],
    center: NDArray[np.float64],
    axis: NDArray[np.float64],
    projections: NDArray[np.float64],
    side: str,
    window: float,
    min_atoms: int,
) -> Opening:
    if side == "negative":
        limit = float(np.min(projections)) + window
        indices = np.where(projections <= limit)[0]
        if indices.size < min_atoms:
            indices = np.argsort(projections)[: min(min_atoms, len(projections))]
    else:
        limit = float(np.max(projections)) - window
        indices = np.where(projections >= limit)[0]
        if indices.size < min_atoms:
            indices = np.argsort(projections)[-min(min_atoms, len(projections)) :]

    opening_coords = coords[indices]
    raw_centroid = np.mean(opening_coords, axis=0)
    projection = float(np.dot(raw_centroid - center, axis))
    centroid = center + projection * axis
    offsets = opening_coords - centroid
    axial_offsets = np.outer(np.dot(offsets, axis), axis)
    radial_offsets = offsets - axial_offsets
    distances = np.linalg.norm(radial_offsets, axis=1)
    radius = float(np.mean(distances))
    return Opening(
        side="negative" if side == "negative" else "positive",
        atom_count=int(indices.size),
        centroid=coord_tuple(centroid),
        radius=radius,
        projection=projection,
    )


def generate_cap_disk(
    centroid: Sequence[float],
    axis: Sequence[float],
    radius: float,
    spacing: float,
    side_sign: float,
    inversion: float = 0.0,
) -> NDArray[np.float64]:
    if spacing <= 0:
        raise ValueError("spacing must be greater than zero")
    if radius <= 0:
        raise ValueError("opening radius must be greater than zero")
    if inversion < 0:
        raise ValueError("inversion must be zero or greater")

    center = np.array(centroid, dtype=float)
    cap_direction = normalize_vector(np.array(axis, dtype=float) * side_sign)
    center = center - inversion * cap_direction

    if abs(float(cap_direction[2])) < 0.9:
        perp1 = np.cross(cap_direction, np.array([0.0, 0.0, 1.0]))
    else:
        perp1 = np.cross(cap_direction, np.array([1.0, 0.0, 0.0]))
    perp1 = normalize_vector(perp1)
    perp2 = normalize_vector(np.cross(cap_direction, perp1))

    local_positions: List[Tuple[float, float]] = []
    row_spacing = spacing * np.sqrt(3.0) / 2.0
    y_values = np.arange(-radius, radius + row_spacing, row_spacing)
    for row_index, y_local in enumerate(y_values):
        max_x = np.sqrt(max(radius**2 - y_local**2, 0.0))
        x_offset = 0.5 * spacing if row_index % 2 else 0.0
        x_values = np.arange(-max_x, max_x + spacing, spacing) + x_offset
        for x_local in x_values:
            if x_local**2 + y_local**2 <= radius**2:
                local_positions.append((float(x_local), float(y_local)))

    if not local_positions:
        local_positions.append((0.0, 0.0))

    local = np.array(local_positions, dtype=float)
    local -= np.mean(local, axis=0)
    return np.array([center + x * perp1 + y * perp2 for x, y in local], dtype=float)


def filter_collisions(
    positions: NDArray[np.float64],
    existing_coords: NDArray[np.float64],
    min_clearance: float,
) -> Tuple[NDArray[np.float64], int]:
    if min_clearance <= 0 or existing_coords.size == 0:
        return positions, 0

    kept = []
    skipped = 0
    for position in positions:
        distances = np.linalg.norm(existing_coords - position, axis=1)
        if float(np.min(distances)) < min_clearance:
            skipped += 1
        else:
            kept.append(position)

    if not kept:
        return np.empty((0, 3), dtype=float), skipped
    return np.array(kept, dtype=float), skipped


def principal_axis_pca(
    coords: NDArray[np.float64],
) -> Tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Center and PCA principal axis of a point cloud, oriented toward +z."""
    center = np.mean(coords, axis=0)
    centered = coords - center
    covariance = np.cov(centered, rowvar=False)
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    axis = eigenvectors[:, int(np.argmax(eigenvalues))]
    if axis[2] < 0:
        axis = -axis
    return center, normalize_vector(axis)


def barrel_radii(
    coords: NDArray[np.float64],
    center: NDArray[np.float64],
    axis: NDArray[np.float64],
) -> Tuple[float, float, float, float]:
    """Estimate a beta-barrel-like inner/outer radius and axial extent.

    Returns ``(inner_radius, outer_radius, z_min, z_max)`` relative to
    ``center``/``axis``. The inner radius is approximated as 60% of the mean
    radial distance, which is typical for beta barrel backbone geometry.
    """
    relative = coords - center
    projections = np.dot(relative, axis)
    z_min = float(np.min(projections))
    z_max = float(np.max(projections))

    axial = np.outer(projections, axis)
    radial = relative - axial
    distances = np.linalg.norm(radial, axis=1)

    inner_radius = float(np.mean(distances)) * 0.6
    outer_radius = float(np.max(distances))
    return inner_radius, outer_radius, z_min, z_max


def point_inside_cylinder(
    point: NDArray[np.float64],
    center: NDArray[np.float64],
    axis: NDArray[np.float64],
    inner_radius: float,
    z_min: float,
    z_max: float,
    margin: float,
) -> bool:
    """Whether `point` falls inside the axial cylinder defined by the other arguments."""
    relative = point - center
    z_proj = float(np.dot(relative, axis))
    if z_proj < z_min - margin or z_proj > z_max + margin:
        return False
    radial = relative - z_proj * axis
    radial_distance = float(np.linalg.norm(radial))
    return radial_distance < inner_radius + margin


def coord_tuple(values: NDArray[np.float64]) -> Tuple[float, float, float]:
    return (float(values[0]), float(values[1]), float(values[2]))


def bond_angle(a: NDArray[np.float64], b: NDArray[np.float64], c: NDArray[np.float64]) -> float:
    """Angle a-b-c in degrees."""
    v1 = a - b
    v2 = c - b
    denominator = float(np.linalg.norm(v1) * np.linalg.norm(v2))
    if denominator == 0:
        raise ValueError("cannot measure an angle with coincident atoms")
    cosine = float(np.dot(v1, v2)) / denominator
    return float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))


def dihedral_angle(
    a: NDArray[np.float64],
    b: NDArray[np.float64],
    c: NDArray[np.float64],
    d: NDArray[np.float64],
) -> float:
    """Dihedral a-b-c-d in degrees, in (-180, 180]."""
    b0 = a - b
    b1 = c - b
    b2 = d - c
    norm = float(np.linalg.norm(b1))
    if norm == 0:
        raise ValueError("cannot measure a dihedral with coincident atoms")
    b1 = b1 / norm
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(float(np.dot(np.cross(b1, v), w)), float(np.dot(v, w)))))


def place_atom_nerf(
    a: NDArray[np.float64],
    b: NDArray[np.float64],
    c: NDArray[np.float64],
    bond: float,
    angle: float,
    dihedral: float,
) -> NDArray[np.float64]:
    """Position a fourth atom from internal coordinates relative to atoms a-b-c.

    Natural extension reference frame: the new atom sits ``bond`` from ``c``, at ``angle``
    (degrees) for b-c-new, and at ``dihedral`` (degrees) for a-b-c-new. This is how a cap
    residue is built onto a backbone whose own geometry supplies the internal coordinates.
    """
    if bond <= 0:
        raise ValueError("bond length must be greater than zero")
    angle_rad = np.radians(angle)
    dihedral_rad = np.radians(dihedral)

    bc = c - b
    bc_norm = float(np.linalg.norm(bc))
    if bc_norm == 0:
        raise ValueError("cannot place an atom from coincident reference atoms")
    bc = bc / bc_norm

    normal = np.cross(b - a, bc)
    normal_norm = float(np.linalg.norm(normal))
    if normal_norm == 0:
        raise ValueError("cannot place an atom from collinear reference atoms")
    normal = normal / normal_norm
    in_plane = np.cross(normal, bc)

    offset = np.array(
        [
            -bond * np.cos(angle_rad),
            bond * np.sin(angle_rad) * np.cos(dihedral_rad),
            bond * np.sin(angle_rad) * np.sin(dihedral_rad),
        ],
        dtype=float,
    )
    return c + offset[0] * bc + offset[1] * in_plane + offset[2] * normal
