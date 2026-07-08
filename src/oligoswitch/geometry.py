"""Assembly and homolog-pair geometry descriptors."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .alignment import needleman_wunsch
from .pdbio import Atom, atoms_by_chain, ca_trace


@dataclass(frozen=True)
class RigidTransform:
    rotation: np.ndarray
    translation: np.ndarray
    rmsd: float


def kabsch(mobile: np.ndarray, reference: np.ndarray) -> RigidTransform:
    if mobile.shape != reference.shape or mobile.ndim != 2 or mobile.shape[1] != 3:
        raise ValueError("Mobile and reference arrays must have shape (n, 3)")
    if len(mobile) < 3:
        raise ValueError("At least three matched points are required")
    mobile_center = mobile.mean(axis=0)
    reference_center = reference.mean(axis=0)
    covariance = (mobile - mobile_center).T @ (reference - reference_center)
    left, _, right_t = np.linalg.svd(covariance)
    rotation = left @ right_t
    if np.linalg.det(rotation) < 0:
        left[:, -1] *= -1
        rotation = left @ right_t
    translation = reference_center - mobile_center @ rotation
    fitted = mobile @ rotation + translation
    rmsd = float(np.sqrt(np.mean(np.sum((fitted - reference) ** 2, axis=1))))
    return RigidTransform(rotation=rotation, translation=translation, rmsd=rmsd)


def chain_centroids(atoms: list[Atom]) -> dict[str, np.ndarray]:
    grouped = atoms_by_chain(atoms)
    return {
        chain: np.mean(np.vstack([atom.coordinate for atom in chain_atoms]), axis=0)
        for chain, chain_atoms in grouped.items()
    }


def radius_of_gyration(atoms: list[Atom]) -> float:
    coordinates = np.vstack([atom.coordinate for atom in atoms])
    center = coordinates.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum((coordinates - center) ** 2, axis=1))))


def centroid_distance_summary(atoms: list[Atom]) -> dict[str, float]:
    centroids = list(chain_centroids(atoms).values())
    distances = [
        float(np.linalg.norm(centroids[i] - centroids[j]))
        for i in range(len(centroids))
        for j in range(i + 1, len(centroids))
    ]
    if not distances:
        return {"centroid_distance_min": 0.0, "centroid_distance_mean": 0.0, "centroid_distance_max": 0.0}
    return {
        "centroid_distance_min": float(min(distances)),
        "centroid_distance_mean": float(np.mean(distances)),
        "centroid_distance_max": float(max(distances)),
    }


def homolog_chain_transform(
    reference_atoms: list[Atom],
    reference_chain: str,
    mobile_atoms: list[Atom],
    mobile_chain: str,
) -> tuple[RigidTransform, int, float]:
    reference_sequence, reference_coordinates, _ = ca_trace(reference_atoms, reference_chain)
    mobile_sequence, mobile_coordinates, _ = ca_trace(mobile_atoms, mobile_chain)
    pairs = needleman_wunsch(reference_sequence, mobile_sequence)
    if len(pairs) < 3:
        raise ValueError("Fewer than three identical aligned residues")
    reference_indices = [i for i, _ in pairs]
    mobile_indices = [j for _, j in pairs]
    transform = kabsch(mobile_coordinates[mobile_indices], reference_coordinates[reference_indices])
    identity = len(pairs) / max(len(reference_sequence), len(mobile_sequence))
    return transform, len(pairs), float(identity)


def partner_vector_angle_degrees(
    reference_atoms: list[Atom],
    reference_anchor: str,
    reference_partner: str,
    mobile_atoms: list[Atom],
    mobile_anchor: str,
    mobile_partner: str,
) -> dict[str, float]:
    transform, matched, identity = homolog_chain_transform(
        reference_atoms, reference_anchor, mobile_atoms, mobile_anchor
    )
    ref_centroids = chain_centroids(reference_atoms)
    mob_centroids = chain_centroids(mobile_atoms)
    ref_vector = ref_centroids[reference_partner] - ref_centroids[reference_anchor]
    fitted_anchor = mob_centroids[mobile_anchor] @ transform.rotation + transform.translation
    fitted_partner = mob_centroids[mobile_partner] @ transform.rotation + transform.translation
    mob_vector = fitted_partner - fitted_anchor
    cosine = float(np.dot(ref_vector, mob_vector) / (np.linalg.norm(ref_vector) * np.linalg.norm(mob_vector)))
    cosine = float(np.clip(cosine, -1.0, 1.0))
    return {
        "anchor_ca_rmsd": transform.rmsd,
        "matched_identical_ca": float(matched),
        "sequence_identity_proxy": identity,
        "partner_vector_angle_degrees": float(np.degrees(np.arccos(cosine))),
        "partner_distance_delta": float(np.linalg.norm(mob_vector) - np.linalg.norm(ref_vector)),
    }
