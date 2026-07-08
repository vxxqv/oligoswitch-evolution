#!/usr/bin/env python3
"""Fail-fast audit for a repository release bundle."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from oligoswitch.provenance import sha256_file  # noqa: E402


REQUIRED = [
    "README.md",
    "LICENSE",
    "CITATION.cff",
    "pyproject.toml",
    ".github/workflows/unit-tests.yml",
    "workflow/Snakefile",
    "data/manifests/benchmark_structures.csv",
    "data/manifests/natural_structures.csv",
    "data/manifests/natural_family_candidates.tsv",
    "results/benchmark/assembly_features.csv",
    "results/benchmark/interface_features.csv",
    "results/benchmark/homolog_geometry.csv",
    "results/benchmark/provenance.json",
    "figures/benchmark/benchmark_interface_contacts.svg",
    "figures/benchmark/benchmark_geometry.png",
    "results/empirical_atlas/mapped_interface_contrasts.csv",
    "results/empirical_atlas/residue_position_events.csv",
    "results/empirical_atlas/pairwise_sequence_identity.csv",
    "results/empirical_atlas/assembly_principal_coordinates.csv",
    "results/empirical_atlas/hero_figure_metadata.json",
    "figures/main/fig01_empirical_structural_atlas.png",
    "figures/main/fig02_empirical_mechanism_atlas.png",
    "figures/main/fig03_residue_interface_rewiring.png",
    "results/next_steps/assembly_topology.tsv",
    "results/next_steps/topology_contrasts.tsv",
    "results/next_steps/natural_indel_events.tsv",
    "results/next_steps/interface_ligand_proximity.tsv",
    "results/next_steps/latent_validation.tsv",
    "results/next_steps/latent_paired_improvement_bootstrap.tsv",
    "results/next_steps/evidence_stability_surface.tsv",
    "results/next_steps/summary.json",
    "results/next_steps/alphafold_Q5FAC0.json",
    "results/next_steps/alphafold_Q9KCC6.json",
    "figures/main/consolidated/figure1_natural_atlas.png",
    "figures/main/consolidated/figure2_interface_rewiring.png",
    "figures/main/consolidated/figure3_latent_phylogenetics.png",
    "figures/main/consolidated/figure4_sequence_prediction.png",
    "figures/main/consolidated/figure5_paths_energy.png",
    "figures/main/consolidated/figure6_workflow.png",
    "docs/data_dictionary.md",
    "docs/full_scale_analysis_plan.md",
    "docs/blueprint_traceability.md",
    "results/validation/simulation_manifest.json",
    "figures/main/fig01_multiscale_workflow.png",
    "figures/main/fig02_ctmc_validation.png",
    "figures/main/fig03_stochastic_mapping.png",
    "figures/main/fig04_sequence_motif_validation.png",
    "figures/main/fig06_prediction_validation.png",
    "figures/main/fig07_mutational_paths.png",
    "figures/main/fig08_free_energy_validation.png",
    "R/stochastic_character_mapping.R",
    "R/fit_transition_models.R",
    "matlab/estimate_fes.m",
    "publish_github_zenodo.ps1",
]


def main() -> None:
    failures: list[str] = []
    forbidden_release_names = {
        "PROTEINS_submission_checklist.md",
        "renumber_references.py",
    }
    for relative in REQUIRED:
        path = ROOT / relative
        if not path.exists() or path.stat().st_size == 0:
            failures.append(f"missing_or_empty:{relative}")
    download_manifest = ROOT / "data/manifests/download_manifest.csv"
    if download_manifest.exists():
        with download_manifest.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                path = ROOT / row["local_path"]
                if not path.exists():
                    failures.append(f"download_missing:{row['local_path']}")
                elif sha256_file(path) != row["sha256"]:
                    failures.append(f"checksum_mismatch:{row['local_path']}")
    else:
        failures.append("missing:data/manifests/download_manifest.csv")
    for path in ROOT.rglob("*"):
        if not path.is_file() or any(part in {".git", ".venv", "work", "__pycache__"} for part in path.parts):
            continue
        relative = path.relative_to(ROOT)
        if "manuscript" in {part.lower() for part in relative.parts}:
            failures.append(f"manuscript_file_in_release:{relative}")
        if path.name in forbidden_release_names or path.suffix.lower() in {".docx", ".pdf", ".zip"}:
            failures.append(f"submission_or_archive_file_in_release:{relative}")
        if path.resolve() == Path(__file__).resolve():
            continue
        if path.suffix.lower() in {".pdb", ".png", ".pdf", ".docx", ".zip"}:
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        if "\u2014" in text:
            failures.append(f"em_dash:{path.relative_to(ROOT)}")
        prohibited = (("generative" + " " + "ai"), ("chat" + "gpt"))
        if any(term in text.lower() for term in prohibited):
            failures.append(f"unwanted_disclosure_or_metadata:{path.relative_to(ROOT)}")
    payload = {"ok": not failures, "failures": failures}
    print(json.dumps(payload, indent=2))
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
