#!/usr/bin/env python3
"""Run the frozen structural benchmark and export data-backed SVG figures."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from oligoswitch.geometry import (  # noqa: E402
    centroid_distance_summary,
    partner_vector_angle_degrees,
    radius_of_gyration,
)
from oligoswitch.interfaces import all_interfaces  # noqa: E402
from oligoswitch.pdbio import parse_pdb  # noqa: E402
from oligoswitch.provenance import provenance_record, write_json  # noqa: E402
from oligoswitch.qc import score_assembly  # noqa: E402


def write_csv(path: Path, records: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def strongest_pair(interfaces: list[object]) -> tuple[str, str]:
    if not interfaces:
        raise ValueError("Assembly has no chain interfaces")
    return interfaces[0].chain_a, interfaces[0].chain_b


def svg_bar_chart(records: list[dict[str, object]], destination: Path) -> None:
    width, height = 980, 520
    margin_left, margin_right, margin_top, margin_bottom = 100, 30, 55, 120
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom
    values = [float(record["strongest_interface_residue_contacts"]) for record in records]
    maximum = max(values) * 1.12
    bar_width = plot_width / len(records) * 0.68
    step = plot_width / len(records)
    colors = {"dimer": "#2C7FB8", "tetramer": "#D95F0E"}
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>text{font-family:Arial,sans-serif;fill:#1a1a1a}.axis{stroke:#222;stroke-width:1.2}.grid{stroke:#d9d9d9;stroke-width:0.8}</style>',
        '<text x="100" y="28" font-size="20" font-weight="700">Benchmark interface-contact burden</text>',
        '<text x="100" y="47" font-size="12" fill="#555">Protein residue pairs within 5.0 Angstrom in the strongest chain interface</text>',
    ]
    for tick in range(0, 6):
        value = maximum * tick / 5
        y = margin_top + plot_height - plot_height * value / maximum
        lines.append(f'<line class="grid" x1="{margin_left}" y1="{y:.1f}" x2="{width-margin_right}" y2="{y:.1f}"/>')
        lines.append(f'<text x="{margin_left-10}" y="{y+4:.1f}" text-anchor="end" font-size="11">{value:.0f}</text>')
    lines.append(f'<line class="axis" x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top+plot_height}"/>')
    lines.append(f'<line class="axis" x1="{margin_left}" y1="{margin_top+plot_height}" x2="{width-margin_right}" y2="{margin_top+plot_height}"/>')
    for index, record in enumerate(records):
        x = margin_left + step * index + (step - bar_width) / 2
        value = float(record["strongest_interface_residue_contacts"])
        bar_height = plot_height * value / maximum
        y = margin_top + plot_height - bar_height
        color = colors[str(record["expected_state"])]
        lines.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bar_width:.1f}" height="{bar_height:.1f}" fill="{color}" rx="2"/>')
        lines.append(f'<text x="{x+bar_width/2:.1f}" y="{y-6:.1f}" text-anchor="middle" font-size="11">{value:.0f}</text>')
        label = f'{record["pdb_id"]} ({record["expected_state"]})'
        lines.append(f'<text x="{x+bar_width/2:.1f}" y="{margin_top+plot_height+18}" text-anchor="end" font-size="11" transform="rotate(-48 {x+bar_width/2:.1f} {margin_top+plot_height+18})">{label}</text>')
    lines.append(f'<text x="20" y="{margin_top+plot_height/2}" font-size="12" transform="rotate(-90 20 {margin_top+plot_height/2})">Residue-contact pairs</text>')
    lines.append('</svg>')
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    manifest_path = ROOT / "data/manifests/benchmark_structures.csv"
    results_dir = ROOT / "results/benchmark"
    figure_dir = ROOT / "figures/benchmark"
    with manifest_path.open(newline="", encoding="utf-8") as handle:
        manifest = list(csv.DictReader(handle))
    assembly_records: list[dict[str, object]] = []
    interface_records: list[dict[str, object]] = []
    parsed: dict[str, object] = {}
    primary_pairs: dict[str, tuple[str, str]] = {}
    input_paths: list[Path] = [manifest_path]
    for row in manifest:
        pdb_id = row["pdb_id"].upper()
        path = ROOT / "data/raw" / f'{pdb_id}-assembly{row["assembly_id"]}.pdb'
        if not path.exists():
            raise FileNotFoundError(f"Missing {path}. Run scripts/download_assemblies.py first.")
        input_paths.append(path)
        atoms = parse_pdb(path)
        interfaces = all_interfaces(atoms)
        qc = score_assembly(atoms, interfaces, int(row["expected_chain_count"]))
        parsed[pdb_id] = atoms
        primary_pairs[pdb_id] = strongest_pair(interfaces)
        strongest = interfaces[0]
        geometry = centroid_distance_summary(atoms)
        assembly_records.append(
            {
                "family_id": row["family_id"],
                "pdb_id": pdb_id,
                "assembly_id": row["assembly_id"],
                "expected_state": row["expected_state"],
                "expected_chain_count": int(row["expected_chain_count"]),
                "observed_chain_count": qc.chain_count,
                "qc_pass": qc.pass_primary_qc,
                "qc_reasons": qc.reasons,
                "minimum_chain_length": qc.minimum_chain_length,
                "maximum_chain_length": qc.maximum_chain_length,
                "ca_completeness_proxy": round(qc.ca_completeness_proxy, 6),
                "strongest_interface_residue_contacts": strongest.residue_contacts,
                "strongest_interface_residues": qc.strongest_interface_residues,
                "radius_of_gyration": round(radius_of_gyration(atoms), 6),
                **{key: round(value, 6) for key, value in geometry.items()},
            }
        )
        for rank, feature in enumerate(interfaces, start=1):
            interface_records.append(
                {
                    "family_id": row["family_id"],
                    "pdb_id": pdb_id,
                    "expected_state": row["expected_state"],
                    "interface_rank": rank,
                    **feature.__dict__,
                }
            )
    comparison_records: list[dict[str, object]] = []
    comparisons = [
        ("pyrR", "1A3C", "1NON"),
        ("pyrR", "1A3C", "1W30"),
        ("triosephosphate_isomerase", "1TIM", "1B9B"),
        ("triosephosphate_isomerase", "1HTI", "1B9B"),
        ("triosephosphate_isomerase", "4TIM", "1B9B"),
        ("triosephosphate_isomerase", "5TIM", "1B9B"),
    ]
    for family, reference_id, mobile_id in comparisons:
        ref_a, ref_b = primary_pairs[reference_id]
        mob_a, mob_b = primary_pairs[mobile_id]
        first = partner_vector_angle_degrees(parsed[reference_id], ref_a, ref_b, parsed[mobile_id], mob_a, mob_b)
        second = partner_vector_angle_degrees(parsed[reference_id], ref_a, ref_b, parsed[mobile_id], mob_b, mob_a)
        best = min((first, second), key=lambda item: item["partner_vector_angle_degrees"])
        comparison_records.append(
            {
                "family_id": family,
                "reference_pdb": reference_id,
                "mobile_pdb": mobile_id,
                "reference_state": next(r["expected_state"] for r in manifest if r["pdb_id"].upper() == reference_id),
                "mobile_state": next(r["expected_state"] for r in manifest if r["pdb_id"].upper() == mobile_id),
                **{key: round(value, 6) for key, value in best.items()},
            }
        )
    write_csv(results_dir / "assembly_features.csv", assembly_records)
    write_csv(results_dir / "interface_features.csv", interface_records)
    write_csv(results_dir / "homolog_geometry.csv", comparison_records)
    svg_bar_chart(assembly_records, figure_dir / "benchmark_interface_contacts.svg")
    (figure_dir / "benchmark_interface_contacts.csv").write_text(
        (results_dir / "assembly_features.csv").read_text(encoding="utf-8"), encoding="utf-8"
    )
    provenance = provenance_record(input_paths, ROOT)
    provenance["outputs"] = [
        "results/benchmark/assembly_features.csv",
        "results/benchmark/interface_features.csv",
        "results/benchmark/homolog_geometry.csv",
        "figures/benchmark/benchmark_interface_contacts.svg",
    ]
    write_json(results_dir / "provenance.json", provenance)
    summary = {
        "assemblies": len(assembly_records),
        "families": len({record["family_id"] for record in assembly_records}),
        "all_qc_pass": all(bool(record["qc_pass"]) for record in assembly_records),
        "comparisons": len(comparison_records),
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
