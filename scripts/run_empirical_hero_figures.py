#!/usr/bin/env python3
"""Generate coordinate-derived empirical hero figures and frozen source tables."""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from oligoswitch.empirical_atlas import (  # noqa: E402
    mapped_interface_comparison,
    pairwise_sequence_identity,
    principal_coordinates,
)
from oligoswitch.geometry import partner_vector_angle_degrees  # noqa: E402
from oligoswitch.interfaces import all_interfaces  # noqa: E402
from oligoswitch.pdbio import atoms_by_chain, ca_trace, parse_pdb  # noqa: E402
from oligoswitch.provenance import provenance_record, sha256_file, write_json  # noqa: E402


INK = "#17212B"
MUTED = "#5C6773"
GRID = "#D9E0E6"
BLUE = "#256D9B"
BLUE_OPEN = "#DCEAF2"
ORANGE = "#C75B12"
ORANGE_OPEN = "#F5E3D5"
GOLD = "#B58A20"
OLIVE = "#6E7C33"
PINK = "#A64D79"
WHITE = "#FFFFFF"


def fonts():
    try:
        return {
            "title": ImageFont.truetype("arialbd.ttf", 54),
            "panel": ImageFont.truetype("arialbd.ttf", 38),
            "heading": ImageFont.truetype("arialbd.ttf", 31),
            "body": ImageFont.truetype("arial.ttf", 27),
            "small": ImageFont.truetype("arial.ttf", 22),
            "tiny": ImageFont.truetype("arial.ttf", 18),
            "mono": ImageFont.truetype("consola.ttf", 20),
        }
    except OSError:
        fallback = ImageFont.load_default()
        return {key: fallback for key in ("title", "panel", "heading", "body", "small", "tiny", "mono")}


F = fonts()


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def panel_label(draw: ImageDraw.ImageDraw, letter: str, title: str, x: int, y: int) -> None:
    draw.text((x, y), letter, fill=INK, font=F["panel"])
    draw.text((x + 48, y + 3), title, fill=INK, font=F["heading"])


def title_block(draw: ImageDraw.ImageDraw, title: str, subtitle: str) -> None:
    draw.text((90, 52), title, fill=INK, font=F["title"])
    draw.text((92, 118), subtitle, fill=MUTED, font=F["body"])


def structure_projection(draw: ImageDraw.ImageDraw, atoms, box, state: str) -> None:
    x0, y0, x1, y1 = box
    chains = atoms_by_chain(atoms)
    traces = []
    all_coordinates = []
    for chain in sorted(chains):
        _, coordinates, _ = ca_trace(atoms, chain)
        traces.append((chain, coordinates))
        all_coordinates.append(coordinates)
    merged = np.vstack(all_coordinates)
    centered = merged - merged.mean(axis=0)
    _, _, right = np.linalg.svd(centered, full_matrices=False)
    basis = right[:2].T
    projected = [(chain, (coords - merged.mean(axis=0)) @ basis) for chain, coords in traces]
    all_projected = np.vstack([coords for _, coords in projected])
    span = np.ptp(all_projected, axis=0)
    span[span == 0] = 1.0
    scale = min((x1 - x0 - 34) / span[0], (y1 - y0 - 34) / span[1])
    colors = [BLUE, ORANGE, GOLD, OLIVE, PINK, "#536B8C"]
    for index, (_, coordinates) in enumerate(projected):
        pts = []
        for px, py in coordinates:
            sx = (px - all_projected[:, 0].mean()) * scale + (x0 + x1) / 2
            sy = (py - all_projected[:, 1].mean()) * scale + (y0 + y1) / 2
            pts.append((float(sx), float(sy)))
        if len(pts) > 1:
            draw.line(pts, fill=colors[index % len(colors)], width=5, joint="curve")
    border = BLUE if state == "dimer" else ORANGE
    draw.rounded_rectangle(box, radius=18, outline=border, width=4)


def load_data():
    with (ROOT / "data/manifests/benchmark_structures.csv").open(newline="", encoding="utf-8") as handle:
        manifest = list(csv.DictReader(handle))
    with (ROOT / "results/benchmark/assembly_features.csv").open(newline="", encoding="utf-8") as handle:
        assembly = list(csv.DictReader(handle))
    assembly_lookup = {row["pdb_id"]: row for row in assembly}
    atoms = {}
    sequences = {}
    primary_pairs = {}
    input_paths = [ROOT / "data/manifests/benchmark_structures.csv"]
    for row in manifest:
        pdb_id = row["pdb_id"].upper()
        path = ROOT / "data/raw" / f"{pdb_id}-assembly{row['assembly_id']}.pdb"
        input_paths.append(path)
        atoms[pdb_id] = parse_pdb(path)
        interfaces = all_interfaces(atoms[pdb_id])
        primary_pairs[pdb_id] = (interfaces[0].chain_a, interfaces[0].chain_b)
        first_chain = sorted(atoms_by_chain(atoms[pdb_id]))[0]
        sequences[pdb_id] = ca_trace(atoms[pdb_id], first_chain)[0]
    return manifest, assembly_lookup, atoms, sequences, primary_pairs, input_paths


def comparison_table(manifest, assembly_lookup, atoms, primary_pairs):
    comparisons = [
        ("PyrR", "1A3C", "1NON"),
        ("PyrR", "1A3C", "1W30"),
        ("TIM", "1TIM", "1B9B"),
        ("TIM", "1HTI", "1B9B"),
        ("TIM", "4TIM", "1B9B"),
        ("TIM", "5TIM", "1B9B"),
    ]
    records = []
    position_records = []
    for family, reference, mobile in comparisons:
        ref_a, ref_b = primary_pairs[reference]
        mob_a, mob_b = primary_pairs[mobile]
        candidates = []
        for candidate in ((mob_a, mob_b), (mob_b, mob_a)):
            geometry = partner_vector_angle_degrees(
                atoms[reference], ref_a, ref_b, atoms[mobile], candidate[0], candidate[1]
            )
            candidates.append((geometry, candidate))
        geometry, mobile_pair = min(candidates, key=lambda item: item[0]["partner_vector_angle_degrees"])
        mapping = mapped_interface_comparison(
            atoms[reference], (ref_a, ref_b), atoms[mobile], mobile_pair
        )
        ref_interface = all_interfaces(atoms[reference])[0]
        mob_interface = next(
            feature for feature in all_interfaces(atoms[mobile])
            if {feature.chain_a, feature.chain_b} == set(mobile_pair)
        )
        record = {
            "family_id": family,
            "comparison": f"{reference} to {mobile}",
            "reference_pdb": reference,
            "mobile_pdb": mobile,
            "angle_degrees": round(float(geometry["partner_vector_angle_degrees"]), 6),
            "distance_delta_A": round(float(geometry["partner_distance_delta"]), 6),
            "anchor_rmsd_A": round(float(geometry["anchor_ca_rmsd"]), 6),
            "sequence_identity_proxy": round(float(geometry["sequence_identity_proxy"]), 6),
            "interface_footprint_jaccard": round(float(mapping["interface_footprint_jaccard"]), 6),
            "mapped_contact_jaccard": round(float(mapping["mapped_contact_jaccard"]), 6),
            "retained_interface_positions": mapping["retained_interface_positions"],
            "lost_interface_positions": mapping["lost_interface_positions"],
            "gained_interface_positions": mapping["gained_interface_positions"],
            "reference_interface_contacts": ref_interface.residue_contacts,
            "mobile_interface_contacts": mob_interface.residue_contacts,
            "delta_hydrophobic_fraction": round(mob_interface.hydrophobic_fraction - ref_interface.hydrophobic_fraction, 6),
            "delta_charged_fraction": round(mob_interface.charged_fraction - ref_interface.charged_fraction, 6),
            "delta_polar_fraction": round(mob_interface.polar_fraction - ref_interface.polar_fraction, 6),
            "delta_aromatic_fraction": round(mob_interface.aromatic_fraction - ref_interface.aromatic_fraction, 6),
            "mechanism_interpretation": "geometry-linked" if family == "PyrR" else "secondary-interface acquisition",
        }
        records.append(record)
        for category in ("retained", "lost", "gained", "substitution"):
            for position in mapping[f"{category}_positions"]:
                position_records.append({
                    "family_id": family,
                    "comparison": record["comparison"],
                    "category": category,
                    "reference_position_index": int(position),
                    "reference_length": int(mapping["reference_length"]),
                })
    return records, position_records


def draw_identity_heatmap(draw, sequences, order, x0, y0, size):
    matrix = pairwise_sequence_identity([sequences[pdb] for pdb in order])
    cell = size / len(order)
    for i in range(len(order)):
        for j in range(len(order)):
            value = matrix[i, j]
            if value < 0.05:
                color = (245, 247, 249)
            else:
                t = min(1.0, value)
                color = (
                    int(235 - 170 * t),
                    int(242 - 115 * t),
                    int(248 - 75 * t),
                )
            box = (x0 + j * cell, y0 + i * cell, x0 + (j + 1) * cell, y0 + (i + 1) * cell)
            draw.rectangle(box, fill=color, outline=WHITE)
            if i == j or value >= 0.35:
                draw.text((box[0] + 7, box[1] + 8), f"{value:.2f}", fill=INK, font=F["tiny"])
    for i, pdb in enumerate(order):
        draw.text((x0 - 68, y0 + i * cell + 9), pdb, fill=INK, font=F["tiny"])
        draw.text((x0 + i * cell + 5, y0 + size + 8), pdb, fill=INK, font=F["tiny"])
    return matrix


def figure1(manifest, assembly_lookup, atoms, sequences, destination):
    image = Image.new("RGB", (2400, 1800), WHITE)
    draw = ImageDraw.Draw(image)
    title_block(
        draw,
        "Empirical structural atlas of two oligomeric-state contrasts",
        "Eight deposited biological assemblies; chain traces are projected from experimental coordinates",
    )
    panel_label(draw, "A", "Assembly-resolved structural montage", 90, 185)
    order = ["1A3C", "1NON", "1W30", "1TIM", "1HTI", "4TIM", "5TIM", "1B9B"]
    for index, pdb in enumerate(order):
        row, column = divmod(index, 4)
        x0 = 105 + column * 565
        y0 = 250 + row * 440
        box = (x0, y0 + 46, x0 + 500, y0 + 365)
        state = assembly_lookup[pdb]["expected_state"]
        structure_projection(draw, atoms[pdb], box, state)
        family = "PyrR" if assembly_lookup[pdb]["family_id"] == "pyrR" else "TIM"
        draw.text((x0 + 4, y0), f"{pdb}  {family}", fill=INK, font=F["heading"])
        draw.text(
            (x0 + 4, y0 + 374),
            f"{state}; {assembly_lookup[pdb]['observed_chain_count']} chains; "
            f"{assembly_lookup[pdb]['strongest_interface_residue_contacts']} contacts",
            fill=MUTED,
            font=F["tiny"],
        )
    panel_label(draw, "B", "Pairwise sequence-identity blocks", 90, 1140)
    matrix = draw_identity_heatmap(draw, sequences, order, 130, 1220, 470)
    panel_label(draw, "C", "Evidence and scale", 760, 1140)
    cards = [
        ("8", "biological assemblies"),
        ("2", "homologous families"),
        ("6", "cross-state contrasts"),
        ("100%", "chain-count QC pass"),
    ]
    for i, (value, label) in enumerate(cards):
        x = 780 + (i % 2) * 470
        y = 1220 + (i // 2) * 190
        draw.rounded_rectangle((x, y, x + 420, y + 150), radius=18, fill="#F5F7F9", outline=GRID, width=3)
        draw.text((x + 28, y + 22), value, fill=BLUE if i < 2 else ORANGE, font=F["title"])
        draw.text((x + 28, y + 92), label, fill=MUTED, font=F["small"])
    panel_label(draw, "D", "Interpretation boundary", 1770, 1140)
    lines = [
        "Coordinate-derived pilot",
        "No population prevalence claim",
        "Deposited assembly labels",
        "Mechanistic contrasts are descriptive",
    ]
    for i, line in enumerate(lines):
        y = 1225 + i * 88
        draw.ellipse((1785, y + 7, 1811, y + 33), fill=BLUE if i < 2 else ORANGE)
        draw.text((1830, y), line, fill=INK, font=F["small"])
    draw.text((90, 1732), "Blue border: dimer. Orange border: tetramer. Projections preserve relative chain geometry within each assembly.", fill=MUTED, font=F["small"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    image.save(destination, dpi=(600, 600))
    return matrix


def draw_scatter(image, draw, records, box):
    x0, y0, x1, y1 = box
    left, right, top, bottom = 115, 35, 42, 90
    px0, py0, px1, py1 = x0 + left, y0 + top, x1 - right, y1 - bottom
    ymax = 8.0
    for tick in (0, 0.25, 0.5, 0.75, 1.0):
        x = px0 + tick * (px1 - px0)
        draw.line((x, py0, x, py1), fill=GRID, width=2)
        draw.text((x - 22, py1 + 12), f"{tick:.2f}", fill=MUTED, font=F["tiny"])
    for tick in (0, 2, 4, 6, 8):
        y = py1 - (tick / ymax) * (py1 - py0)
        draw.line((px0, y, px1, y), fill=GRID, width=2)
        draw.text((px0 - 32, y - 12), str(tick), fill=MUTED, font=F["tiny"])
    draw.line((px0, py0, px0, py1), fill=INK, width=4)
    draw.line((px0, py1, px1, py1), fill=INK, width=4)
    for row in records:
        x = px0 + float(row["interface_footprint_jaccard"]) * (px1 - px0)
        y = py1 - float(row["angle_degrees"]) / ymax * (py1 - py0)
        color = BLUE if row["family_id"] == "PyrR" else ORANGE
        draw.ellipse((x - 12, y - 12, x + 12, y + 12), fill=color, outline=INK, width=2)
        draw.text((x + 16, y - 15), str(row["comparison"]), fill=INK, font=F["tiny"])
    axis_title = "Angle (degrees)"
    axis_box = draw.textbbox((0, 0), axis_title, font=F["small"])
    axis_width = axis_box[2] - axis_box[0]
    axis_height = axis_box[3] - axis_box[1]
    axis_image = Image.new("RGBA", (axis_width + 12, axis_height + 12), (255, 255, 255, 0))
    axis_draw = ImageDraw.Draw(axis_image)
    axis_draw.text((6 - axis_box[0], 6 - axis_box[1]), axis_title, fill=INK, font=F["small"])
    axis_image = axis_image.rotate(90, expand=True, resample=Image.Resampling.BICUBIC)
    axis_x = px0 - 85
    axis_y = int(py0 + ((py1 - py0) - axis_image.height) / 2)
    image.paste(axis_image, (axis_x, axis_y), axis_image)
    draw.text(((px0 + px1) / 2 - 125, py1 + 50), "Interface footprint Jaccard", fill=INK, font=F["small"])


def figure2(records, assembly_lookup, destination):
    image = Image.new("RGB", (2400, 1800), WHITE)
    draw = ImageDraw.Draw(image)
    title_block(
        draw,
        "Mechanism atlas from geometry, interface retention, and chemistry",
        "All points and bars are derived from the eight-assembly empirical benchmark",
    )
    panel_label(draw, "A", "Geometry versus homologous interface retention", 90, 185)
    draw_scatter(image, draw, records, (90, 235, 1180, 920))

    panel_label(draw, "B", "Mapped interface-footprint decomposition", 1240, 185)
    bx0, by0, bx1, by1 = 1300, 285, 2335, 900
    maximum = max(int(r["retained_interface_positions"]) + int(r["lost_interface_positions"]) + int(r["gained_interface_positions"]) for r in records)
    for i, row in enumerate(records):
        y = by0 + i * 90
        draw.text((bx0, y + 11), str(row["comparison"]), fill=INK, font=F["small"])
        cursor = bx0 + 255
        for key, color in (("retained_interface_positions", BLUE), ("lost_interface_positions", ORANGE), ("gained_interface_positions", GOLD)):
            value = int(row[key])
            width = 660 * value / max(1, maximum)
            draw.rectangle((cursor, y, cursor + width, y + 48), fill=color, outline=WHITE)
            if value:
                draw.text((cursor + 6, y + 10), str(value), fill=WHITE if color != GOLD else INK, font=F["tiny"])
            cursor += width
    for i, (label, color) in enumerate((("retained", BLUE), ("lost", ORANGE), ("gained", GOLD))):
        x = bx0 + 270 + i * 240
        draw.rectangle((x, 840, x + 26, 866), fill=color)
        draw.text((x + 38, 838), label, fill=INK, font=F["tiny"])

    panel_label(draw, "C", "Interface-chemistry change", 90, 990)
    chem = ["delta_hydrophobic_fraction", "delta_charged_fraction", "delta_polar_fraction", "delta_aromatic_fraction"]
    chem_labels = ["Hydrophobic", "Charged", "Polar", "Aromatic"]
    cx0, cy0 = 340, 1080
    cell_w, cell_h = 130, 92
    limit = max(abs(float(r[key])) for r in records for key in chem) or 1.0
    for j, row in enumerate(records):
        draw.text((cx0 + j * cell_w + 4, cy0 - 48), str(row["reference_pdb"]), fill=INK, font=F["tiny"])
        draw.text((cx0 + j * cell_w + 4, cy0 - 24), str(row["mobile_pdb"]), fill=MUTED, font=F["tiny"])
    for i, (key, label) in enumerate(zip(chem, chem_labels, strict=True)):
        draw.text((100, cy0 + i * cell_h + 27), label, fill=INK, font=F["small"])
        for j, row in enumerate(records):
            value = float(row[key])
            magnitude = min(1.0, abs(value) / limit)
            base = (37, 109, 155) if value >= 0 else (199, 91, 18)
            color = tuple(int(245 + (component - 245) * magnitude) for component in base)
            box = (cx0 + j * cell_w, cy0 + i * cell_h, cx0 + (j + 1) * cell_w - 4, cy0 + (i + 1) * cell_h - 4)
            draw.rectangle(box, fill=color, outline=WHITE)
            draw.text((box[0] + 15, box[1] + 31), f"{value:+.3f}", fill=INK, font=F["tiny"])

    panel_label(draw, "D", "Standardized assembly feature space", 1240, 990)
    feature_names = ["strongest_interface_residue_contacts", "strongest_interface_residues", "radius_of_gyration", "centroid_distance_min", "centroid_distance_mean", "centroid_distance_max"]
    ids = list(assembly_lookup)
    features = np.array([[float(assembly_lookup[pdb][name]) for name in feature_names] for pdb in ids])
    coords, shares = principal_coordinates(features)
    dx0, dy0, dx1, dy1 = 1370, 1080, 2325, 1650
    span = np.ptp(coords, axis=0)
    span[span == 0] = 1.0
    for i, pdb in enumerate(ids):
        x = dx0 + 60 + (coords[i, 0] - coords[:, 0].min()) / span[0] * (dx1 - dx0 - 120)
        y = dy1 - 60 - (coords[i, 1] - coords[:, 1].min()) / span[1] * (dy1 - dy0 - 120)
        state = assembly_lookup[pdb]["expected_state"]
        family = assembly_lookup[pdb]["family_id"]
        fill = BLUE if family == "pyrR" else ORANGE
        outline = INK if state == "tetramer" else WHITE
        draw.ellipse((x - 16, y - 16, x + 16, y + 16), fill=fill, outline=outline, width=5)
        draw.text((x + 20, y - 15), pdb, fill=INK, font=F["tiny"])
    draw.line((dx0, dy1, dx1, dy1), fill=INK, width=3)
    draw.line((dx0, dy0, dx0, dy1), fill=INK, width=3)
    draw.text((dx0 + 300, dy1 + 18), f"PC1 ({shares[0]*100:.1f}% variance)", fill=INK, font=F["small"])
    draw.text((dx0 + 8, dy0 + 4), f"PC2 ({shares[1]*100:.1f}%)", fill=INK, font=F["small"])
    draw.text((90, 1732), "Filled color encodes family. In panel D, a dark outline denotes tetramer; an open outline denotes dimer.", fill=MUTED, font=F["small"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    image.save(destination, dpi=(600, 600))
    return coords, shares, ids


def figure3(records, position_records, destination):
    image = Image.new("RGB", (2400, 1800), WHITE)
    draw = ImageDraw.Draw(image)
    title_block(
        draw,
        "Residue-scale interface rewiring across empirical state contrasts",
        "Homologous anchor-chain positions mapped by global sequence alignment; substitutions and interface changes are shown separately",
    )
    panel_label(draw, "A", "Per-contrast positional maps", 90, 185)
    categories = {"retained": BLUE, "lost": ORANGE, "gained": GOLD, "substitution": MUTED}
    grouped = {}
    for row in position_records:
        grouped.setdefault((row["comparison"], row["category"]), []).append(int(row["reference_position_index"]))
    for i, record in enumerate(records):
        y = 290 + i * 190
        x0, x1 = 560, 2250
        draw.text((100, y + 18), str(record["comparison"]), fill=INK, font=F["heading"])
        mechanism = "geometry-linked" if record["family_id"] == "PyrR" else "secondary interface"
        draw.text((100, y + 60), mechanism, fill=MUTED, font=F["tiny"])
        length = max([int(row["reference_length"]) for row in position_records if row["comparison"] == record["comparison"]] or [1])
        for lane, category in enumerate(("retained", "lost", "gained", "substitution")):
            ly = y + lane * 34
            draw.line((x0, ly + 11, x1, ly + 11), fill=GRID, width=3)
            for position in grouped.get((record["comparison"], category), []):
                x = x0 + position / max(1, length - 1) * (x1 - x0)
                if category == "substitution":
                    draw.line((x, ly + 3, x, ly + 19), fill=categories[category], width=2)
                else:
                    draw.ellipse((x - 5, ly + 6, x + 5, ly + 16), fill=categories[category])
            draw.text((x0 - 120, ly - 2), category, fill=categories[category], font=F["tiny"])
        draw.text((x0, y + 140), "N terminus", fill=MUTED, font=F["tiny"])
        draw.text((x1 - 92, y + 140), "C terminus", fill=MUTED, font=F["tiny"])

    panel_label(draw, "B", "Family-level summary", 90, 1450)
    summary = []
    for family in ("PyrR", "TIM"):
        subset = [r for r in records if r["family_id"] == family]
        summary.append((family,
            np.median([float(r["angle_degrees"]) for r in subset]),
            np.median([float(r["interface_footprint_jaccard"]) for r in subset]),
            sum(int(r["gained_interface_positions"]) for r in subset),
        ))
    for i, (family, angle, overlap, gained) in enumerate(summary):
        x = 420 + i * 880
        color = BLUE if family == "PyrR" else ORANGE
        draw.rounded_rectangle((x, 1515, x + 760, 1690), radius=20, fill="#F5F7F9", outline=color, width=4)
        draw.text((x + 28, 1538), family, fill=color, font=F["heading"])
        draw.text((x + 28, 1590), f"median angle {angle:.2f} degrees", fill=INK, font=F["small"])
        draw.text((x + 28, 1628), f"median footprint Jaccard {overlap:.2f}; gained positions {gained}", fill=INK, font=F["small"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    image.save(destination, dpi=(600, 600))


def main():
    manifest, assembly_lookup, atoms, sequences, primary_pairs, input_paths = load_data()
    records, position_records = comparison_table(manifest, assembly_lookup, atoms, primary_pairs)
    results = ROOT / "results/empirical_atlas"
    figures = ROOT / "figures/main"
    write_csv(results / "mapped_interface_contrasts.csv", records)
    write_csv(results / "residue_position_events.csv", position_records)
    order = ["1A3C", "1NON", "1W30", "1TIM", "1HTI", "4TIM", "5TIM", "1B9B"]
    matrix = figure1(manifest, assembly_lookup, atoms, sequences, figures / "fig01_empirical_structural_atlas.png")
    identity_rows = []
    for i, first in enumerate(order):
        for j, second in enumerate(order):
            identity_rows.append({"pdb_a": first, "pdb_b": second, "sequence_identity_proxy": round(float(matrix[i, j]), 6)})
    write_csv(results / "pairwise_sequence_identity.csv", identity_rows)
    coords, shares, ids = figure2(records, assembly_lookup, figures / "fig02_empirical_mechanism_atlas.png")
    pca_rows = [{"pdb_id": pdb, "pc1": round(float(coords[i, 0]), 6), "pc2": round(float(coords[i, 1]), 6), "pc1_variance_share": round(float(shares[0]), 6), "pc2_variance_share": round(float(shares[1]), 6)} for i, pdb in enumerate(ids)]
    write_csv(results / "assembly_principal_coordinates.csv", pca_rows)
    figure3(records, position_records, figures / "fig03_residue_interface_rewiring.png")
    metadata = {
        "evidence_layer": "empirical_coordinate_derived_pilot",
        "assemblies": len(manifest),
        "families": 2,
        "contrasts": len(records),
        "contact_cutoff_A": 5.0,
        "mapping_rule": "global alignment; identical residues for conservative homologous contact mapping",
        "figures": [
            "figures/main/fig01_empirical_structural_atlas.png",
            "figures/main/fig02_empirical_mechanism_atlas.png",
            "figures/main/fig03_residue_interface_rewiring.png",
        ],
        "input_sha256": {str(path.relative_to(ROOT)): sha256_file(path) for path in input_paths},
        "interpretation_boundary": "descriptive pilot; no prevalence, causal-residue, or family-general inference",
    }
    write_json(results / "hero_figure_metadata.json", metadata)
    provenance = provenance_record(input_paths, ROOT)
    provenance["outputs"] = metadata["figures"] + [
        "results/empirical_atlas/mapped_interface_contrasts.csv",
        "results/empirical_atlas/residue_position_events.csv",
        "results/empirical_atlas/pairwise_sequence_identity.csv",
        "results/empirical_atlas/assembly_principal_coordinates.csv",
    ]
    write_json(results / "provenance.json", provenance)
    print(json.dumps({"figures": 3, "contrasts": len(records), "position_events": len(position_records)}, indent=2))


if __name__ == "__main__":
    main()
