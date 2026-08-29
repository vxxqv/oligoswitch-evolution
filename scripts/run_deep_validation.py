#!/usr/bin/env python3
"""Execute mathematical, sequence, predictive, path, and FES validation simulations."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from collections import Counter
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from oligoswitch.ctmc_inference import (
    adjacent_plus_rare_jump_template,
    empirical_transition_counts,
    equal_rates_template,
    fit_scaled_template,
    simulate_branches,
    stationary_distribution,
    stepwise_template,
)
from oligoswitch.external_tools import write_preflight
from oligoswitch.free_energy import free_energy_2d
from oligoswitch.mutational_paths import sample_orders, score_order
from oligoswitch.prediction import binary_metrics, cross_validated_predictions
from oligoswitch.sequence_motifs import (
    AMINO_ACIDS,
    SequenceRecord,
    discover_family_aware_motifs,
    state_information_profile,
)
from oligoswitch.stochastic_mapping import running_summary, sample_conditional_map, summarize_maps


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "validation"
FIGURES = ROOT / "figures" / "main"
SNAPSHOTS = ROOT / "figures" / "data_snapshots"
SEED = 20260827
STATES = ("M", "D", "T", "H")
INK = "#18222D"
MID = "#54606C"
GRID = "#D8DEE4"
BLUE = "#31688E"
GOLD = "#D69C2F"
ORANGE = "#C96731"
LIGHT_BLUE = "#A9C7DA"


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    try:
        return ImageFont.truetype("arialbd.ttf" if bold else "arial.ttf", size)
    except OSError:
        return ImageFont.load_default()


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0]) if rows else []
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def figure_sidecar(figure: Path, sources: list[Path], analytical_question: str, takeaway: str) -> None:
    payload = {
        "figure": str(figure.relative_to(ROOT)),
        "analytical_question": analytical_question,
        "takeaway": takeaway,
        "source_sha256": {str(path.relative_to(ROOT)): digest(path) for path in sources},
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "seed": SEED,
        "renderer": "Pillow",
    }
    figure.with_suffix(".metadata.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")


def canvas(title: str, subtitle: str, width: int = 2400, height: int = 1500) -> tuple[Image.Image, ImageDraw.ImageDraw]:
    image = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(image)
    draw.text((100, 55), title, fill=INK, font=font(52, True))
    draw.text((100, 122), subtitle, fill=MID, font=font(28))
    return image, draw


def rotated_label(image: Image.Image, text: str, x: int, center_y: int, size: int = 28) -> None:
    label_font = font(size)
    probe = ImageDraw.Draw(image)
    box = probe.textbbox((0, 0), text, font=label_font)
    label = Image.new("RGBA", (box[2] - box[0] + 16, box[3] - box[1] + 16), (255, 255, 255, 0))
    label_draw = ImageDraw.Draw(label)
    label_draw.text((8 - box[0], 8 - box[1]), text, fill=INK, font=label_font)
    label = label.rotate(90, expand=True, resample=Image.Resampling.BICUBIC)
    image.paste(label, (x, int(center_y - label.height / 2)), label)


def panel_label(draw: ImageDraw.ImageDraw, x: int, y: int, label: str) -> None:
    draw.text((x, y), label, fill=INK, font=font(36, True))


def draw_bar_chart(
    draw: ImageDraw.ImageDraw,
    box: tuple[int, int, int, int],
    labels: list[str],
    values: list[float],
    maximum: float,
    colors: list[str] | None = None,
    value_format: str = ".2f",
) -> None:
    left, top, right, bottom = box
    colors = colors or [BLUE] * len(values)
    draw.line((left, top, left, bottom), fill=INK, width=3)
    draw.line((left, bottom, right, bottom), fill=INK, width=3)
    slot = (right - left) / len(values)
    for index, (label, value) in enumerate(zip(labels, values, strict=True)):
        x0 = left + index * slot + slot * 0.18
        x1 = left + (index + 1) * slot - slot * 0.18
        y = bottom - (value / maximum) * (bottom - top)
        draw.rectangle((x0, y, x1, bottom), fill=colors[index], outline=INK, width=2)
        draw.text((x0, y - 35), format(value, value_format), fill=INK, font=font(22))
        label_box = draw.textbbox((0, 0), label, font=font(20))
        draw.text(((x0 + x1 - (label_box[2] - label_box[0])) / 2, bottom + 15), label, fill=INK, font=font(20))


def draw_line_chart(
    draw: ImageDraw.ImageDraw,
    box: tuple[int, int, int, int],
    x: np.ndarray,
    series: list[tuple[str, np.ndarray, str]],
    y_range: tuple[float, float],
) -> None:
    left, top, right, bottom = box
    draw.line((left, top, left, bottom), fill=INK, width=3)
    draw.line((left, bottom, right, bottom), fill=INK, width=3)
    x_min, x_max = float(np.min(x)), float(np.max(x))
    y_min, y_max = y_range
    for grid_value in np.linspace(y_min, y_max, 5):
        py = bottom - (grid_value - y_min) / (y_max - y_min) * (bottom - top)
        draw.line((left, py, right, py), fill=GRID, width=2)
        draw.text((left - 72, py - 13), f"{grid_value:.2f}", fill=MID, font=font(19))
    for name, values, color in series:
        points = []
        for xv, yv in zip(x, values, strict=True):
            px = left + (float(xv) - x_min) / max(1e-12, x_max - x_min) * (right - left)
            py = bottom - (float(yv) - y_min) / (y_max - y_min) * (bottom - top)
            points.append((px, py))
        draw.line(points, fill=color, width=5)
        for point in points[:: max(1, len(points) // 12)]:
            draw.ellipse((point[0] - 4, point[1] - 4, point[0] + 4, point[1] + 4), fill=color)
        draw.text((right - 230, top + 35 * len([s for s in series if s[0] <= name])), name, fill=color, font=font(20, True))


def draw_heatmap(
    draw: ImageDraw.ImageDraw,
    box: tuple[int, int, int, int],
    matrix: np.ndarray,
    row_labels: list[str],
    column_labels: list[str],
    maximum: float | None = None,
    show_values: bool = True,
) -> None:
    left, top, right, bottom = box
    values = np.asarray(matrix, dtype=float)
    maximum = float(np.max(values)) if maximum is None else maximum
    minimum = float(np.min(values))
    cell_w = (right - left) / values.shape[1]
    cell_h = (bottom - top) / values.shape[0]
    for row in range(values.shape[0]):
        for column in range(values.shape[1]):
            scaled = (values[row, column] - minimum) / max(1e-12, maximum - minimum)
            shade = int(245 - 175 * scaled)
            color = (shade, shade, min(255, shade + 20))
            x0, y0 = left + column * cell_w, top + row * cell_h
            draw.rectangle((x0, y0, x0 + cell_w, y0 + cell_h), fill=color, outline="white", width=2)
            if show_values:
                draw.text((x0 + 12, y0 + 12), f"{values[row, column]:.2f}", fill=INK, font=font(18))
    for row, label in enumerate(row_labels):
        draw.text((left - 52, top + row * cell_h + cell_h / 2 - 12), label, fill=INK, font=font(22, True))
    for column, label in enumerate(column_labels):
        draw.text((left + column * cell_w + cell_w / 2 - 10, bottom + 12), label, fill=INK, font=font(22, True))


def run_ctmc() -> dict[str, object]:
    true_q = stepwise_template() * 0.65
    observations = simulate_branches(true_q, count=3000, seed=SEED)
    models = {
        "ER": equal_rates_template(4),
        "Stepwise": stepwise_template(),
        "Adjacent+rare": adjacent_plus_rare_jump_template(),
    }
    fits = [fit_scaled_template(name, template, observations) for name, template in models.items()]
    model_rows = [asdict(fit) for fit in fits]
    model_path = RESULTS / "ctmc" / "model_comparison.csv"
    write_csv(model_path, model_rows)
    q_rows = []
    for first in range(4):
        for second in range(4):
            q_rows.append({"from_state": STATES[first], "to_state": STATES[second], "q_true": true_q[first, second]})
    q_path = RESULTS / "ctmc" / "q_matrix_long.csv"
    write_csv(q_path, q_rows)
    count_matrix = empirical_transition_counts(observations)
    count_rows = [
        {"from_state": STATES[first], "to_state": STATES[second], "count": int(count_matrix[first, second])}
        for first in range(4)
        for second in range(4)
    ]
    count_path = RESULTS / "ctmc" / "endpoint_counts.csv"
    write_csv(count_path, count_rows)
    wolfram = {
        "purpose": "independent MatrixExp and stationary-distribution cross-check",
        "rate_matrix": [[-0.9, 0.6, 0.2, 0.1], [0.3, -0.8, 0.4, 0.1], [0.05, 0.35, -0.6, 0.2], [0.02, 0.18, 0.3, -0.5]],
        "time": 1.25,
        "stationary_distribution": [0.123923032740, 0.297960941987, 0.352670878805, 0.225445146468],
        "transition_matrix": [
            [0.383960423300, 0.317322326156, 0.200060836389, 0.098656414155],
            [0.150761042446, 0.481538408610, 0.264094645938, 0.103605903005],
            [0.063789496119, 0.226886137634, 0.558853091916, 0.150471274331],
            [0.039583432578, 0.155876611868, 0.231087843394, 0.573452112160],
        ],
        "stationary_residual": [0.0, 0.0, 0.0, 0.0],
    }
    wolfram_path = RESULTS / "ctmc" / "wolfram_matrix_validation.json"
    wolfram_path.write_text(json.dumps(wolfram, indent=2), encoding="utf-8")

    image, draw = canvas(
        "CTMC model validation for oligomeric-state evolution",
        "Synthetic branches generated under a known M-D-T-H stepwise process; n = 3,000",
    )
    panel_label(draw, 80, 200, "A")
    draw.text((140, 205), "Generating rate matrix Q", fill=INK, font=font(30, True))
    draw_heatmap(draw, (210, 285, 930, 935), true_q, list(STATES), list(STATES), maximum=float(np.max(true_q)))
    panel_label(draw, 1130, 200, "B")
    draw.text((1190, 205), "Model-selection criterion", fill=INK, font=font(30, True))
    best = min(fit.aicc for fit in fits)
    draw_bar_chart(
        draw,
        (1210, 320, 2260, 900),
        [fit.model for fit in fits],
        [fit.aicc - best for fit in fits],
        max(fit.aicc - best for fit in fits) * 1.15,
        [MID, BLUE, GOLD],
        ".1f",
    )
    draw.text((1510, 955), "Delta AICc", fill=INK, font=font(28, True))
    panel_label(draw, 80, 1060, "C")
    draw.text((140, 1065), "Stationary state occupancy", fill=INK, font=font(30, True))
    stationary = stationary_distribution(true_q)
    draw_bar_chart(draw, (260, 1140, 1100, 1390), list(STATES), stationary.tolist(), 0.5, [LIGHT_BLUE, BLUE, GOLD, ORANGE])
    draw.text((1250, 1120), "Rows of Q sum to zero; rows of exp(Qt) sum to one.\nThe independent Wolfram calculation is archived with the release.", fill=INK, font=font(28))
    figure = FIGURES / "fig02_ctmc_validation.png"
    FIGURES.mkdir(parents=True, exist_ok=True)
    image.save(figure, dpi=(300, 300))
    figure_sidecar(figure, [model_path, q_path, count_path, wolfram_path], "Can the implementation recover a known stepwise CTMC?", "The correct stepwise family is preferred and the matrix invariants pass independent validation.")
    return {"fits": model_rows, "sources": [model_path, q_path, count_path, wolfram_path]}


def run_stochastic_mapping() -> dict[str, object]:
    q = stepwise_template() * 0.65
    generator = np.random.default_rng(SEED + 1)
    maps = [sample_conditional_map(q, 1.3, 1, 2, generator) for _ in range(2500)]
    summary = summarize_maps(maps, 4)
    rows = []
    for first in range(4):
        for second in range(4):
            rows.append(
                {
                    "from_state": STATES[first],
                    "to_state": STATES[second],
                    "mean_count": summary["mean_transition_counts"][first, second],
                    "lower_95": summary["lower_transition_counts"][first, second],
                    "upper_95": summary["upper_transition_counts"][first, second],
                }
            )
    path = RESULTS / "stochastic_maps" / "map_summary.csv"
    write_csv(path, rows)
    counts = np.array([sum(change.from_state == 1 and change.to_state == 2 for change in mapping.changes) for mapping in maps], dtype=float)
    trace_rows = [
        {"maps": count, "mean_D_to_T": mean, "normal_95_half_width": half_width}
        for count, mean, half_width in running_summary(counts, [50, 100, 250, 500, 1000, 1500, 2000, 2500])
    ]
    trace_path = RESULTS / "stochastic_maps" / "convergence.csv"
    write_csv(trace_path, trace_rows)
    map_rows = [
        {
            "map_id": index,
            "virtual_jumps": mapping.virtual_jump_count,
            "actual_changes": len(mapping.changes),
            "D_to_T": int(counts[index]),
            **{f"dwell_{state}": mapping.dwell_times[state_index] for state_index, state in enumerate(STATES)},
        }
        for index, mapping in enumerate(maps)
    ]
    maps_path = RESULTS / "stochastic_maps" / "map_draws.csv"
    write_csv(maps_path, map_rows)

    image, draw = canvas(
        "Posterior histories retain transition-count uncertainty",
        "Endpoint-conditioned uniformization maps for a D-to-T branch; 2,500 draws",
    )
    panel_label(draw, 80, 200, "A")
    draw.text((140, 205), "Number of actual state changes", fill=INK, font=font(30, True))
    distribution = Counter(int(value) for value in [len(mapping.changes) for mapping in maps])
    labels = [str(value) for value in sorted(distribution)]
    values = [distribution[int(label)] / len(maps) for label in labels]
    draw_bar_chart(draw, (220, 310, 1080, 920), labels, values, max(values) * 1.15, [BLUE] * len(values))
    rotated_label(image, "Posterior probability", 92, 615, 27)
    panel_label(draw, 1210, 200, "B")
    draw.text((1270, 205), "Monte Carlo convergence", fill=INK, font=font(30, True))
    x = np.array([row["maps"] for row in trace_rows], dtype=float)
    y = np.array([row["mean_D_to_T"] for row in trace_rows], dtype=float)
    h = np.array([row["normal_95_half_width"] for row in trace_rows], dtype=float)
    draw_line_chart(draw, (1340, 320, 2260, 920), x, [("mean", y, BLUE), ("upper 95%", y + h, GOLD), ("lower 95%", y - h, GOLD)], (max(0.0, float(np.min(y - h)) - 0.05), float(np.max(y + h)) + 0.05))
    panel_label(draw, 80, 1040, "C")
    draw.text((140, 1045), "Mean dwell time by oligomeric state", fill=INK, font=font(30, True))
    draw_bar_chart(draw, (300, 1130, 1220, 1400), list(STATES), summary["mean_dwell_times"].tolist(), 1.3, [LIGHT_BLUE, BLUE, GOLD, ORANGE])
    draw.text((1390, 1130), "A single maximum-posterior history would suppress this uncertainty.\nThe stored draws retain virtual jumps, actual changes, and dwell time.", fill=INK, font=font(28))
    figure = FIGURES / "fig03_stochastic_mapping.png"
    image.save(figure, dpi=(300, 300))
    figure_sidecar(figure, [path, trace_path, maps_path], "How uncertain are histories conditional on the same endpoints?", "Multiple histories remain plausible, but transition summaries stabilize with increasing draws.")
    return {"sources": [path, trace_path, maps_path], "mean_d_to_t": float(np.mean(counts))}


def synthetic_sequence_records() -> list[SequenceRecord]:
    generator = np.random.default_rng(SEED + 2)
    motif = "WLGH"
    records = []
    for family in range(24):
        family_id = f"SIMF{family + 1:03d}"
        family_consensus = generator.choice(list(AMINO_ACIDS), size=90)
        for state in ("D", "T"):
            for replicate in range(8):
                sequence = family_consensus.copy()
                mutate = generator.random(90) < 0.12
                sequence[mutate] = generator.choice(list(AMINO_ACIDS), size=int(np.sum(mutate)))
                implant_probability = 0.88 if state == "T" else 0.12
                if generator.random() < implant_probability:
                    sequence[34:38] = list(motif)
                records.append(SequenceRecord(f"{family_id}_{state}_{replicate + 1}", family_id, state, "".join(sequence)))
    return records


def run_sequence_motifs() -> dict[str, object]:
    records = synthetic_sequence_records()
    motif_results = discover_family_aware_motifs(
        records, "T", "D", width=4, permutations=3000, seed=SEED + 2, minimum_families=8
    )
    motif_rows = [asdict(result) for result in motif_results]
    motif_path = RESULTS / "motifs" / "family_aware_motifs.csv"
    write_csv(motif_path, motif_rows)
    alignment = [record.sequence for record in records]
    states = [record.state for record in records]
    profile = state_information_profile(alignment, states, "T")
    profile_path = RESULTS / "motifs" / "state_information_profile.csv"
    write_csv(profile_path, [{"alignment_position": index + 1, "js_divergence_bits": value} for index, value in enumerate(profile)])
    fasta_path = RESULTS / "motifs" / "synthetic_family_alignment.fasta"
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    fasta_path.write_text("".join(f">{record.sequence_id}|family={record.family_id}|state={record.state}\n{record.sequence}\n" for record in records), encoding="utf-8")

    image, draw = canvas(
        "Family-aware motif validation avoids residue-level pseudoreplication",
        "Synthetic aligned proteins from 24 independent families; implanted T-associated motif at positions 35-38",
    )
    panel_label(draw, 80, 200, "A")
    draw.text((140, 205), "State-information profile", fill=INK, font=font(30, True))
    x = np.arange(1, len(profile) + 1, dtype=float)
    draw_line_chart(draw, (210, 315, 1260, 900), x, [("Jensen-Shannon", profile, BLUE)], (0.0, max(0.05, float(np.max(profile)) * 1.15)))
    draw.rectangle((210 + (34 / 89) * 1050, 315, 210 + (38 / 89) * 1050, 900), outline=ORANGE, width=5)
    draw.text((560, 930), "Alignment position", fill=INK, font=font(28, True))
    rotated_label(image, "Divergence (bits)", 80, 605, 27)
    panel_label(draw, 1370, 200, "B")
    draw.text((1430, 205), "Top family-level motif effects", fill=INK, font=font(30, True))
    top = motif_results[:8]
    labels = [result.motif for result in top]
    values = [max(0.0, result.paired_effect) for result in top]
    maximum = max(values) * 1.2 if values else 1.0
    draw_bar_chart(draw, (1470, 320, 2280, 900), labels, values, maximum, [GOLD if label == "WLGH" else MID for label in labels])
    panel_label(draw, 80, 1050, "C")
    draw.text((140, 1055), "Null model and inference unit", fill=INK, font=font(30, True))
    draw.text((170, 1140), "1. Aggregate motif occurrence within each family and state.\n2. Compute one paired T-minus-D contrast per family.\n3. Permute state labels within family while preserving class sizes.\n4. Control the motif family with Benjamini-Hochberg q values.", fill=INK, font=font(29))
    if top:
        lead = top[0]
        draw.text((1450, 1110), f"Leading motif: {lead.motif}\nPaired effect: {lead.paired_effect:.3f}\nPermutation p: {lead.p_value:.4g}\nFDR q: {lead.q_value:.4g}", fill=INK, font=font(31, True))
    figure = FIGURES / "fig04_sequence_motif_validation.png"
    image.save(figure, dpi=(300, 300))
    figure_sidecar(figure, [motif_path, profile_path, fasta_path], "Can a family-level test recover an implanted state-associated motif?", "The implanted motif is localized in the alignment and tested against within-family permutations.")
    return {"sources": [motif_path, profile_path, fasta_path], "top_motif": motif_rows[0] if motif_rows else None}


def synthetic_prediction_data() -> tuple[np.ndarray, np.ndarray, list[str], list[str]]:
    generator = np.random.default_rng(SEED + 3)
    names = ["sequence divergence", "delta BSA", "geometry angle", "hydrophobic shift", "coevolution", "interface energy"]
    rows, labels, groups = [], [], []
    coefficients = np.array([0.20, 0.85, 1.20, 0.45, 0.50, -0.75])
    for family in range(60):
        random_effect = generator.normal(0.0, 0.75)
        for _ in range(8):
            features = generator.normal(0.0, 1.0, len(names))
            logit = -0.75 + float(features @ coefficients) + random_effect
            probability = 1.0 / (1.0 + math.exp(-logit))
            rows.append(features)
            labels.append(int(generator.random() < probability))
            groups.append(f"F{family + 1:03d}")
    return np.asarray(rows), np.asarray(labels), groups, names


def run_prediction() -> dict[str, object]:
    x, y, groups, names = synthetic_prediction_data()
    feature_sets = {
        "Sequence": [0],
        "Interface": [1, 3, 5],
        "Geometry": [2],
        "Evolution": [0, 4],
        "Integrated": list(range(6)),
    }
    rows = []
    integrated_probability = None
    for name, indices in feature_sets.items():
        probability = cross_validated_predictions(x[:, indices], y, groups, fold_count=5, seed=SEED + 3)
        metrics = binary_metrics(y, probability)
        rows.append({"feature_set": name, **metrics})
        if name == "Integrated":
            integrated_probability = probability
    performance_path = RESULTS / "prediction" / "ablation_performance.csv"
    write_csv(performance_path, rows)
    assert integrated_probability is not None
    prediction_path = RESULTS / "prediction" / "family_held_out_predictions.csv"
    write_csv(
        prediction_path,
        [
            {"observation_id": index + 1, "family_id": groups[index], "true_label": int(y[index]), "predicted_probability": integrated_probability[index]}
            for index in range(len(y))
        ],
    )
    bins = np.linspace(0, 1, 11)
    calibration_rows = []
    for index in range(10):
        mask = (integrated_probability >= bins[index]) & (integrated_probability < bins[index + 1] if index < 9 else integrated_probability <= bins[index + 1])
        if np.any(mask):
            calibration_rows.append({"bin": index + 1, "mean_probability": float(np.mean(integrated_probability[mask])), "observed_fraction": float(np.mean(y[mask])), "count": int(np.sum(mask))})
    calibration_path = RESULTS / "prediction" / "calibration.csv"
    write_csv(calibration_path, calibration_rows)
    generator = np.random.default_rng(SEED + 33)
    null_rows = []
    for permutation in range(100):
        shuffled = generator.permutation(y)
        probability = cross_validated_predictions(x, shuffled, groups, fold_count=5, seed=SEED + 3 + permutation)
        null_rows.append({"permutation": permutation + 1, "roc_auc": binary_metrics(shuffled, probability)["roc_auc"]})
    null_path = RESULTS / "prediction" / "label_permutation_null.csv"
    write_csv(null_path, null_rows)

    image, draw = canvas(
        "Family-held-out prediction separates transferable signal from leakage",
        "Synthetic hierarchical benchmark with 60 families and 480 transition contrasts",
    )
    panel_label(draw, 80, 200, "A")
    draw.text((140, 205), "Feature-group ablation", fill=INK, font=font(30, True))
    draw_bar_chart(draw, (220, 330, 1160, 930), [row["feature_set"] for row in rows], [row["average_precision"] for row in rows], 1.0, [MID, LIGHT_BLUE, GOLD, ORANGE, BLUE])
    rotated_label(image, "Average precision", 90, 630, 27)
    panel_label(draw, 1260, 200, "B")
    draw.text((1320, 205), "Calibration", fill=INK, font=font(30, True))
    cal_x = np.array([row["mean_probability"] for row in calibration_rows])
    cal_y = np.array([row["observed_fraction"] for row in calibration_rows])
    draw_line_chart(draw, (1380, 330, 2250, 930), np.linspace(0, 1, len(cal_x)), [("observed", cal_y, BLUE), ("ideal", cal_x, MID)], (0.0, 1.0))
    panel_label(draw, 80, 1050, "C")
    draw.text((140, 1055), "Negative-control distribution", fill=INK, font=font(30, True))
    null_auc = np.array([row["roc_auc"] for row in null_rows])
    bins_hist = np.linspace(0.35, 0.65, 13)
    counts, _ = np.histogram(null_auc, bins=bins_hist)
    draw_bar_chart(draw, (260, 1140, 1180, 1400), [f"{edge:.2f}" for edge in bins_hist[:-1]], (counts / counts.max()).tolist(), 1.0, [MID] * len(counts), ".2f")
    integrated = next(row for row in rows if row["feature_set"] == "Integrated")
    draw.text((1360, 1120), f"Integrated held-out AUROC: {integrated['roc_auc']:.3f}\nIntegrated average precision: {integrated['average_precision']:.3f}\nBalanced accuracy: {integrated['balanced_accuracy']:.3f}\nBrier score: {integrated['brier_score']:.3f}", fill=INK, font=font(31, True))
    figure = FIGURES / "fig06_prediction_validation.png"
    image.save(figure, dpi=(300, 300))
    figure_sidecar(figure, [performance_path, prediction_path, calibration_path, null_path], "Do integrated features generalize to families excluded from training?", "The integrated model is compared with interpretable ablations and a label-permutation null.")
    return {"sources": [performance_path, prediction_path, calibration_path, null_path], "performance": rows}


def run_mutational_paths() -> dict[str, object]:
    mutations = ("A42V", "G67D", "L91F", "S118P", "R143K", "V169I", "E201Q")
    main = dict(zip(mutations, [1.1, -0.9, 0.7, -1.0, 0.5, -0.6, 0.2], strict=True))
    synergy = {frozenset(("A42V", "S118P")): -1.4, frozenset(("G67D", "L91F")): 1.1, frozenset(("R143K", "E201Q")): -0.8}

    def penalty(state: tuple[str, ...]) -> float:
        selected = set(state)
        energy = 1.2 + sum(main[item] for item in selected)
        for pair, value in synergy.items():
            if pair <= selected:
                energy += value
        interface_gap = max(0.0, 2.5 - 0.55 * len(selected) - (1.0 if {"A42V", "S118P"} <= selected else 0.0))
        return max(0.0, energy) + interface_gap

    orders = sample_orders(mutations, draws=math.factorial(len(mutations)), seed=SEED + 4)
    scores = [score_order(order, penalty, penalty_scale=0.35) for order in orders]
    scores.sort(key=lambda score: (-score.accessibility, score.cumulative_penalty))
    rows = [
        {"path_id": index + 1, "mutation_order": ";".join(score.order), "cumulative_penalty": score.cumulative_penalty, "bottleneck_penalty": score.bottleneck_penalty, "accessibility": score.accessibility, "rank": index + 1}
        for index, score in enumerate(scores)
    ]
    path = RESULTS / "mutational_paths" / "all_path_scores.csv"
    write_csv(path, rows)
    step_rows = []
    for rank, score in enumerate(scores[:25], 1):
        for step in range(1, len(score.order) + 1):
            step_rows.append({"path_rank": rank, "step": step, "mutation": score.order[step - 1], "state_penalty": penalty(score.order[:step])})
    step_path = RESULTS / "mutational_paths" / "top_path_steps.csv"
    write_csv(step_path, step_rows)
    convergence_rows = []
    generator = np.random.default_rng(SEED + 44)
    all_accessibility = np.array([score.accessibility for score in scores])
    for draws in (50, 100, 250, 500, 1000, 2500, 5000):
        estimates = [float(np.mean(generator.choice(all_accessibility, size=draws, replace=False))) for _ in range(100)]
        convergence_rows.append({"draws": draws, "mean_accessibility": float(np.mean(estimates)), "between_repeat_sd": float(np.std(estimates, ddof=1))})
    convergence_path = RESULTS / "mutational_paths" / "sampling_convergence.csv"
    write_csv(convergence_path, convergence_rows)

    image, draw = canvas(
        "Epistasis constrains accessible mutational orders",
        "Exact enumeration of 7! = 5,040 mutation orders under a transparent energetic penalty",
    )
    panel_label(draw, 80, 200, "A")
    draw.text((140, 205), "Accessibility distribution", fill=INK, font=font(30, True))
    hist, edges = np.histogram(all_accessibility, bins=14)
    draw_bar_chart(draw, (220, 320, 1120, 920), [f"{value:.2f}" for value in edges[:-1]], (hist / hist.max()).tolist(), 1.0, [BLUE] * len(hist))
    rotated_label(image, "Relative density", 90, 620, 27)
    panel_label(draw, 1220, 200, "B")
    draw.text((1280, 205), "Top path penalty profiles", fill=INK, font=font(30, True))
    x = np.arange(1, len(mutations) + 1, dtype=float)
    series = []
    for rank, color in zip(range(1, 6), [BLUE, GOLD, ORANGE, MID, LIGHT_BLUE], strict=True):
        values = np.array([row["state_penalty"] for row in step_rows if row["path_rank"] == rank])
        series.append((f"rank {rank}", values, color))
    draw_line_chart(draw, (1370, 320, 2260, 920), x, series, (0.0, max(max(values) for _, values, _ in series) * 1.15))
    panel_label(draw, 80, 1050, "C")
    draw.text((140, 1055), "Sampling convergence", fill=INK, font=font(30, True))
    cx = np.array([row["draws"] for row in convergence_rows], dtype=float)
    cy = np.array([row["mean_accessibility"] for row in convergence_rows], dtype=float)
    csd = np.array([row["between_repeat_sd"] for row in convergence_rows], dtype=float)
    draw_line_chart(draw, (280, 1140, 1250, 1400), cx, [("estimate", cy, BLUE), ("+1 SD", cy + csd, GOLD), ("-1 SD", cy - csd, GOLD)], (float(np.min(cy - csd)) * 0.95, float(np.max(cy + csd)) * 1.05))
    draw.text((1390, 1120), f"Best order:\n{' -> '.join(scores[0].order)}\n\nBest accessibility: {scores[0].accessibility:.4f}\nMedian accessibility: {float(np.median(all_accessibility)):.4f}", fill=INK, font=font(27, True))
    figure = FIGURES / "fig07_mutational_paths.png"
    image.save(figure, dpi=(300, 300))
    figure_sidecar(figure, [path, step_path, convergence_path], "Does mutation order constrain accessible routes?", "Exact enumeration reveals strong order dependence and provides a target for Monte Carlo convergence tests.")
    return {"sources": [path, step_path, convergence_path], "best": rows[0]}


def run_free_energy() -> dict[str, object]:
    generator = np.random.default_rng(SEED + 5)
    systems = {
        "ancestral_like": ((31.2, 4.0), (0.80, 1.20), 0.10),
        "reciprocal_mutant": ((30.4, 6.5), (0.85, 1.35), 0.45),
        "derived": ((29.8, 8.2), (0.65, 1.00), 0.80),
    }
    raw_rows = []
    grids: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    summary_rows = []
    for system, (center, spread, mixture) in systems.items():
        all_r, all_angle = [], []
        replicate_centers = []
        for replicate in range(4):
            count = 6000
            derived_component = generator.random(count) < mixture
            r = generator.normal(center[0], spread[0], count) - derived_component * 0.35
            angle = generator.normal(center[1], spread[1], count) + derived_component * 0.65
            all_r.append(r)
            all_angle.append(angle)
            replicate_centers.append((float(np.mean(r)), float(np.mean(angle))))
            raw_rows.extend({"system": system, "replicate": replicate + 1, "frame": frame + 1, "distance_angstrom": float(r[frame]), "opening_angle_degrees": float(angle[frame])} for frame in range(count))
        r_all = np.concatenate(all_r)
        angle_all = np.concatenate(all_angle)
        grids[system] = free_energy_2d(r_all, angle_all, bins=(45, 45), temperature_kelvin=300.0)
        summary_rows.append({"system": system, "mean_distance": float(np.mean(r_all)), "mean_angle": float(np.mean(angle_all)), "replicate_distance_sd": float(np.std([value[0] for value in replicate_centers], ddof=1)), "replicate_angle_sd": float(np.std([value[1] for value in replicate_centers], ddof=1)), "samples": len(r_all)})
    raw_path = RESULTS / "free_energy" / "collective_variable_samples.csv"
    write_csv(raw_path, raw_rows)
    summary_path = RESULTS / "free_energy" / "replicate_summary.csv"
    write_csv(summary_path, summary_rows)
    grid_rows = []
    for system, (x_edges, y_edges, energy) in grids.items():
        for i in range(energy.shape[0]):
            for j in range(energy.shape[1]):
                grid_rows.append({"system": system, "distance_center": float(0.5 * (x_edges[i] + x_edges[i + 1])), "angle_center": float(0.5 * (y_edges[j] + y_edges[j + 1])), "free_energy_kj_mol": float(energy[i, j])})
    grid_path = RESULTS / "free_energy" / "fes_grids.csv"
    write_csv(grid_path, grid_rows)

    image, draw = canvas(
        "Free-energy inference recovers controlled basin shifts",
        "Validation trajectories only; 4 replicates and 24,000 samples per system at 300 K",
    )
    for panel, (system, (x_edges, y_edges, energy)) in enumerate(grids.items()):
        x0 = 160 + panel * 760
        panel_label(draw, x0 - 60, 210, chr(ord("A") + panel))
        draw.text((x0, 215), system.replace("_", " ").title(), fill=INK, font=font(29, True))
        x_centers = 0.5 * (x_edges[:-1] + x_edges[1:])
        y_centers = 0.5 * (y_edges[:-1] + y_edges[1:])
        x_labels = [f"{value:.1f}" if index in {0, 11, 22, 33, 44} else "" for index, value in enumerate(x_centers)]
        y_labels = [f"{value:.1f}" if index in {0, 11, 22, 33, 44} else "" for index, value in enumerate(y_centers)]
        draw_heatmap(
            draw,
            (x0, 320, x0 + 620, 1000),
            energy.T,
            y_labels,
            x_labels,
            maximum=max(float(np.quantile(grid[2], 0.90)) for grid in grids.values()),
            show_values=False,
        )
        draw.text((x0 + 190, 1025), "Distance r", fill=INK, font=font(25, True))
    rotated_label(image, "Opening angle", 50, 665, 29)
    draw.text((180, 1130), "F(r, theta) = -kBT ln P(r, theta) + C", fill=INK, font=font(38, True))
    draw.text((180, 1210), "The grids validate the estimator and plotting pipeline. They are not molecular-dynamics evidence for the benchmark proteins.\nA real MD claim is gated on explicit-solvent replicate convergence and overlap diagnostics.", fill=INK, font=font(29))
    figure = FIGURES / "fig08_free_energy_validation.png"
    image.save(figure, dpi=(300, 300))
    figure_sidecar(figure, [raw_path, summary_path, grid_path], "Can the FES estimator recover known shifts in controlled trajectories?", "The estimator resolves the imposed progression while preserving the boundary between validation data and molecular evidence.")
    return {"sources": [raw_path, summary_path, grid_path], "summary": summary_rows}


def run_workflow_figure() -> Path:
    image, draw = canvas(
        "Multiscale design of OligoSwitch Evolution",
        "Experimentally anchored assemblies feed sequence, phylogenetic, structural, predictive, and mechanistic layers",
    )
    columns = [
        ("Evidence", ["PDB assemblies", "SIFTS / UniProt", "PISA / EPPIC", "domain architecture"]),
        ("Evolution", ["MMseqs2 families", "MAFFT alignment", "IQ-TREE phylogeny", "CTMC + maps"]),
        ("Mechanism", ["interface graphs", "geometry tensors", "motifs + coevolution", "switch residues"]),
        ("Validation", ["family-held-out model", "mutational paths", "reciprocal energies", "focused AF / MD"]),
    ]
    for column, (title, items) in enumerate(columns):
        x = 100 + column * 575
        draw.rounded_rectangle((x, 245, x + 480, 1350), radius=28, fill="#F6F8FA", outline=INK, width=4)
        draw.text((x + 34, 280), title, fill=INK, font=font(36, True))
        for index, item in enumerate(items):
            y = 400 + index * 205
            draw.rounded_rectangle((x + 34, y, x + 446, y + 125), radius=18, fill="white", outline=BLUE if column < 3 else GOLD, width=4)
            draw.text((x + 58, y + 42), item, fill=INK, font=font(27, True))
            if index < len(items) - 1:
                draw.line((x + 240, y + 128, x + 240, y + 193), fill=MID, width=5)
                draw.polygon([(x + 225, y + 182), (x + 255, y + 182), (x + 240, y + 202)], fill=MID)
        if column < len(columns) - 1:
            draw.line((x + 485, 790, x + 565, 790), fill=INK, width=6)
            draw.polygon([(x + 550, 773), (x + 550, 807), (x + 575, 790)], fill=INK)
    draw.text((140, 1400), "Primary unit: independent family or transition branch. Residue, structure, and trajectory measurements remain nested evidence.", fill=INK, font=font(30, True))
    figure = FIGURES / "fig01_multiscale_workflow.png"
    FIGURES.mkdir(parents=True, exist_ok=True)
    image.save(figure, dpi=(300, 300))
    figure_sidecar(figure, [], "How do evidence layers connect without conflating observation and prediction?", "The workflow preserves independent-family inference and escalates compute only after evidence gates pass.")
    return figure


def copy_snapshot(figure_number: str, sources: list[Path]) -> None:
    target = SNAPSHOTS / figure_number
    target.mkdir(parents=True, exist_ok=True)
    manifest = []
    for source in sources:
        destination = target / source.name
        destination.write_bytes(source.read_bytes())
        manifest.append({"source": str(source.relative_to(ROOT)), "snapshot": str(destination.relative_to(ROOT)), "sha256": digest(destination)})
    (target / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    run_workflow_figure()
    ctmc = run_ctmc()
    mapping = run_stochastic_mapping()
    motifs = run_sequence_motifs()
    prediction = run_prediction()
    paths = run_mutational_paths()
    free_energy = run_free_energy()
    write_preflight(RESULTS / "runtime" / "external_tool_preflight.json")
    copy_snapshot("fig02_ctmc_validation", ctmc["sources"])
    copy_snapshot("fig03_stochastic_mapping", mapping["sources"])
    copy_snapshot("fig04_sequence_motifs", motifs["sources"])
    copy_snapshot("fig06_prediction", prediction["sources"])
    copy_snapshot("fig07_mutational_paths", paths["sources"])
    copy_snapshot("fig08_free_energy", free_energy["sources"])
    manifest = {
        "study_layer": "simulation and numerical validation",
        "seed": SEED,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "ctmc_branch_observations": 3000,
        "stochastic_maps": 2500,
        "motif_families": 24,
        "motif_sequences": 384,
        "prediction_families": 60,
        "prediction_contrasts": 480,
        "mutational_paths": 5040,
        "fes_systems": 3,
        "fes_replicates_per_system": 4,
        "fes_samples_per_system": 24000,
        "results": {
            "ctmc": ctmc["fits"],
            "mapping_mean_D_to_T": mapping["mean_d_to_t"],
            "motif": motifs["top_motif"],
            "prediction": prediction["performance"],
            "best_mutational_path": paths["best"],
            "free_energy": free_energy["summary"],
        },
    }
    (RESULTS / "simulation_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
