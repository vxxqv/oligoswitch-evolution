"""Leakage-safe freezing and reveal audit for prospective family validation."""

from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path
from typing import Mapping


def canonical_hash(payload: object) -> str:
    return sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def freeze_prediction_bundle(
    path: str | Path,
    model_schema: Mapping[str, object],
    predictions: Mapping[str, object],
    software_hash: str,
) -> dict[str, object]:
    record = {
        "model_schema": dict(model_schema),
        "predictions": dict(predictions),
        "software_hash": software_hash,
    }
    record["bundle_hash"] = canonical_hash(record)
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(record, indent=2, sort_keys=True), encoding="utf-8")
    return record


def reveal_audit(bundle: Mapping[str, object], labels: Mapping[str, object]) -> dict[str, object]:
    predictions = bundle["predictions"]
    shared = sorted(set(predictions) & set(labels))
    return {
        "bundle_hash_verified": bundle.get("bundle_hash") == canonical_hash({k: v for k, v in bundle.items() if k != "bundle_hash"}),
        "shared_families": len(shared),
        "unrevealed_predictions": sorted(set(predictions) - set(labels)),
        "labels_without_predictions": sorted(set(labels) - set(predictions)),
        "comparisons": [{"family": name, "prediction": predictions[name], "label": labels[name]} for name in shared],
    }
