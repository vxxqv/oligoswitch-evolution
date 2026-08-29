#!/usr/bin/env python3
"""Record availability and versions of external full-scale tools."""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dataclasses import asdict

from oligoswitch.external_tools import TOOL_REGISTRY, preflight


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "tools": [asdict(status) for status in preflight(TOOL_REGISTRY)],
        "interpretation": "Availability only. A detected executable is not evidence that a full-scale analysis was run.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
