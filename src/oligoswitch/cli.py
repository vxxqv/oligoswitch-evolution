"""Command-line entry point."""

from __future__ import annotations

import argparse
import json

from .interfaces import all_interfaces
from .pdbio import chain_ids, parse_pdb
from .qc import score_assembly


def main() -> None:
    parser = argparse.ArgumentParser(prog="oligoswitch")
    subparsers = parser.add_subparsers(dest="command", required=True)
    inspect_parser = subparsers.add_parser("inspect-assembly")
    inspect_parser.add_argument("pdb_file")
    inspect_parser.add_argument("--expected-chains", type=int, required=True)
    inspect_parser.add_argument("--cutoff", type=float, default=5.0)
    args = parser.parse_args()
    if args.command == "inspect-assembly":
        atoms = parse_pdb(args.pdb_file)
        interfaces = all_interfaces(atoms, cutoff=args.cutoff)
        qc = score_assembly(atoms, interfaces, expected_chain_count=args.expected_chains)
        payload = {
            "chains": chain_ids(atoms),
            "qc": qc.as_dict(),
            "interfaces": [feature.__dict__ for feature in interfaces],
        }
        print(json.dumps(payload, indent=2, sort_keys=True))
