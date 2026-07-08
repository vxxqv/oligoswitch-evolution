"""Create a clean, deterministic ZIP archive of the reproducibility repository."""

from __future__ import annotations

import argparse
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


EXCLUDED_DIRECTORIES = {".git", ".pytest_cache", ".snakemake", ".venv", "__pycache__", "logs", "work"}
EXCLUDED_SUFFIXES = {".pyc", ".pyo"}


def included_files(root: Path):
    for path in sorted(root.rglob("*"), key=lambda item: item.as_posix().lower()):
        relative = path.relative_to(root)
        if not path.is_file():
            continue
        if any(part in EXCLUDED_DIRECTORIES for part in relative.parts):
            continue
        if path.suffix.lower() in EXCLUDED_SUFFIXES:
            continue
        yield path, relative


def package(root: Path, destination: Path) -> int:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    count = 0
    with ZipFile(temporary, "w", ZIP_DEFLATED, compresslevel=9) as archive:
        for source, relative in included_files(root):
            info = ZipInfo((Path(root.name) / relative).as_posix(), date_time=(2026, 8, 28, 0, 0, 0))
            info.compress_type = ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            archive.writestr(info, source.read_bytes(), compress_type=ZIP_DEFLATED, compresslevel=9)
            count += 1
    temporary.replace(destination)
    return count


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    count = package(root, args.destination.resolve())
    print(f"Packaged {count} files into {args.destination.resolve()}")


if __name__ == "__main__":
    main()
