from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import stat
import subprocess
import sys
import time
import zipfile

ROOT = Path(__file__).resolve().parent


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def safe_target(root, name):
    relative = PurePosixPath(name)
    if relative.is_absolute() or '..' in relative.parts or '\\' in name or ':' in name:
        raise ValueError('Unsafe archive member')
    target = (root / Path(*relative.parts)).resolve()
    if not target.is_relative_to(root.resolve()):
        raise ValueError('Archive member escapes the destination')
    return target


def bundle_index():
    return json.loads((ROOT / 'bundle_index.json').read_text(encoding='utf-8'))


def verify_release_files():
    manifest = json.loads((ROOT / 'release_manifest.json').read_text(encoding='utf-8'))
    for row in manifest['files']:
        path = safe_target(ROOT, row['path'])
        if path.stat().st_size != row['bytes'] or sha256(path) != row['sha256']:
            raise ValueError('Release file integrity failure: ' + row['path'])
    print(json.dumps({'verified_release_files': len(manifest['files'])}), flush=True)


def verify_bundles():
    verify_release_files()
    checked = 0
    for bundle in bundle_index():
        path = ROOT / bundle['path']
        if path.stat().st_size != bundle['bytes'] or sha256(path) != bundle['sha256']:
            raise ValueError('Bundle integrity failure: ' + bundle['path'])
        with zipfile.ZipFile(path) as archive:
            expected = {row['path']: row for row in bundle['files']}
            if set(archive.namelist()) != set(expected):
                raise ValueError('Bundle membership differs from its manifest')
            for member in archive.infolist():
                safe_target(ROOT, member.filename)
                if stat.S_ISLNK(member.external_attr >> 16) or member.is_dir():
                    raise ValueError('Only regular files are permitted in bundles')
                row = expected[member.filename]
                if member.file_size != row['bytes']:
                    raise ValueError('Member size differs from its manifest')
                if hashlib.sha256(archive.read(member)).hexdigest() != row['sha256']:
                    raise ValueError('Member checksum failure: ' + member.filename)
                checked += 1
    print(json.dumps({'verified_bundles': len(bundle_index()), 'verified_members': checked}), flush=True)


def copy_code(destination):
    manifest = json.loads((ROOT / 'release_manifest.json').read_text())
    for row in manifest['files']:
        if row['path'].startswith('bundles/'):
            continue
        source = ROOT / row['path']
        if source.stat().st_size != row['bytes'] or sha256(source) != row['sha256']:
            raise ValueError('Release source was changed: ' + row['path'])
        target = safe_target(destination, row['path'])
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists() and sha256(target) != row['sha256']:
            raise ValueError('Refusing to replace changed file: ' + row['path'])
        if not target.exists():
            shutil.copy2(source, target)


def unpack(destination, overwrite=False):
    destination = destination.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    if destination != ROOT:
        copy_code(destination)
    count = 0
    for bundle in bundle_index():
        source = ROOT / bundle['path']
        if sha256(source) != bundle['sha256']:
            raise ValueError('Bundle checksum failure: ' + bundle['path'])
        expected = {row['path']: row for row in bundle['files']}
        with zipfile.ZipFile(source) as archive:
            if set(archive.namelist()) != set(expected):
                raise ValueError('Unexpected bundle membership')
            for member in archive.infolist():
                if stat.S_ISLNK(member.external_attr >> 16) or member.is_dir():
                    raise ValueError('Only regular files may be extracted')
                target = safe_target(destination, member.filename)
                record = expected[member.filename]
                if target.exists():
                    if sha256(target) == record['sha256']:
                        continue
                    if not overwrite:
                        raise ValueError('Existing file was changed; use a fresh destination: ' + member.filename)
                content = archive.read(member)
                if len(content) != record['bytes'] or hashlib.sha256(content).hexdigest() != record['sha256']:
                    raise ValueError('Member checksum failure: ' + member.filename)
                target.parent.mkdir(parents=True, exist_ok=True)
                temporary = target.with_name(target.name + '.part')
                temporary.write_bytes(content)
                temporary.replace(target)
                count += 1
        print(json.dumps({'extracted_bundle': bundle['path'], 'new_files': count}), flush=True)
    return count


def commands(workdir, deep):
    tests = ['cohort', 'cohort/sasa', 'cohort/conservation', 'checks']
    jobs = [[sys.executable, '-m', 'pytest', folder, '-q'] for folder in ['math', 'graph_analysis']]
    jobs += [[sys.executable, '-m', 'unittest', 'discover', '-s', folder, '-p', 'test*.py', '-v'] for folder in tests]
    jobs += [[sys.executable, script, *args] for script, args in [
        ('cohort/validate_outputs.py', []), ('cohort/validate_outputs.py', ['--stratum', 'alternate']),
        ('cohort/conservation/validate_conservation.py', []), ('solution_case/analyse_sequences.py', []),
        ('validation/root_math/input_checks.py', []), ('validation/root_math/independent_checks.py', []),
        ('validation/root_math/continuum_checks.py', []), ('checks/check_numeric_receipts.py', []),
        ('checks/check_atlas_smoke.py', [])]]
    if deep:
        jobs += [[sys.executable, script] for script in [
            'solution_case/source_identity.py', 'solution_case/analyse_particles.py',
            'solution_case/edmond/verify_events.py', 'solution_case/edmond/analyse_predictions.py',
            'solution_case/edmond/selected_events.py']]
    return jobs


def check(workdir, deep):
    unpack(workdir)
    validate(workdir, deep)


def validate(workdir, deep):
    receipts = []
    for command in commands(workdir, deep):
        started = time.perf_counter()
        result = subprocess.run(command, cwd=workdir, text=True, capture_output=True, encoding='utf-8', errors='replace')
        receipt = {'command': ['python', *command[1:]], 'returncode': result.returncode,
                   'seconds': time.perf_counter() - started}
        receipts.append(receipt)
        print(json.dumps(receipt), flush=True)
        if result.returncode:
            print(result.stdout[-6000:])
            print(result.stderr[-6000:])
            break
    report = {'deep': deep, 'passed': all(row['returncode'] == 0 for row in receipts), 'checks': receipts}
    output = workdir / 'checks/fresh_layout_receipt.json'
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(report, indent=2), encoding='utf-8')
    if not report['passed']:
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['verify', 'unpack', 'check', 'figures'])
    parser.add_argument('--workdir', type=Path, default=ROOT)
    parser.add_argument('--deep', action='store_true')
    args = parser.parse_args()
    if args.action == 'verify':
        verify_bundles()
    elif args.action == 'unpack':
        unpack(args.workdir)
    elif args.action == 'check':
        check(args.workdir.resolve(), args.deep)
    else:
        unpack(args.workdir)
        subprocess.run([sys.executable, 'make_figures.py'], cwd=args.workdir, check=True)
        subprocess.run([sys.executable, 'solution_case/edmond/make_supplement_figure.py'], cwd=args.workdir, check=True)
        subprocess.run([sys.executable, 'make_validation_figure.py'], cwd=args.workdir, check=True)


if __name__ == '__main__':
    main()
