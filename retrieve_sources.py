from pathlib import Path
import hashlib
import json
import urllib.request

ROOT = Path(__file__).resolve().parent


def main():
    manifest = ROOT / 'solution_case/edmond/all_download_manifest.json'
    if not manifest.exists():
        raise FileNotFoundError('Run python reproduce.py unpack first.')
    folder = ROOT / 'solution_case/edmond/raw'
    folder.mkdir(parents=True, exist_ok=True)
    for record in json.loads(manifest.read_text()):
        name = record['source_filename']
        if Path(name).name != name or '\\' in name or ':' in name:
            raise ValueError('Unsafe source filename')
        url = record['source_url']
        if not url.startswith('https://edmond.mpg.de/api/access/datafile/'):
            raise ValueError('Unexpected source host')
        target = folder / name
        if target.exists():
            if hashlib.sha256(target.read_bytes()).hexdigest() == record['sha256']:
                continue
            raise ValueError('Existing source differs from the frozen checksum: ' + name)
        temporary = target.with_suffix(target.suffix + '.part')
        digest, count = hashlib.sha256(), 0
        with urllib.request.urlopen(url, timeout=90) as response, temporary.open('wb') as stream:
            while chunk := response.read(1024 * 1024):
                count += len(chunk)
                if count > record['bytes']:
                    raise ValueError('Download exceeds the recorded size')
                digest.update(chunk)
                stream.write(chunk)
        if count != record['bytes'] or digest.hexdigest() != record['sha256']:
            raise ValueError('Downloaded source does not match the frozen record: ' + name)
        temporary.replace(target)
        print(json.dumps({'retrieved': name, 'sha256': record['sha256']}), flush=True)


if __name__ == '__main__':
    main()
