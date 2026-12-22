"""Run from supplement/evidence after extracting the eleven data archives."""
from pathlib import Path
import csv, hashlib

seen = set()
with Path('../inventory.tsv').open(encoding='utf-8') as stream:
    for row in csv.DictReader(stream, delimiter='\t'):
        p = Path(row['file']).relative_to('evidence')
        if '..' in p.parts or p in seen:
            raise ValueError(p)
        seen.add(p)
        if p.stat().st_size != int(row['bytes']):
            raise ValueError(f'Incorrect size for {p}')
        with p.open('rb') as f:
            if hashlib.file_digest(f, 'sha256').hexdigest() != row['sha256']:
                raise ValueError(f'Incorrect digest for {p}')
print(f'{len(seen)} files verified')
