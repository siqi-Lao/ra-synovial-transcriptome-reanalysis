from pathlib import Path
import hashlib,csv,sys,zipfile
R=Path(__file__).resolve().parent.parent; I=R/'inputs'
rows=list(csv.DictReader((I/'input_manifest.csv').open()))
if '--restore-from' in sys.argv:
    z=zipfile.ZipFile(sys.argv[sys.argv.index('--restore-from')+1]); names=set(z.namelist())
    for r in rows:
        n=r['filename']; matches=[p for p in names if p.endswith('/inputs/'+n)]
        if len(matches)!=1: raise RuntimeError(f'Expected one source member for {n}: {matches}')
        data=z.read(matches[0]);assert hashlib.sha256(data).hexdigest()==r['sha256'],n
        (I/n).write_bytes(data)
errors=[]
for r in rows:
    p=I/r['filename']
    if not p.exists():errors.append(f'MISSING {p.name}');continue
    if hashlib.sha256(p.read_bytes()).hexdigest()!=r['sha256']:errors.append(f'HASH MISMATCH {p.name}')
print('\n'.join(errors) if errors else 'PASS: all ten original input fingerprints match')
if errors:sys.exit(1)
