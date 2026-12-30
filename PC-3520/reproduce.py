"""Replay the finite arithmetic in results.md from the pinned scripts."""
from pathlib import Path
from hashlib import sha256
import json,subprocess,sys

root=Path(__file__).resolve().parent
manifest=json.loads((root/'review/hashes.json').read_text())
if set(manifest)!={'run_proof.py','proof.py','audit.py','proof.txt','audit.txt'}:
    raise RuntimeError('Unexpected set of files in manifest')
for name,digest in manifest.items():
    path=root/('source' if name.endswith('.py') else 'review')/name
    if sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError(f'Changed file {path}')
for name in ['proof','audit']:
    output=subprocess.check_output([sys.executable,'-I','-B',str(root/'source'/(name+'.py'))])
    if output!=(root/'review'/(name+'.txt')).read_bytes():
        raise ValueError(f'Output changed for {name}')
    print(name,'verified',output.decode().strip().splitlines()[-1])
