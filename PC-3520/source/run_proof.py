import hashlib,json,subprocess,sys
from pathlib import Path
from mrun.outbox import Outbox

def sha(name):return hashlib.sha256(Path(name).read_bytes()).hexdigest()
box=Outbox()
hashes={p:sha(p) for p in ['run_proof.py','proof.py','audit.py']}
for name in ['proof','audit']:
    result=subprocess.check_output([sys.executable,'-B',name+'.py'])
    print(result.decode(),flush=True)
    path=name+'.txt'
    Path(path).write_bytes(result)
    hashes[path]=sha(path)
    box.put_file(path,name=path)
Path("hashes.json").write_text(json.dumps(hashes,indent=2))
box.put_file("hashes.json",name="hashes.json")
box.close()
