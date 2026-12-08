"""Atomic records with exclusive final publication."""
import hashlib,json,os,uuid
from pathlib import Path
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(path,data,exclusive=True):
    path=Path(path);temporary=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    with temporary.open('x') as stream:
        json.dump(data,stream,sort_keys=True,separators=(',',':'));stream.write('\n');stream.flush();os.fsync(stream.fileno())
    if exclusive:os.link(temporary,path);temporary.unlink()
    else:os.replace(temporary,path)
