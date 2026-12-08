"""Exclusive atomic publication; same reviewed pattern, no historical imports."""
import hashlib,json,os,sys,tempfile
from pathlib import Path
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
def digest_file(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,value):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
    with os.fdopen(fd,'w') as f:
        json.dump(value,f,sort_keys=True,indent=2); f.write('\n'); f.flush(); os.fsync(f.fileno())
    os.link(tmp,path); os.unlink(tmp)
def inventory(directory,exclude=()):
    directory=Path(directory); out={}
    for p in sorted(directory.iterdir()):
        if p.is_file() and p.name not in exclude: out[p.name]={'bytes':p.stat().st_size,'sha256':digest_file(p)}
    return out
