"""Exclusive atomic publication; incomplete temporary files are retained."""
import hashlib,json,os,tempfile
from pathlib import Path
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,value):
    path=Path(path);fd,name=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
    with os.fdopen(fd,'w') as f:
        json.dump(value,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(name,path);os.unlink(name)
def replace(path,value):
    """Only mutable process metadata uses replacement, never certificates."""
    path=Path(path);fd,name=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
    with os.fdopen(fd,'w') as f:
        json.dump(value,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(name,path)
def inventory(root,exclude):
    root=Path(root)
    return dict(files=[dict(path=str(p.relative_to(root)),sha256=digest(p),bytes=p.stat().st_size)
                       for p in sorted(root.rglob('*')) if p.is_file() and str(p.relative_to(root)) not in exclude])
