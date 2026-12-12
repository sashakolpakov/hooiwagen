"""Exclusive final records and durable atomic replacement checkpoints."""
import json,os,tempfile
from pathlib import Path

def write(path,value,replace=False):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fd,name=tempfile.mkstemp(prefix=path.name+'.pending.',dir=path.parent)
    with os.fdopen(fd,'w') as f:
        json.dump(value,f,sort_keys=True,separators=(',',':'));f.write('\n');f.flush();os.fsync(f.fileno())
    if replace:os.replace(name,path)
    else:os.link(name,path);os.unlink(name)

def read(path):
    try:return json.loads(Path(path).read_text())
    except (OSError,ValueError):return None
