"""Exclusive atomic publication; a completed record is never replaced."""
import json,os,uuid
from pathlib import Path
def publish(path,value,replace=False):
    path=Path(path);temp=path.with_name(path.name+'.tmp-'+uuid.uuid4().hex)
    with temp.open('x') as stream:
        json.dump(value,stream,indent=2,sort_keys=True);stream.flush();os.fsync(stream.fileno())
    if replace:os.replace(temp,path)
    else:os.link(temp,path);temp.unlink()
