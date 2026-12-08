"""Exclusive atomic publication; incomplete temporary files stay visible."""
import hashlib
import json
import os
import uuid
from pathlib import Path


def read(path):return json.loads(Path(path).read_text())


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path,value):
    path=Path(path);temporary=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    with temporary.open('x') as stream:
        json.dump(value,stream,sort_keys=True,separators=(',',':'));stream.write('\n')
        stream.flush();os.fsync(stream.fileno())
    os.link(temporary,path);temporary.unlink()


def manifests(directory):
    frozen=read(directory/'freeze.json')
    for name,digest in frozen['hashes'].items():assert sha(directory/name)==digest,name
    return frozen
