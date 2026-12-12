"""Publish complete JSON exclusively; interrupted temporary files are retained."""
import json
import os
from pathlib import Path
import tempfile


def write_json_exclusive(target,value):
    target=Path(target)
    with tempfile.NamedTemporaryFile(mode='w',encoding='utf-8',dir=target.parent,
                                     prefix=target.name+'.tmp-',delete=False) as stream:
        temporary=Path(stream.name)
        json.dump(value,stream,indent=2);stream.write('\n')
        stream.flush();os.fsync(stream.fileno())
    # Hard-link publication is atomic and fails rather than replacing a file.
    os.link(temporary,target)
    temporary.unlink()
