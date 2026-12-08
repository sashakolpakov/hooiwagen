"""Type-only retry of the frozen source, preserving both initial zero-node failures."""
import hashlib
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
digest=lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
files=json.loads((HERE/'manifest.json').read_text())['source_sha256']
for name,expected in files.items():
    src=HERE/name
    if not src.exists():src=HERE.parents[1]/'experiments'/name
    assert digest(src)==expected
original=(HERE/'hecke_replay.py').read_text()
changes=[
    ('abs(phys.det())==Fraction(1,4)','4*abs(phys.det())==1'),
    ('g,div=(pure.transpose()*pure).numer_denom()','g,div=(pure.transpose()*pure).numer_denom();div=int(div)'),
    ('signal.alarm(60)','signal.alarm(59)'),
]
for old,new in changes:
    assert original.count(old)==1
    original=original.replace(old,new)
initial=json.loads((HERE/'results.json').read_text())
assert all(c['status']=='error' and c['stage']=='setup' and c['nodes']==0 and c['seconds']<1 for c in initial)
manifest={'original_manifest_sha256':digest(HERE/'manifest.json'),'original_results_sha256':digest(HERE/'results.json'),
          'retry_sha256':digest(Path(__file__).resolve()),'exact_replacements':changes,'remaining_seconds_per_case':59}
path=HERE/'retry-manifest.json'
if sys.argv[1:]==['--freeze']:
    with path.open('x') as out:json.dump(manifest,out,indent=2);out.write('\n')
    print(digest(path))
elif sys.argv[1:]==['--run']:
    assert json.loads(path.read_text())==json.loads(json.dumps(manifest))
    mod={'__name__':'hecke_replay_typefixed','__file__':str(HERE/'hecke_replay.py')}
    exec(compile(original,str(HERE/'hecke_replay.py'),'exec'),mod)
    dest=HERE/'verified.json';assert not dest.exists();data=[]
    for p in [3,11]:
        r=mod['case'](p);data.append(r);dest.write_text(json.dumps(data,indent=2)+'\n')
        print(p,r['status'],r['stage'],len(r['neighbors']),r['nodes'],r['seconds'],r.get('failure',''),flush=True)
else:raise ValueError('use --freeze or --run')
