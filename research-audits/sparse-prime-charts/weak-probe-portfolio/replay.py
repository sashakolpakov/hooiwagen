"""Frozen four-case weak probe. The selector subprocess receives only G and J."""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import re
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = [(64, [0, 0, 1]), (64, [1, 1, 0]), (128, [0, 0, 1]), (128, [0, 1, 1])]
TAG = 'golden-canonical-weak-probe-portfolio-2026-12-06-v1'
GEN_LIMIT, SELECT_LIMIT = 60, 60


def digest(b):
    return hashlib.sha256(b).hexdigest()


def write_json(name, data):
    (HERE / name).write_text(json.dumps(data, indent=2) + '\n')


def scramble(case, n):
    counter = 0
    def draw(m):
        nonlocal counter
        token = f'{TAG}/{case}/{counter}'
        counter += 1
        return int(digest(token.encode()), 16) % m
    perm = list(range(1, n + 1))
    for i in range(n - 1, 0, -1):
        j = draw(i + 1)
        perm[i], perm[j] = perm[j], perm[i]
    signs = [1 if draw(2) else -1 for _ in range(n)]
    steps = []
    for _ in range(3 * n):
        i, j = draw(n), draw(n - 1)
        steps.append([i + 1, j + 1 + (j >= i), 1 if draw(2) else -1])
    return [perm, signs, steps]


def gp(program, cwd, cap):
    start = time.monotonic()
    try:
        p = subprocess.run(['gp','-q','-f','-s','256000000'],input=program.encode(),
                           cwd=cwd,capture_output=True,timeout=cap)
        status = 'ok' if p.returncode == 0 else 'error'
        stdout, stderr = p.stdout, p.stderr
    except subprocess.TimeoutExpired as e:
        status, stdout, stderr = 'timeout', e.stdout or b'', e.stderr or b''
    return status, stdout.decode(), stderr.decode(), round(time.monotonic() - start, 4)


def generate(entry):
    label, n, b = entry['id'], entry['n'], entry['allocation']
    choices = scramble(label, n)
    assert digest(json.dumps(choices).encode()) == entry['scramble_sha256']
    with tempfile.TemporaryDirectory() as d:
        source = (HERE/'fixture.gp').read_text()
        args = ','.join(map(str,[n,b,*choices]))
        program = source + f'\niferr(makefixture({args},"public.gp"),e,print(e);quit(1));quit;\n'
        status, out, err, elapsed = gp(program,d,GEN_LIMIT)
        rec = dict(id=label,status=status,seconds=elapsed,stdout=out.strip(),stderr=err.strip())
        if status == 'ok' and re.fullmatch(r'STRICT \d+ \d+',out.strip()):
            public = (Path(d)/'public.gp').read_bytes()
            (HERE / (label+'.gp.gz')).write_bytes(gzip.compress(public,mtime=0))
            rec['public_sha256'] = digest(public)
            rec['public_bytes'] = len(public)
        else:
            rec['status'] = status if status != 'ok' else 'invalid-output'
        return rec


def select(entry, prepared):
    n, label = entry['n'], entry['id']
    rec = dict(id=label,n=n,requested_levels=n,goal_loose=(n.bit_length()-1)**2,
               goal_tight=n.bit_length()-1,started=[],reduced=[],levels=[])
    if prepared['status'] != 'ok':
        return {**rec,'status':'unavailable-input'}
    inp = gzip.decompress((HERE / (label+'.gp.gz')).read_bytes())
    assert digest(inp)==prepared['public_sha256']
    with tempfile.TemporaryDirectory() as d:
        source = (HERE/'selector.gp').read_text()
        status, out, err, elapsed = gp(source+inp.decode()+'\niferr(probe(G,J),e,print(e);quit(1));quit;\n',d,SELECT_LIMIT)
    rec.update(status=status,seconds=elapsed,stderr=err.strip(),unparsed=[])
    best = [None,None]
    for line in out.splitlines():
        if line.startswith('START '):
            rec['started'].append(int(line.split()[1]))
        elif line.startswith('REDUCED '):
            j,ms = map(int,line.split()[1:])
            rec['reduced'].append([j,ms])
        elif line.startswith('LAYER ') and line.endswith(']'):
            row = ast.literal_eval(line[6:]); j = row[0]
            rec['levels'].append(row[:9])
            for i in range(2):
                if best[i] is None or row[1+i]<best[i]['q']:
                    best[i]=dict(q=row[1+i],level=j,word=row[9+i])
        elif line!='DONE':
            rec['unparsed'].append(line)
    rec['best_column'],rec['best_pair'] = best
    m=len(rec['levels']);rec['columns_priced']=m*n;rec['signed_pairs_priced']=m*n*(n-1)
    if status=='ok' and (m!=n or not out.rstrip().endswith('DONE')):
        rec['status']='invalid-output'
    return rec


def main():
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['freeze','generate','select']);stage=parser.parse_args().stage
    files=['fixture.gp','selector.gp','replay.py','PROTOCOL.md']
    hashes={p:digest((HERE/p).read_bytes()) for p in files}
    entries=[]
    for i,(n,b) in enumerate(PANEL):
        label=f'n{n}-a'+''.join(map(str,b))+f'-s{i}'
        entries.append(dict(id=label,n=n,allocation=b,scramble_sha256=digest(json.dumps(scramble(label,n)).encode())))
    manifest=dict(source_sha256=hashes,cases=entries,tag=TAG,generation_timeout_seconds=GEN_LIMIT,selector_timeout_seconds=SELECT_LIMIT,jobs=2)
    if stage=='freeze':
        if (HERE/'manifest.json').exists(): raise RuntimeError('manifest exists')
        write_json('manifest.json',manifest);print(digest((HERE/'manifest.json').read_bytes()));return
    assert json.loads((HERE/'manifest.json').read_text())==manifest
    assert not (HERE/('inputs.json' if stage=='generate' else 'results.json')).exists()
    with ThreadPoolExecutor(max_workers=2) as pool:
        if stage=='generate':
            data=list(pool.map(generate,entries));write_json('inputs.json',data)
        else:
            inputs=json.loads((HERE/'inputs.json').read_text());data=list(pool.map(select,entries,inputs));write_json('results.json',data)
    print([(r['id'],r['status'],len(r.get('levels',[])),r.get('seconds')) for r in data])

if __name__=='__main__': main()
