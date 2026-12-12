"""Reconstruct the public degree-64 orbit menu, then compare sealed shortest cosets."""
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from time import monotonic
from flint import fmpz_mat

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import diagnose as prior
p=prior.pilot
SELECT=HERE.parents[1]/'affine-orbit-degree64'
FIX=HERE.parents[1]/'no-descent-64'
EXPECTED='e4e2c7213d05ddc431f6a52e9fe126122bef99ba521db4e77c56804be3c9c3f6'


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def freeze():
    data=[Path(__file__).resolve(),HERE/'PROTOCOL.md',HERE.parent/'diagnose.py',
          SELECT/'protocol.md',SELECT/'run.py',SELECT/'frozen.json',SELECT/'results.json',
          SELECT/'progress.jsonl',SELECT/'public-receipt.json',SELECT/'comparison.json',
          FIX/'input.json',FIX/'manifest.json',FIX/'verification-only.json',
          prior.PILOT/'run.py',*p.DEPS]
    assert sha(SELECT/'results.json')==EXPECTED
    assert sha(FIX/'input.json')==p.read(SELECT/'public-receipt.json')['public_file_sha256']
    return {'case':'degree64-canonical-half-class-product','seconds':60,
            'sha256':{str(path.relative_to(p.ROOT)):sha(path) for path in data}}


def index_by_class(keys):
    out=defaultdict(list)
    for i,key in enumerate(keys):
        out[key].append(i)
    return out


def worker():
    start=monotonic()
    public=p.read(FIX/'input.json')
    past=p.read(SELECT/'results.json')
    assert set(public)=={'id','G','J'} and past['status']=='complete'
    assert past['scored_raw']==4096 and past['scored_corrected']==32768
    saved=past['run']
    progress=[json.loads(line) for line in (SELECT/'progress.jsonl').read_text().splitlines()]
    g,j=(fmpz_mat(public[key]) for key in ('G','J'))
    n=g.nrows(); identity=j**0
    assert n==64 and g==g.transpose() and j.transpose()*g*j==g and j**n==-identity
    u=p.gram_lll(g)
    cols=[p.column(u,i) for i in range(n)]
    q=p.energies(g,u)
    assert q==next(r['values'] for r in progress if r['stage']=='column_energies')
    anchors=[]; seen=set()
    for i in sorted(range(n),key=lambda k:(q[k],cols[k],k)):
        orbit=p.orbit(cols[i],j)
        key=min(orbit+[tuple(-a for a in v) for v in orbit])
        if key in seen:
            continue
        seen.add(key)
        c=p.from_columns(orbit)
        old=saved['anchors'][len(anchors)]
        assert (i+1,q[i],abs(int(c.det())))==(old['source_column'],old['anchor_energy'],old['orbit_index'])
        anchors.append(c)
        if len(anchors)==8:
            break
    assert len(anchors)==len(saved['anchors'])==8
    menu=cols.copy()
    labels=[f'b{i+1}' for i in range(n)]
    for i in range(n):
        for k in range(i+1,n):
            for sign in (1,-1):
                menu.append(tuple(a+sign*b for a,b in zip(cols[i],cols[k])))
                labels.append(f"b{i+1}{'+' if sign==1 else '-'}b{k+1}")
    targets=p.from_columns(menu)
    raw=p.energies(g,targets)
    assert raw==next(r['values'] for r in progress if r['stage']=='raw_energies')
    assert len(raw)==n*n and prior.normalized(p.summary(raw,targets,labels))==saved['raw']
    corrected=[r for r in progress if r['stage']=='corrected_energies']
    assert len(corrected)==8
    for r,old in zip(corrected,saved['anchors']):
        e=r['values']
        assert len(e)==n*n and r['source_column']==old['source_column']
        assert all(type(x) is int and x>=0 for x in e)
        assert e.count(0)==old['zero'] and sum(x>0 for x in e)==old['nonzero']
        assert min(x for x in e if x)==old['minimum'] and e.count(old['minimum'])==old['tied_proposals']
        assert sum(0<a<b for a,b in zip(e,raw))==old['strictly_lower_than_own_target']
        assert p.energies(g,p.from_columns([old['witness']]))==[old['minimum']]
    seconds_before_reference=monotonic()-start
    words=p.read(FIX/'verification-only.json')['signed_minima_original_written_coordinates']
    mu=4
    assert all(len(w)==n and all(type(a) is int for a in w) for w in words)
    shell={tuple(w) for w in words}; mm=p.from_columns(words)
    assert len(shell)==len(words)==256 and p.energies(g,mm)==[mu]*256
    assert {tuple(int(a) for a in row) for row in (j*mm).transpose().tolist()}==shell
    all_words=set(); nz_words=set(); rows=[]
    for c,old in zip(anchors,saved['anchors']):
        inv=c.inv(); num,den=inv.numer_denom(); den=int(den)
        assert den>0 and num*c==den*identity
        rk=index_by_class(prior.residue_keys(num,den,targets))
        mk=index_by_class(prior.residue_keys(num,den,mm))
        common=set(rk)&set(mk); zero=(0,)*n
        extra=[]
        for key in sorted(common):
            i=rk[key][0]; k=mk[key][0]
            dif=p.from_columns([tuple(x-y for x,y in zip(menu[i],words[k]))])
            quotient,divisor=(inv*dif).numer_denom()
            assert divisor==1 and c*quotient==dif
            all_words.update(tuple(words[t]) for t in mk[key])
            if key!=zero:
                nz_words.update(tuple(words[t]) for t in mk[key])
            extra.append({'key':list(key),'targets':len(rk[key]),'signed_minima':len(mk[key]),
                          'example':{'label':labels[i],'minimum_index':k,'quotient':p.column(quotient,0)}})
        rows.append({'source_column':old['source_column'],'anchor_energy':old['anchor_energy'],
           'orbit_index':old['orbit_index'],'quotient_denominator':den,'babai_minimum':old['minimum'],
           'raw_classes':len(rk),'minimum_classes':len(mk),'common_classes':len(common),
           'common_targets':sum(len(rk[k]) for k in common),
           'covered_minima':sum(len(mk[k]) for k in common),'common_pairs':sum(len(rk[k])*len(mk[k]) for k in common),
           'zero_targets':len(rk.get(zero,[])),'zero_minima':len(mk.get(zero,[])),
           'zero_pairs':len(rk.get(zero,[]))*len(mk.get(zero,[])),'common_class_examples':extra})
    return {'status':'complete','public_id':public['id'],'reference_graded_energy':mu,
            'raw_minimum':min(raw),'selected':saved['selected']['minimum'],'reference_size':len(words),
            'union_all_covered':len(all_words),'union_nonzero_covered':len(nz_words),
            'classification':'nearest-plane miss' if nz_words else 'zero class only' if all_words else 'no winning class represented',
            'anchors':rows,'raw_targets':len(raw),'compared_target_classes':len(anchors)*len(raw),
            'compared_reference_classes':len(anchors)*len(words),
            'implicit_pair_comparisons':len(anchors)*len(words)*len(raw),
            'archived_corrected_energies_checked':sum(len(r['values']) for r in corrected),
            'additional_gram_lll':1,'additional_babai_calls':0,'additional_svp_calls':0,
            'public_stages_before_reference_seconds':round(seconds_before_reference,5)}


def run():
    assert freeze()==p.read(HERE/'freeze.json')
    start=monotonic()
    try:
        child=subprocess.run([sys.executable,'-B',__file__,'worker'],capture_output=True,text=True,timeout=60)
        result=json.loads(child.stdout) if not child.returncode else {'status':'error','stderr':child.stderr,'returncode':child.returncode}
    except subprocess.TimeoutExpired:
        result={'status':'timeout','cap':60}
    result['worker_wall_seconds']=round(monotonic()-start,5)
    p.write_once(HERE/'results.json',result)
    print(result['status'],result.get('classification',''),result['worker_wall_seconds'])


if __name__=='__main__':
    if sys.argv[1:]==['freeze']: p.write_once(HERE/'freeze.json',freeze())
    elif sys.argv[1:]==['run']: run()
    elif sys.argv[1:]==['worker']: print(json.dumps(worker()))
    else: raise SystemExit('usage: check.py freeze|run')
