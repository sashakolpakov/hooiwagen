"""Post hoc quotient coverage for every completed miss in the 27-case panel."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import diagnose as previous
p=previous.pilot
from flint import fmpz_mat
HOLD=HERE.parents[1]/'affine-orbit-holdout'
TRUTH=p.EXP/'ramified_pullback_truth.json'
EXPECTED='0fa872045a5d9f615bde67d377f8170b3d83b3ce47c5433411781f46f902e56c'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pin():
    sources=[Path(__file__).resolve(), HERE/'PROTOCOL.md',HERE/'check.py',HERE/'freeze.json',HERE/'first-attempt.md',HERE.parent/'diagnose.py',HERE.parent/'freeze.json',
             HOLD/'run.py',HOLD/'verify_grades.py',HOLD/'frozen.json',HOLD/'protocol.md',
             p.INPUT,TRUTH,previous.PILOT/'run.py',*p.DEPS]
    assert sha(HOLD/'frozen.json')==EXPECTED
    return {'files':{str(f.relative_to(p.ROOT)):sha(f) for f in sources},
            'case_seconds':60,'selector':EXPECTED}


def worker(name):
    case=next(c for c in p.read(p.INPUT) if c['id']==name)
    saved=next(c for c in p.read(HOLD/'results.json')['cases'] if c['id']==name)
    assert saved==p.read(HOLD/'cases'/(name+'.json'))
    g,j,anchors,targets,labels,raw=previous.public_stage(case,saved)
    ref=next(c for c in p.read(TRUTH)['cases'] if c['id']==name)
    mu=ref['minimum']
    assert mu<saved['selected']['minimum'] and min(raw)>mu
    words=ref['minima']
    assert all(len(w)==g.nrows() and all(type(a) is int for a in w) for w in words)
    shell={tuple(w) for w in words}
    mm=p.from_columns(words)
    assert len(shell)==len(words)>0 and p.energies(g,mm)==[mu]*len(shell)
    jm=j*mm
    assert {p.column(jm,i) for i in range(jm.ncols())}==shell
    rows=[]
    nonzero_hit_words=set()
    any_hit_words=set()
    zero=(0,)*g.nrows()
    for c,old in zip(anchors,saved['anchors']):
        price=old['minimum']
        assert price>mu and p.energies(g,p.from_columns([old['witness']]))==[price]
        inv=c.inv()
        num,den=inv.numer_denom()
        den=int(den)
        assert den>0 and num*c==den*(j**0)
        rkeys=previous.residue_keys(num,den,targets)
        mkeys=previous.residue_keys(num,den,mm)
        rt,ms=defaultdict(list),defaultdict(list)
        for i,key in enumerate(rkeys):
            rt[key].append(i)
        for i,key in enumerate(mkeys):
            ms[key].append(i)
        common=set(rt)&set(ms)
        records=[]
        for key in sorted(common):
            i=rt[key][0]; h=ms[key][0]
            dif=p.from_columns([tuple(x-y for x,y in zip(p.column(targets,i),words[h]))])
            coeff,check_den=(inv*dif).numer_denom()
            assert check_den==1 and c*coeff==dif
            any_hit_words.update(tuple(words[k]) for k in ms[key])
            if key!=zero:
                nonzero_hit_words.update(tuple(words[k]) for k in ms[key])
            records.append({'key':list(key),'targets':len(rt[key]),'signed_minima':len(ms[key]),
                            'example':{'raw_label':labels[i],'minimum_index':h,'quotient':p.column(coeff,0)}})
        rows.append({'source_column':old['source_column'],'orbit_index':old['orbit_index'],
                     'index_denominator':den,'babai_minimum':price,'raw_classes':len(rt),
                     'minimum_classes':len(ms),'common_classes':len(common),
                     'targets_in_winning_classes':sum(len(rt[k]) for k in common),
                     'signed_minima_covered':sum(len(ms[k]) for k in common),
                     'target_minimum_incidences':sum(len(rt[k])*len(ms[k]) for k in common),
                     'zero_reference_minima':len(ms.get(zero,[])),'zero_targets':len(rt.get(zero,[])),
                     'zero_target_minimum_incidences':len(ms.get(zero,[]))*len(rt.get(zero,[])),
                     'matches':records})
    return {'id':name,'status':'complete','reference_minimum':mu,'selected':saved['selected']['minimum'],
            'shell_size':len(shell),'all_class_union_signed_words':len(any_hit_words),
            'nonzero_class_union_signed_words':len(nonzero_hit_words),
            'classification':('nearest-plane miss' if nonzero_hit_words else
                              'only zero class represented' if any_hit_words else 'no winning class represented'),
            'anchors':rows,'work':{'ambient_reductions':1,'additional_babai_calls':0,
            'raw_target_classes':len(rows)*targets.ncols(),'reference_classes':len(rows)*len(shell),
            'implicit_target_minimum_pairs':len(rows)*targets.ncols()*len(shell)}}


def run():
    assert p.read(HERE/'freeze-v2.json')==pin()
    grades=p.read(HOLD/'grade_comparison.json')
    blind=HOLD/'results.json'
    assert grades['blind_ledger_sha256']==sha(blind) and grades['reference_sha256']==sha(TRUTH)
    rows=p.read(blind)['cases']
    assert len(rows)==len(grades['cases'])==27
    assert [r['id'] for r in rows]==[r['id'] for r in grades['cases']]
    states=[]
    for raw,grade in zip(rows,grades['cases']):
        assert raw['status']==grade['status']
        reason=raw['status']
        if reason=='complete':
            assert grade['selected']==raw['selected']['minimum']
            assert grade['minimum']<=grade['selected']
            reason='miss' if grade['selected']>grade['minimum'] else 'hit'
        states.append({'id':raw['id'],'selector_outcome':reason})
    sealed={'selector_results_sha256':sha(blind),'grade_comparison_sha256':sha(HOLD/'grade_comparison.json'),
            'cases':states,'per_case':{r['id']:sha(HOLD/'cases'/(r['id']+'.json')) for r in states}}
    p.write_once(HERE/'completed-input-hashes.json',sealed)
    outcomes=[]
    for r in states:
        if r['selector_outcome']!='miss':
            continue
        start=monotonic()
        name=r['id']
        try:
            proc=subprocess.run([sys.executable,'-B',__file__,'worker',name],capture_output=True,text=True,timeout=60)
            result=json.loads(proc.stdout) if proc.returncode==0 else {'id':name,'status':'error','stderr':proc.stderr}
        except subprocess.TimeoutExpired:
            result={'id':name,'status':'timeout','limit_seconds':60}
        result['wall_seconds']=round(monotonic()-start,5)
        outcomes.append(result)
        print(name,result['status'],result.get('classification',''),flush=True)
    p.write_once(HERE/'results.json',{'panel':states,'miss_diagnostics':outcomes})


if __name__=='__main__':
    if sys.argv[1:]==['freeze']:
        p.write_once(HERE/'freeze-v2.json',pin())
    elif sys.argv[1:]==['run']:
        run()
    elif len(sys.argv)==3 and sys.argv[1]=='worker':
        print(json.dumps(worker(sys.argv[2])))
    else:
        raise SystemExit('usage: check.py freeze|run')
