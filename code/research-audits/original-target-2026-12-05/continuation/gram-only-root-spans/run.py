"""Freeze public inputs, then check full and thinned hull-root spans in physical metric."""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
from time import perf_counter

HERE=Path(__file__).resolve().parent
PREV=HERE.parent/"gram-only-graph-acquisition"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    path.write_text(json.dumps(data,indent=2)+"\n")


def gp_matrix(A):
    return "["+";".join(",".join(map(str,row)) for row in A)+"]"


def freeze():
    from sympy import Matrix

    if any((HERE/name).exists() for name in ("manifest.json","protocol.json","inputs.json")):
        raise FileExistsError("Existing freeze")
    public=json.loads((PREV/"public.json").read_text())
    raw=[json.loads(line) for line in (PREV/"points.jsonl").read_text().splitlines()]
    for case in public:
        words=[pair for ident,pair,_,_ in raw if ident==case["id"]]
        U=Matrix.zeros(8,0);Z=Matrix.zeros(8,0)
        for w in words:
            column=U.row_join(Matrix(w[:8]))
            if column.rank()>U.cols:
                U=column;Z=Z.row_join(Matrix(w[8:]))
                if U.cols==8: break
        C=2*Z*U.inv()
        assert all(c.is_Integer for c in C) and C==C.T
        asmat=Matrix(words).T
        assert C*asmat[:8,:]==2*asmat[8:,:]
        case['recovered_coefficient_gram']=[[int(x) for x in row] for row in C.tolist()]
    save(HERE/"inputs.json",public)
    save(HERE/"protocol.json",{
        "scope":"New reconstruction test on four retrospective public inputs. No hidden basis or held-out Gram read. Reconstruct public G0 from the preceding frozen public pair ledger; independent tests do not estimate coverage or quantum cost.",
        "hull":"D={w integer:G0 w even}. Compute mod-2 kernel and column HNF of [2I|ker]; verify index via F2 rank and integrality of D^tG0D/2. Exact rational LDL listing through 2 after a verified unimodular LLL reduction, retain every exact norm-two signed root.",
        "three_fixed_sublists":"(1) all sorted signed roots; (2) fix positive first nonzero coordinate, sort in GP Set order and omit indices divisible by 3 (1-based); (3) only first seven of those canonical lines, an intentional deficient control. No attempts choose a sublist after observing any energies.",
        "selector":"For each w, verify w and physical dual v=G^-1 z, z=G0 w/2 integral. Select primal and dual independent bases separately by increasing w^t G w or z^t G^-1 z, ties by root list order. Charge all inspection counts up to achieving full rank. Reject unless ranks N and strict T*S<7; record all outcomes. No orthogonality or frame finding.",
        "physical_listing":"Enumerate exact closed ball through maximum selected primal cost T, using reversed dual-probe order and unreduced rational basis Y=Zrev^-t of the superlattice. Check all Gram-Schmidt squared lengths >=1/S. Keep exactly integer Yk, record all members and membership rejects. Return all shortest and greedy independent witnesses of each successive squared minimum.",
        "independent_truth":"Direct ordinary Gram enumeration in a unimodular LLL basis via coordinate-prefix Schur-complement projections, with nodes and empty integer intervals counted. Rank of complete sublevel word sets at each exact grade gives all successive squared minima. Compare entire physical sets (including zero and signs), minimum, multiplicity and all successive squared minima. Only G and public T enter the reference.",
        "budgets":"One public selector GP subprocess per case with 30s hard wall limit (3 variants share their per-case hull). After all selections, run one independent reference per distinct accepted T per case, each with 30s. Cold launches, 256M stack, no retries. Keep censored and unlaunched paths distinct. Capture stats for all completed parts. All times local classical wall seconds.",
    })
    files=[HERE/n for n in ('run.py','selector.gp','reference.gp','inputs.json','protocol.json')]
    files.extend([PREV/n for n in ('manifest.json','public.json','points.jsonl')])
    gp=Path(shutil.which('gp')).resolve()
    save(HERE/'manifest.json',{'files':{str(p.relative_to(HERE.parent)):sha(p) for p in files},
                              'gp':str(gp),'gp_sha256':sha(gp)})


def invoke(gp, source, call):
    started=perf_counter()
    p=subprocess.Popen([gp,'-q','-f','-s','256M',str(HERE/source)],stdin=subprocess.PIPE,
                       stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    state="ok"
    try:
        out,err=p.communicate((call+';\n').encode(),timeout=max(.001,30-(perf_counter()-started)))
        if p.returncode or err.strip(): state="error"
    except subprocess.TimeoutExpired:
        p.kill();out,err=p.communicate();state="timeout"
    rows=[json.loads(s) for s in out.splitlines(keepends=True) if s.endswith(b'\n')]
    return {'status':state,'wall_seconds':perf_counter()-started,'diagnostic':err.decode(errors='replace')},rows


def record_selection(pub,gp):
    g,j,c=(gp_matrix(pub[k]) for k in ('gram','action','recovered_coefficient_gram'))
    status,rows=invoke(gp,'selector.gp',f'decode({g},{j},{c})')
    variants={};roots=[];words={};hull={}
    for tag,*data in rows:
        if tag=='hull':
            keys='hull_index nodes dead_internal_nodes hull_ball_count root_count canonical_lines'.split()
            hull=dict(zip(keys,data,strict=True))
        elif tag=='root': roots.append(data[0])
        else:
            label,*data=data
            item=variants.setdefault(label,{'status':'incomplete'})
            if tag=='word':
                words[label].append(data[0])
            elif tag=='spans':
                keys='verified_root_inputs primal_rank dual_rank primal_attempts dual_attempts primal_basis dual_covector_basis'.split()
                item.update(zip(keys,data,strict=True))
            elif tag=='rank_reject':
                item.update(status='rank_reject')
            elif tag=='cap_reject':
                item.update(status='cap_reject',T=data[0],S=data[1],TS=data[2])
            elif tag=='accepted':
                keys='T S TS dual_index enumeration_nodes dead_internal_nodes superlattice_candidates membership_rejects physical_count minimum shortest_count successive_squared_minima successor_witnesses successor_attempts'.split()
                item.update(zip(keys,data,strict=True));item['status']=tag;words[label]=[]
            else: raise ValueError(tag)
    if status['status']=='ok':
        assert len(roots)==hull['root_count'] and len(variants)==3
        for label,vs in words.items():assert len(vs)==variants[label]['physical_count']
    return {'id':pub['id'],'selector':status,'hull':hull,'variants':variants},roots,words


def do_reference(pub,case,words,gp):
    g=gp_matrix(pub['gram'])
    cache={}
    for label,item in case['variants'].items():
        if item['status']!='accepted':continue
        T=Fraction(*item['T'])
        if T not in cache:
            state,rows=invoke(gp,'reference.gp',f'compare_original({g},{T})')
            expected=set()
            for tag,*data in rows:
                if tag=='summary':
                    keys='reference_nodes dead_internal_nodes physical_count minimum shortest_count successive_squared_minima'.split()
                    state.update(zip(keys,data,strict=True))
                elif tag=='word': expected.add(tuple(data[0]))
                else: raise ValueError(tag)
            if state['status']=='ok':assert len(expected)==state['physical_count']
            cache[T]=(state,expected)
        ref,expected=cache[T]
        if case['selector']['status']=='ok' and ref['status']=='ok':
            got={tuple(w) for w in words[label]}
            item['reference_comparison']={'extra':len(got-expected),'missing':len(expected-got),
                'matching_minimum':ref['minimum']==item['minimum'],
                'matching_shortest_count':ref['shortest_count']==item['shortest_count'],
                'matching_successive_squared_minima':ref['successive_squared_minima']==item['successive_squared_minima']}
    case['references_by_T']={str(t):state for t,(state,_) in cache.items()}


def run():
    target=HERE/'results.json';ledger=HERE/'words.jsonl'
    if target.exists() or ledger.exists(): raise FileExistsError("Existing outcomes")
    mf=HERE/'manifest.json';m=json.loads(mf.read_text())
    for path,h in m['files'].items(): assert sha(HERE.parent/path)==h
    gp=m['gp'];assert sha(Path(gp))==m['gp_sha256']
    pubs=json.loads((HERE/'inputs.json').read_text())
    states=[record_selection(pub,gp) for pub in pubs]
    with ledger.open('x') as f:
        for pub,(case,roots,words) in zip(pubs,states):
            do_reference(pub,case,words,gp)
            for v in roots: f.write(json.dumps([case['id'],'root',v],separators=(',',':'))+'\n')
            for label,vs in words.items():
                for v in vs: f.write(json.dumps([case['id'],label,v],separators=(',',':'))+'\n')
            print(case['id'],case['selector']['status'],case.get('hull',{}).get('root_count'),[(k,v['status']) for k,v in case['variants'].items()],flush=True)
    save(target,{'manifest_sha256':sha(mf),'word_ledger_sha256':sha(ledger),'cases':[r[0] for r in states]})


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('command',choices=['freeze','run'])
    if p.parse_args().command=='freeze':freeze()
    else:run()
