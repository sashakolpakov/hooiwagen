"""Frozen public Hermitian projection-line experiment. Run freeze, select, truth, evaluate."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import platform
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[2] / 'experiments'
sys.path.insert(0, str(EXP))
import flint
from flint import fmpz_mat, fmpq_mat
from deterministic_gram_lll import lll_basis
from exact_svp import enumerate_minimum, NodeLimit
from lower_field_acquisition import eye, field_degree, int_rows, vector, rational_span, saturated_basis

PROTOCOL = {
 'retrospective':'All 28 frozen ramified_pullback_inputs cases, in their original order, including both prior 8-case nonfree cohorts, both delayed-grade tests and all original ten.',
 'fresh':'Existing acquisition_corpus._fresh_filter with its unchanged tag, two ternary filters, order-17 nonprincipal basis. Seeds 12,13,14,15, after the original tag seeds 0..11.',
 'anchors':'Exact deterministic Gram-LLL on original G, delta 3/4, descending size reduction, nearest ties up, strict Lovasz swaps. Eight columns sorted by (original squared energy, zero-based LLL column).',
 'selector':'Use only G,J. Pairing H(u,v)=sum_s ((J^s u)^T G v) zeta^s linear in v. t_kl=H(a_k,a_l)/H(a_k,a_k). First loop over j,k,l, output t_kl*a_j; second over i,j,k,l, signs +1 then -1, output a_i+sign*t_kl*a_j. Solve every distinct nonzero saturated Q(zeta8) line in first-seen order with the original G. Count all 8704 attempts.',
 'counts':'Attempt stream codes: 0=zero, 1=first distinct line, 2=duplicate. Nonzero rank other than four is a failure; positive rank-one F-lines cannot be dependent. Layout documented in results. Every encountered line gets an entry even if child budget runs out.',
 'pricing':'Exact FLINT integral Gram-LLL of each rank4 lattice provides an initial witness. Verify integral unimodularity and congruence. exact_svp.enumerate_minimum charges exact LDL nodes and returns complete child shell. Record selected global best witnesses, each line minimum, node charges and originating tuple. No early stopping on success.',
 'budgets':{'child_nodes':100000,'case_nodes':5000000,'soft_case_seconds':240,'reference_nodes':5000000,'reference_seconds':150},
 'time_caps':'240s elapsed from start of case caps the start of further child solves only; finish the active child and generate and deduplicate every subsequent proposal. Report actual generation, pricing, LLL and total elapsed times. Hard process failures retained separately.',
 'reference':'All 28 existing independent exact shells in ramified_pullback_truth; fresh cases use acquisition_corpus.solve_truth in independent GP subprocess. Compare full selected minimum vectors and exact field-line signatures of original ambient minima. In all cases save fresh reference failures.',
 'outputs':'per-case files with attempts and unique child ledger, separate references for fresh cases and summary across all cases. No tuning or replacement after outcomes.',
}

def read(path): return json.loads(path.read_text())

def save(path,data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
    tmp.replace(path)

def digest(path): return sha256(path.read_bytes()).hexdigest()

def freeze():
    if (HERE/'manifest.json').exists(): raise ValueError('Already frozen')
    from sympy import Matrix, eye as sy_eye
    from acquisition_corpus import _fresh_filter, _integer_rows
    old=read(EXP/'ramified_pullback_inputs.json')
    raw=read(EXP/'nonfree_input.json')
    base=Matrix(raw['coefficient_basis_numerator']); den=raw['basis_denominator']
    assert len(old)==28
    action=next(c['J'] for c in old if c['id']=='order17-base')
    fresh=[]
    for seed in range(12,16):
        weight=sy_eye(32)
        for j in range(2):
            f=_fresh_filter(seed,j); weight+=f.T*f
        fresh.append({'id':f'hermitian-nonfree-{seed}','G':_integer_rows(base.T*weight*base/den**2),'J':action})
    inputs=old+fresh
    assert len(set(c['id'] for c in inputs))==32
    save(HERE/'inputs.json',inputs); save(HERE/'protocol.json',PROTOCOL)
    deps=['acquisition_corpus.py','arithmetic_descent.py','deterministic_gram_lll.py','exact_svp.py','lower_field_acquisition.py','scalar_schur.py','sunit_probe.py','nonfree_input.json','ramified_pullback_inputs.json','ramified_pullback_truth.json']
    import ast
    pending=deps.copy()
    while pending:
        name=pending.pop()
        if not name.endswith('.py'): continue
        for node in ast.walk(ast.parse((EXP/name).read_text())):
            if isinstance(node,ast.ImportFrom) and node.module:
                sub=node.module+'.py'
                if (EXP/sub).is_file() and sub not in deps:
                    deps.append(sub); pending.append(sub)
    save(HERE/'manifest.json',{'python':platform.python_version(),'flint':flint.__version__,
         'source_sha256':{str(p.relative_to(HERE.parents[2])):digest(p) for p in
                            [HERE/'run.py',HERE/'inputs.json',HERE/'protocol.json',*(EXP/f for f in deps)]}})
    print(digest(HERE/'manifest.json'))

def verify():
    for p,h in read(HERE/'manifest.json')['source_sha256'].items():
        if digest(HERE.parents[2]/p)!=h: raise ValueError('Frozen dependency changed: '+p)
    if read(HERE/'protocol.json')!=PROTOCOL: raise ValueError('Protocol mismatch')

def negacyclic(coeff):
    n=len(coeff)
    return fmpz_mat([[coeff[(i-j)%n]*(1 if i>=j else -1) for j in range(n)] for i in range(n)])

def bits(matrix): return max((abs(int(x)).bit_length() for x in matrix.entries()),default=0)

def signature_hash(signature):
    return sha256(str(signature).encode()).hexdigest()

def select(case):
    before=time.monotonic()
    g=fmpz_mat(case['G']); act=fmpz_mat(case['J'])
    n=field_degree(act); d=g.nrows()
    assert d>=8 and n>=4 and g==g.transpose() and act.transpose()*g*act==g
    u=fmpz_mat(lll_basis(int_rows(g))); gu=u.transpose()*g*u
    order=sorted(range(d),key=lambda j:(int(gu[j,j]),j))[:8]
    anchors=[fmpz_mat([[u[i,j]] for i in range(d)]) for j in order]
    lll_time=time.monotonic()-before
    orbit=[]
    for a in anchors:
        rows=[]; col=a
        for _ in range(n):
            rows.append(vector(col)); col=act*col
        orbit.append(fmpz_mat(rows).transpose())
    quartic=act**(n//4); powers=[eye(d),quartic,quartic**2,quartic**3]
    anchor_mat=fmpz_mat([vector(a) for a in anchors]).transpose()
    products={}; ratio_bits=0
    for k in range(8):
        h=orbit[k].transpose()*g*anchor_mat
        hh=negacyclic([h[i,k] for i in range(n)])
        ratios=hh.inv()*h
        assert hh*ratios==h
        for l in range(8):
            col=fmpq_mat(n,1,[ratios[i,l] for i in range(n)])
            scalar,den=col.numer_denom()
            ratio_bits=max(ratio_bits,bits(scalar),abs(int(den)).bit_length())
            for j in range(8):
                products[j,k,l]=(orbit[j]*scalar,int(den))
    def proposals():
        for j in range(8):
            for k in range(8):
                for l in range(8):
                    top,den=products[j,k,l]; yield top,den
        for i in range(8):
            for j in range(8):
                for k in range(8):
                    for l in range(8):
                        top,den=products[j,k,l]
                        for sign in (1,-1): yield den*anchors[i]+sign*top,den
    seen={}; lines=[]; attempts=[]; counts=Counter(); nodes=0; price=0.
    best=None; witnesses=set(); maxbits=Counter()
    for num,(w,den) in enumerate(proposals()):
        bound=bits(w); dbits=abs(den).bit_length()
        maxbits['proposal_numerator']=max(maxbits['proposal_numerator'],bound)
        maxbits['proposal_denominator']=max(maxbits['proposal_denominator'],dbits)
        if not bound:
            attempts.append([0,None,bound,dbits]); counts['zero']+=1; continue
        signature=rational_span([vector(p*w) for p in powers])
        if signature[0]!=4: raise ValueError('Nonzero line has rank different from 4')
        idx=seen.get(signature)
        if idx is not None:
            attempts.append([2,idx,bound,dbits]); counts['duplicate']+=1; continue
        idx=len(lines); seen[signature]=idx
        attempts.append([1,idx,bound,dbits]); counts['distinct']+=1
        row={'first':num,'signature':signature_hash(signature)}; lines.append(row)
        if time.monotonic()-before>=PROTOCOL['budgets']['soft_case_seconds']:
            row['status']='time_cap'; continue
        allowance=min(PROTOCOL['budgets']['child_nodes'],PROTOCOL['budgets']['case_nodes']-nodes)
        if allowance<=0: row['status']='case_node_cap'; continue
        start=time.monotonic()
        try:
            b=saturated_basis(signature,d)
            cg=b.transpose()*g*b
            row['basis_bits']=bits(b); row['gram_bits']=bits(cg)
            red,change=cg.lll(transform=True,gram='exact',rep='gram')
            assert abs(change.det())==1 and change*cg*change.transpose()==red
            vectors=b*change.transpose()
            mu,short,used=enumerate_minimum(int_rows(red),min(int(red[i,i]) for i in range(4)),allowance)
            nodes+=used; row.update(status='complete',mu=mu,nodes=used)
            if best is None or mu<=best:
                if mu!=best: witnesses.clear(); best=mu
                for v in short:
                    x=vectors*fmpz_mat(4,1,v); assert (x.transpose()*g*x)[0,0]==mu
                    witnesses.add(vector(x))
        except NodeLimit:
            nodes+=allowance; row.update(status='child_node_cap',nodes=allowance)
        finally:
            price+=time.monotonic()-start
    assert len(attempts)==8704==sum(counts.values())
    elapsed=time.monotonic()-before
    out={'id':case['id'],'n':n,'rank':d//n,'attempts':attempts,'attempt_layout':['status_code','line_id','coordinate_numerator_bits','common_denominator_bits'],
         'anchors':order,'anchor_vectors':[vector(a) for a in anchors],'anchor_energies':[int(gu[i,i]) for i in order],
         'counts':dict(counts,dependent_nonzero=0),'max_bits':dict(maxbits,scalar=ratio_bits),
         'children':lines,'child_status':dict(Counter(r['status'] for r in lines)),
         'best':best,'best_vectors':sorted(witnesses),'nodes':nodes,'lll_seconds':lll_time,
         'pricing_seconds':price,'generation_including_lll_seconds':elapsed-price,'seconds':elapsed}
    save(HERE/'cases'/f"{case['id']}.json",out)
    return f"{case['id']} {len(lines)} children, {out['child_status']}, {elapsed:.2f}s"

def truth(case):
    from acquisition_corpus import solve_truth
    try: result=solve_truth({'gram':case['G']},PROTOCOL['budgets']['reference_nodes'],PROTOCOL['budgets']['reference_seconds'])
    except (RuntimeError,subprocess.TimeoutExpired,ValueError) as exc: result={'censored':str(exc)}
    save(HERE/'truth'/f"{case['id']}.json",{'id':case['id'],**result})
    return case['id']+' '+str(result.get('minimum','censored'))

def run(which,jobs):
    verify(); inp=read(HERE/'inputs.json')
    if which=='truth': inp=inp[28:]
    folder=HERE/('truth' if which=='truth' else 'cases'); folder.mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        jobs={pool.submit(truth if which=='truth' else select,c):c for c in inp}
        for fut in as_completed(jobs):
            c=jobs[fut]
            try: print(fut.result(),flush=True)
            except Exception as error:
                save(folder/(c['id']+'.json'),{'id':c['id'],'error':repr(error)})
                print(c['id'],repr(error),flush=True)

def evaluate():
    verify()
    refs={c['id']:c for c in read(EXP/'ramified_pullback_truth.json')['cases']}
    for p in (HERE/'truth').glob('*.json'): refs[p.stem]=read(p)
    summary=[]
    for c in read(HERE/'inputs.json'):
        name=c['id']; sel=read(HERE/'cases'/(name+'.json')); ref=refs[name]
        info={'id':name,'reference_minimum':ref.get('minimum'),'truth_censored':ref.get('censored',ref.get('error')),
              'reference_nodes':ref.get('enumeration_nodes')}
        if 'error' in sel: info['selector_error']=sel['error']
        else:
            info.update({k:sel[k] for k in ['n','rank','best','counts','child_status','nodes','max_bits','seconds','pricing_seconds','lll_seconds']})
            info['baseline']=min(sel['anchor_energies'])
            info['best_child_basis_bits']=max((r.get('basis_bits',0) for r in sel['children']),default=0)
            if isinstance(ref.get('minima'),list):
                minima={tuple(v) for v in ref['minima']}
                j=fmpz_mat(c['J']); d=j.nrows(); p=j**(sel['n']//4)
                sigs={x:signature_hash(rational_span([vector((p**i)*fmpz_mat(d,1,x)) for i in range(4)])) for x in minima}
                child={a['signature']:a for a in sel['children']}
                covered={x for x,s in sigs.items() if s in child}
                priced={x for x in covered if child[sigs[x]]['status']=='complete'}
                found={tuple(v) for v in sel['best_vectors']} & minima
                assert priced==found
                info.update(shell_size=len(minima),covered=len(covered),priced_covered=len(priced),best_single_product=min((r['mu'] for r in sel['children'] if r['first']<512 and 'mu' in r),default=None))
        summary.append(info)
    save(HERE/'evaluation.json',summary)
    for c in summary: print(c['id'],c.get('best'),c.get('reference_minimum'),c.get('covered'),c.get('shell_size'))

if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('mode',choices=('freeze','select','truth','evaluate'))
    parser.add_argument('--jobs',type=int,default=4); args=parser.parse_args()
    if args.mode=='freeze': freeze()
    elif args.mode=='evaluate': evaluate()
    else: run(args.mode,args.jobs)
