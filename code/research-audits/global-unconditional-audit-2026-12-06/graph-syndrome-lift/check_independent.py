"""Independent systematic parity enumeration. No producer imports."""
import copy, hashlib, json, math, sys, time
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
def integer(x):
    v=Fraction(str(x)); assert v.denominator==1; return v.numerator
def matrix(a): return [[integer(x) for x in row] for row in a]
def tr(a): return list(map(list,zip(*a)))
def mm(a,b): return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def mv(a,v): return [sum(x*y for x,y in zip(row,v)) for row in a]
def eye(d): return [[int(i==j) for j in range(d)] for i in range(d)]
def det(a):
    a=[row[:] for row in a]; sign=previous=1
    for k in range(len(a)-1):
        if not a[k][k]:
            p=next((i for i in range(k+1,len(a)) if a[i][k]),None)
            if p is None: return 0
            a[k],a[p]=a[p],a[k]; sign=-sign
        pivot=a[k][k]
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                x=a[i][j]*pivot-a[i][k]*a[k][j]; assert x%previous==0
                a[i][j]=x//previous
            a[i][k]=0
        previous=pivot
    return sign*a[-1][-1]
def energy(g,v):
    assert len(v)==len(g) and all(type(x) is int for x in v) and any(v)
    return sum(x*y for x,y in zip(v,mv(g,v)))
def elimination_counts(coeff,rhs,width):
    # Instrumentation only; direct identities and exhaustive signs check truth.
    a=[[x%2 for x in row]+[b%2] for row,b in zip(coeff,rhs)]
    rank=operations=0; pivots=[]
    for col in range(width):
        p=next((i for i in range(rank,len(a)) if a[i][col]),None)
        if p is None: continue
        a[rank],a[p]=a[p],a[rank]
        for i in range(len(a)):
            if i!=rank and a[i][col]:
                a[i]=[(x+y)%2 for x,y in zip(a[i],a[rank])]; operations+=1
        rank+=1; pivots.append(col)
    return rank,pivots,operations

def verify_result(data,r):
    inp=data['input']; n=integer(inp['n']); d=2*n; assert n==8
    g,j,u=map(matrix,(inp['G'],inp['J'],data['U']))
    assert all(len(a)==d and all(len(row)==d for row in a) for a in (g,j,u))
    assert g==tr(g) and abs(det(u))==1
    for k in range(1,d+1): assert det([row[:k] for row in g[:k]])>0
    assert mm(tr(j),mm(g,j))==g
    power=eye(d)
    for _ in range(n): power=mm(power,j)
    assert power==[[-x for x in row] for row in eye(d)]
    gu=mm(tr(u),mm(g,u)); diagonal=[gu[i][i] for i in range(d)]
    initial=min(range(d),key=lambda i:diagonal[i])
    assert r['n']==n and r['initial_index']==initial and r['initial_basis_energies']==diagonal
    best=diagonal[initial]; word=[row[initial] for row in u]
    improvements=[]; hist=Counter(); counts=r['counts']; processed=counts.get('incumbent_proposals',0)
    assert set(counts)<=set(('incumbent_proposals','subset_xors','subset_entries','syndrome_matching_pairs','ordered_join_rejections','accepted_supports','lift_contexts','gf2_row_xors','consistent_lifts','inconsistent_lifts'))
    assert all(type(v) is int and v>=0 for v in counts.values())
    assert 0<=processed<=2496
    seen=0; size_ends={0:0}
    for size in (1,2,3):
        for support in combinations(range(d),size):
            for tail in product((-1,1),repeat=size-1):
                seen+=1
                if seen>processed: continue
                signs=(1,)+tail
                v=[sum(sign*u[i][pos] for sign,pos in zip(signs,support)) for i in range(d)]
                q=energy(g,v); hist[q]+=1
                if q<best:
                    best,word=q,v
                    improvements.append(dict(energy=q,witness=v,source=dict(kind='sparse_basis',support=list(support),signs=list(signs))))
        size_ends[size]=seen
    assert seen==2496 and r['proposal_histogram']=={str(k):v for k,v in sorted(hist.items())}
    complete_size=r.get('proposal_sizes_complete',0)
    assert complete_size in size_ends and size_ends[complete_size]<=processed
    if complete_size<3: assert processed<=size_ends[complete_size+1]
    report=dict(proposals_checked=processed,systematic_parity_words=0,contexts_checked=0,exhaustive_sign_assignments=0)
    if 'Q' not in r:
        assert r['status']=='UNKNOWN' and not r['supports'] and not r['contexts']
        assert r['improvements']==improvements and r['incumbent']==dict(energy=best,witness=word)
        assert energy(g,word)==best
        return report
    assert processed==2496 and complete_size==3
    q=math.isqrt(g[n][n]); assert q==4 and r['Q']==4
    assert all(g[n+i][k]%4==0 for i in range(n) for k in range(n))
    h=[[g[n+i][k]//4 for k in range(n)] for i in range(n)]; ident=eye(n)
    m=[row+[0]*n for row in ident]+[h[i]+[4*x for x in ident[i]] for i in range(n)]
    a=[[-x for x in h[i]]+ident[i] for i in range(n)]
    assert matrix(r['H'])==h and matrix(r['physical_map'])==m and r['constraint_matrix']==a
    assert mm(tr(m),m)==g
    s=[[int(i==k+1)-int(i==0 and k==n-1) for k in range(n)] for i in range(n)]
    action=[row+[0]*n for row in s]+[[0]*n+row for row in s]
    assert j==action and mm(m,j)==mm(j,m)
    cap=min(best-1,5); assert r['cap']==cap and 0<=cap<=5
    # Completeness from all systematic binary graph words, not the join.
    oracle=set()
    for bits in product((0,1),repeat=n):
        parity=list(bits)+[x%2 for x in mv(h,bits)]
        support=tuple(i for i,x in enumerate(parity) if x)
        if 1<=len(support)<=cap: oracle.add(support)
    report['systematic_parity_words']=2**n
    completed=r.get('support_weights_complete',0); assert 0<=completed<=cap
    supplied=[tuple(rec['support']) for rec in r['supports']]
    assert len(supplied)==len(set(supplied))
    for rec,support in zip(r['supports'],supplied):
        w=len(support)
        assert support in oracle and rec==dict(support=list(support),weight=w,left=list(support[:w//2]),right=list(support[w//2:]))
    assert {s for s in supplied if len(s)<=completed}=={s for s in oracle if len(s)<=completed}
    if r.get('support_coverage_complete'): assert completed==cap and set(supplied)==oracle
    # Accounting replay is separate from the systematic completeness proof.
    columns=[sum((a[i][k]%2)<<i for i in range(n)) for k in range(d)]
    tables={}; entries=xors=0
    for size in range((cap+1)//2+1):
        table={}
        for subset in combinations(range(d),size):
            syndrome=0
            for pos in subset: syndrome^=columns[pos]
            table.setdefault(syndrome,[]).append(subset)
        tables[size]=table; entries+=math.comb(d,size); xors+=size*math.comb(d,size)
    matched=counts.get('syndrome_matching_pairs',0); assert 0<=matched<=100001
    accepted=[]; rejected=visited=0
    for weight in range(1,cap+1):
        ls=weight//2; rs=weight-ls
        for syndrome in sorted(tables[rs]):
            for right in tables[rs][syndrome]:
                for left in tables[ls].get(syndrome,[]):
                    visited+=1
                    if visited>min(matched,100000): continue
                    if left and left[-1]>=right[0]: rejected+=1
                    else: accepted.append(left+right)
    assert set(accepted)==set(supplied) and len(accepted)==len(supplied)
    assert counts.get('accepted_supports',0)==len(supplied) and counts.get('ordered_join_rejections',0)==rejected
    if counts.get('subset_entries',0): assert counts['subset_entries']==entries and counts['subset_xors']==xors
    else: assert not supplied and matched==0 and r['phase']=='graph_acquired'
    if r.get('support_coverage_complete'): assert matched==visited
    elif r['phase']=='budget' and 'matching-pair' in r.get('reason',''): assert matched==100001 and visited>=matched
    contexts=[(4,(),pos) for pos in range(d)] if cap>=4 else []
    for support in sorted(oracle,key=lambda x:(len(x),x)):
        contexts.append((len(support),support,-1))
        if len(support)+4<=cap:
            contexts.extend((len(support)+4,support,pos) for pos in range(d) if pos not in support)
    contexts.sort(); records=r['contexts']
    if 'total_contexts' in r:
        assert r.get('support_coverage_complete') and r['total_contexts']==len(contexts)
    assert len(records)<=len(contexts)
    successful=failed=row_xors=brute_count=0
    for index,rec in enumerate(records):
        e,support,even=contexts[index]
        assert (rec['energy'],tuple(rec['support']),rec['even_coordinate'])==(e,support,even)
        sums=[sum(row[pos] for pos in support) for row in a]; assert all(x%2==0 for x in sums)
        rhs=[(sums[i]//2+(a[i][even] if even>=0 else 0))%2 for i in range(n)]
        assert rec['rhs']==rhs
        coeff=[[row[pos]%2 for pos in support] for row in a]; answer=rec['linear']
        rank,pivots,operations=elimination_counts(coeff,rhs,len(support))
        assert (answer['rank'],answer['pivots'],answer['row_xors'])==(rank,pivots,operations)
        row_xors+=operations
        feasible=False
        for signs in product((-1,1),repeat=len(support)):
            brute_count+=1
            residue=[sum(sign*row[pos] for sign,pos in zip(signs,support))+(2*row[even] if even>=0 else 0) for row in a]
            if all(x%4==0 for x in residue): feasible=True
        assert type(answer['consistent']) is bool and answer['consistent']==feasible
        if feasible:
            successful+=1; bits=answer['solution']
            assert len(bits)==len(support) and all(type(v) is int and v in (0,1) for v in bits)
            assert [x%2 for x in mv(coeff,bits)]==rhs
            physical=[0]*d
            for pos,bit in zip(support,bits): physical[pos]=1-2*bit
            if even>=0: physical[even]=2
            residual=mv(a,physical); assert all(x%4==0 for x in residual)
            original=physical[:n]+[x//4 for x in residual]
            assert rec['physical_word']==physical and rec['original_word']==original
            assert mv(m,original)==physical and sum(x*x for x in physical)==e and energy(g,original)==e
            if e<best:
                best,word=e,original
                improvements.append(dict(energy=e,witness=word,source=dict(kind='mod4_lift',context=index)))
        else:
            failed+=1; mask=answer['left_null_mask']
            assert type(mask) is int and 0<mask<2**n
            lam=[(mask>>i)&1 for i in range(n)]
            assert all(sum(lam[i]*coeff[i][k] for i in range(n))%2==0 for k in range(len(support)))
            assert sum(x*y for x,y in zip(lam,rhs))%2==1
            assert 'physical_word' not in rec and 'original_word' not in rec
    assert counts.get('consistent_lifts',0)==successful and counts.get('inconsistent_lifts',0)==failed
    assert counts.get('gf2_row_xors',0)==row_xors
    attempted=counts.get('lift_contexts',0)
    assert attempted==len(records) or (attempted==100001 and len(records)==100000 and r['phase']=='budget')
    assert r['improvements']==improvements and r['incumbent']==dict(energy=best,witness=word)
    assert energy(g,word)==best
    if r.get('context_coverage_complete'):
        assert r.get('support_coverage_complete') and len(records)==len(contexts)
        lower=min([rec['energy'] for rec in records if rec['linear']['consistent']] or [cap+1])
        assert r['proved_lower_bound']==lower and r['status']==('EXACT' if best==lower else 'UNKNOWN')
        if best==lower: assert r['minimum']==best
    else:
        assert r['status']=='UNKNOWN' and 'proved_lower_bound' not in r and 'minimum' not in r
    report.update(contexts_checked=len(records),exhaustive_sign_assignments=brute_count,
        parity_supports=len(oracle),consistent_contexts=successful,inconsistent_contexts=failed,
        returned_status=r['status'],attained_incumbent=best,complete_context_coverage=bool(r.get('context_coverage_complete')))
    return report

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    started=time.perf_counter(); out=Path(sys.argv[1]); report=dict(status='PARTIAL')
    try:
        frozen=json.loads((HERE/'freeze.json').read_text())
        assert all(sha(HERE/name)==digest for name,digest in frozen['hashes'].items())
        data=json.loads((HERE/'input.json').read_text()); old=HERE.parent/'arithmetic-rounded-products'
        original=json.loads((old/'panel.json').read_text())['cases'][2]
        inherited=json.loads((old/'run/case_2.json').read_text())['result']['preparation']
        assert data['input']==original and data['id']==original['id'] and data['U']==inherited['U']
        source=data['source']
        assert source['input_sha256']==sha(old/'panel.json') and source['case_sha256']==sha(old/'run/case_2.json')
        assert source['old_metric_preparation_seconds']==inherited['seconds']
        assert source['old_full_worker_seconds']==json.loads((old/'run/case_2_process.json').read_text())['seconds']
        assert source['old_fixture_and_seal_seconds']==json.loads((old/'freeze_process.json').read_text())['seconds']
        aggregate=json.loads((out/'results.json').read_text())
        assert aggregate['worker']==json.loads((out/'worker_process.json').read_text())
        rec=aggregate['record']
        if rec is not None: assert rec==json.loads((out/'result.json').read_text())
        checkpoint=aggregate.get('checkpoint')
        if checkpoint is not None:
            assert checkpoint==json.loads((out/'checkpoint.json').read_text())
            assert checkpoint['input_sha256']==sha(HERE/'input.json')
            report['checkpoint']=verify_result(data,checkpoint['result'])
        complete=bool(rec and rec.get('process_status')=='PASS' and aggregate['worker']['returncode']==0 and not aggregate['worker']['timed_out'])
        if complete:
            assert rec['input_sha256']==sha(HERE/'input.json')
            result=rec['result']; report['certificate']=verify_result(data,result); corruptions=[]
            if result.get('context_coverage_complete'):
                damaged=copy.deepcopy(result)
                if damaged['supports']: damaged['supports'].pop()
                else: damaged['supports'].append(dict(support=[0],weight=1,left=[],right=[0]))
                corruptions.append(('support_coverage',damaged))
                damaged=copy.deepcopy(result)
                context=next((c for c in damaged['contexts'] if not c['linear']['consistent']),None)
                if context is not None:
                    context['linear']['left_null_mask']=0
                    corruptions.append(('left_null_obstruction',damaged))
                elif damaged['contexts']:
                    damaged['contexts'][0]['linear'].update(consistent=False,left_null_mask=0)
                    corruptions.append(('false_left_null_obstruction',damaged))
                else:
                    damaged['contexts'].append(dict(energy=4,support=[],even_coordinate=0,rhs=[0]*8,
                        linear=dict(consistent=False,rank=0,pivots=[],left_null_mask=0,row_xors=0)))
                    corruptions.append(('spurious_lift_context',damaged))
                damaged=copy.deepcopy(result); damaged['incumbent']['witness']=[0]*(2*data['input']['n'])
                corruptions.append(('original_witness',damaged)); assert len(corruptions)==3
                for name,damaged in corruptions:
                    try: verify_result(data,damaged)
                    except (AssertionError,KeyError,ValueError,IndexError): pass
                    else: raise AssertionError('accepted corruption '+name)
            report.update(status='PASS',corruption_checks=[name for name,_ in corruptions],
                source_hashes_verified=len(frozen['hashes']),results_sha256=sha(out/'results.json'),
                input_sha256=sha(HERE/'input.json'),inherited_costs=source)
        else: report['reason']='Worker lacked a complete valid record; any saved checkpoint was checked.'
    except Exception as error:
        import traceback
        report.update(error=repr(error),traceback=traceback.format_exc())
    report['seconds']=time.perf_counter()-started
    with (out/'independent_results.json').open('x') as stream:
        json.dump(report,stream,indent=2); stream.write('\n')
    return int(report['status']!='PASS')

if __name__=='__main__': raise SystemExit(main())
