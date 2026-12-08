"""Independent exact audit; imports neither producer nor pinned theta code.

No arithmetic runs at import. Intersection uses an integer congruence kernel;
theta visits every denominator coset, without scalar-orbit shortcuts.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, lcm, prod
from pathlib import Path
import hashlib
import json
import os
import sys
import time
import uuid
from flint import fmpq, fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

def matrix(rows):
    data = [[Fraction(str(x)) for x in row] for row in rows]
    return fmpq_mat([[fmpq(x.numerator,x.denominator) for x in row] for row in data])

def integral(a):
    data = a.tolist()
    assert all(x.denominator == 1 for row in data for x in row)
    return fmpz_mat([[int(x) for x in row] for row in data])

def identity(n):
    return matrix([[int(i == j) for j in range(n)] for i in range(n)])

def rotation(n):
    return matrix([[int(i == j+1)-int(i == 0 and j == n-1)
                    for j in range(n)] for i in range(n)])

def check_input(data):
    g,j = matrix(data['G']),matrix(data['J']); n=g.nrows()
    assert n>=2 and n&(n-1)==0 and g.ncols()==n and j.nrows()==j.ncols()==n
    integral(g); integral(j)
    assert g == g.transpose() and j.transpose()*g*j == g
    # Independent Sylvester test, not producer's LDL routine.
    for k in range(1,n+1):
        assert matrix([[g[a,b] for b in range(k)] for a in range(k)]).det()>0
    power=identity(n)
    for _ in range(n):power=power*j
    assert power == -identity(n)
    return g,j

def norm_word(word):
    n=len(word); out=[0]*n
    support=[(i,x) for i,x in enumerate(word) if x]
    for i,a in support:
        for j,b in support:
            exponent=(i-j)%(2*n)
            out[exponent%n]+=a*b*(1 if exponent<n else -1)
    return out

def multiplication(word):
    n=len(word); columns=[]; current=list(word)
    for _ in range(n):
        columns.append(current); current=[-current[-1]]+current[:-1]
    return matrix(list(map(list,zip(*columns))))

def check_witness(g,word,energy):
    assert len(word)==g.nrows() and any(word)
    assert all(Fraction(str(x)).denominator==1 for x in word)
    z=matrix([[x] for x in word])
    assert (z.transpose()*g*z)[0,0]==energy

def complete_factor_check(n,k,alpha,reported):
    """Whole coefficient shell at K<=3, including every phase and sign."""
    positions=list(combinations(range(1,n),k-1))
    rank={support:i for i,support in enumerate(positions)}
    first=None; tests=matches=0
    for support in combinations(range(n),k):
        for signs in product((-1,1),repeat=k):
            word=[0]*n
            for i,sign in zip(support,signs):word[i]=sign
            tests+=1
            if norm_word(word)!=alpha:continue
            matches+=1
            if word[0]!=1:continue
            rest=tuple(i for i in support if i); sign_rank=0
            for i in rest:sign_rank=2*sign_rank+int(word[i]==1)
            attempt=rank[rest]*(2**(k-1))+sign_rank+1
            if first is None or attempt<first[0]:first=(attempt,word)
    if reported.get('factor') is None:
        assert first is None and matches==0
        assert reported['factor_search_complete'] is True
        assert reported['factor_attempts']==len(positions)*2**(k-1)
    else:
        assert first==(reported['factor_attempts'],reported['factor'])
        assert reported['factor_search_complete'] is False
    return {'full_coefficient_words':tests,'matching_words':matches}

def column_hnf(a):
    rows=[row for row in a.transpose().hnf().tolist() if any(row)]
    assert len(rows)==a.nrows()
    h=fmpz_mat(rows).transpose(); n=h.nrows()
    assert all(h[i,j]==0 for i in range(n) for j in range(i+1,n))
    assert all(h[i,i]>0 for i in range(n))
    return h

class Quotient:
    def __init__(self,h):
        self.h=[[int(x) for x in row] for row in h.tolist()]
        self.n=len(self.h); self.diag=[self.h[i][i] for i in range(self.n)]
        self.size=prod(self.diag)
        self.reps=list(product(*(range(d) for d in self.diag)))
        self.indices={v:i for i,v in enumerate(self.reps)}
    def key(self,vector):
        v=list(vector)
        for j in range(self.n):
            q=v[j]//self.diag[j]
            if q:
                for i in range(j,self.n):v[i]-=q*self.h[i][j]
        return tuple(v)
    def label(self,vector):return self.indices[self.key(vector)]

def congruence_intersection(b):
    """For selfdual I=B Z^n, z in I iff B^T z is integral."""
    n=b.nrows(); den=lcm(*(int(x.denominator) for row in b.tolist() for x in row))
    p=integral(b*den)
    stacked=fmpz_mat(p.tolist()+[[den*int(i==j) for j in range(n)] for i in range(n)])
    h,u=stacked.hnf(transform=True)
    assert u*stacked==h and abs(u.det())==1
    assert all(h[i,j]==0 for i in range(n,2*n) for j in range(n))
    # Bottom relation rows of [P; D I] give P^T z+D w=0.
    a=column_hnf(fmpz_mat([[int(u[n+j,i]) for j in range(n)] for i in range(n)]))
    assert a.det()!=0
    integral(b.transpose()*fmpq_mat(a))
    k=integral(b.inv()*fmpq_mat(a))
    return a,column_hnf(k)

def all_coset_theta(b,cap,index_limit=512):
    started=time.perf_counter(); n=b.nrows()
    gram=integral(b.transpose()*b); assert gram.det()==1
    a,k=congruence_intersection(b)
    assert 0<abs(a.det())<=index_limit
    x,y=Quotient(a),Quotient(k)
    assert x.size==y.size and x.size%2==1 and x.size<=index_limit
    width=isqrt(cap)+1; moves=[]
    for j in range(n):
        by_digit={}
        for digit in range(-width,width+1):
            labels=[]
            for rep in x.reps:
                target=list(rep); target[j]+=digit
                labels.append(x.label(target))
            by_digit[digit]=labels
        moves.append(by_digit)
    theta=[0]*(cap+1); work=Counter(); orders=Counter()
    for rep in y.reps:  # Every coset, with multiplicity one: no orbit shortcut.
        value=b*matrix([[z] for z in rep]); centers=[]; shifts=[]
        for i in range(n):
            q=Fraction(str(value[i,0])); shift=(2*q.numerator+q.denominator)//(2*q.denominator)
            centers.append(q-shift); shifts.append(shift)
        den=lcm(*(z.denominator for z in centers)); orders[den]+=1
        nums=[int(z*den) for z in centers]
        squared=sum(z*z for z in nums); assert squared%den==0
        base=squared//den; budget=den*cap-base; work['cosets']+=1
        if budget<0:
            work['baseline_rejected']+=1; continue
        target=x.label(shifts); table={(0,x.label([0]*n)):1}
        for j in range(n):
            options=[(digit,den*digit*digit+2*nums[j]*digit)
                     for digit in range(-width,width+1)]
            assert all(cost>=0 for _,cost in options)
            next_table={}
            for (cost,syndrome),count in table.items():
                work['states']+=1
                for digit,extra in options:
                    work['transitions']+=1
                    if cost+extra>budget:continue
                    key=(cost+extra,moves[j][digit][syndrome])
                    next_table[key]=next_table.get(key,0)+count
            table=next_table
            work['peak_states']=max(work['peak_states'],len(table))
        for (cost,syndrome),count in table.items():
            if syndrome!=target:continue
            energy,remainder=divmod(base+cost,den)
            assert remainder==0 and 0<=energy<=cap
            theta[energy]+=count
    assert theta[0]==1 and work['cosets']==x.size
    return {'theta':theta,'N':x.size,'work':dict(work),
            'denominator_histogram':dict(orders),'seconds':time.perf_counter()-started}

def coefficient_shell(b,cap):
    assert cap<=2 and all(x.denominator==1 for row in b.tolist() for x in row)
    n=b.nrows(); inverse=b.inv(); counts=[1]+[0]*cap; attempts=0
    for energy in range(1,cap+1):
        for positions in combinations(range(n),energy):
            for signs in product((-1,1),repeat=energy):
                physical=[0]*n
                for i,sign in zip(positions,signs):physical[i]=sign
                attempts+=1; coordinates=inverse*matrix([[x] for x in physical])
                if all(x.denominator==1 for row in coordinates.tolist() for x in row):
                    counts[energy]+=1
    return {'theta':counts,'attempts':attempts}

def reject(call):
    try:call()
    except (AssertionError,ValueError,ZeroDivisionError):return True
    raise AssertionError('corrupted certificate was accepted')

def require_equal(left,right):
    assert left==right

def verify_record(data,r,completed):
    assert r['original_input']==data
    g,j=check_input(data); n=g.nrows(); index=min(range(n),key=lambda i:g[i,i])
    k=int(g[index,index]); seed=[int(i==index) for i in range(n)]
    assert r['n']==n and Fraction(r['determinant'])==Fraction(str(g.det()))
    assert r['seed_index']==index and r['seed_energy']==k and r['seed']==seed
    c=matrix(r['orbit']); v=matrix([[x] for x in seed]); expected=v
    assert c.nrows()==c.ncols()==n and c.det()!=0
    for column in range(n):
        assert [c[i,column] for i in range(n)]==[expected[i,0] for i in range(n)]
        expected=j*expected
    alpha=[int((v.transpose()*g*c)[0,z]) for z in range(n)]
    assert r['autocorrelation']==alpha and alpha[0]==k
    report={'id':data['id'],'status':r['status'],'completed':completed}
    if 'local_gate' not in r:
        assert not completed and r['status']=='UNKNOWN'
        return report
    odd=sum(alpha[z] for z in range(1,n//2,2)); gate=n>=4 and k==3 and odd%2==1
    assert r['local_gate']=={'eligible':n>=4 and k==3,'odd_coefficient_sum':odd,'passes':gate}
    if gate:
        assert r['status']=='EXACT' and r['minimum']==3 and r['witness']==seed
        check_witness(g,seed,3); report['independent_branch']='dyadic norm obstruction'
        return report
    if k>3:
        assert r['status']=='UNKNOWN'; return report
    if 'factor_search_complete' not in r:
        assert not completed and r['status']=='UNKNOWN'; return report
    report['factor_search']=complete_factor_check(n,k,alpha,r)
    if 'factor' not in r:
        assert r['status']=='UNKNOWN'; return report
    beta=r['factor']; b=matrix(r['embedding'])
    assert norm_word(beta)==alpha and b==multiplication(beta)*c.inv()
    assert b.transpose()*b==g and b*j==rotation(n)*b
    assert r['embedding_verified'] is True
    wrong=list(beta); wrong[0]+=4
    reject(lambda:require_equal(norm_word(wrong),alpha))
    bad=matrix(r['embedding']); bad[0,0]+=2*abs(bad[0,0])+1
    reject(lambda:require_equal(bad.transpose()*bad,g))
    report['corruption_rejections']=2
    if 'coefficient_shell' in r:
        check=coefficient_shell(b,k-1); saved=r['coefficient_shell']
        assert saved['cap']==k-1 and check['theta']==saved['theta']
        assert check['attempts']==saved['attempts']
        for energy,word in saved['witnesses'].items():check_witness(g,word,int(energy))
        report['independent_coefficient_shell']=check; theta=check['theta']
    elif 'theta' in r:
        assert g.det()==1 and r['index_limit']==512
        assert matrix(r['basis_numerator'])/r['basis_denominator']==b
        check=all_coset_theta(b,k-1); saved=r['theta']
        assert check['theta']==saved['theta'] and check['N']==saved['N']==r['intersection_index']
        assert saved['cap']==k-1 and saved['status']=='complete'
        for energy,w in saved['witnesses_by_energy'].items():
            e=int(energy); z=matrix([[x] for x in w['original_basis_coordinates']])
            physical=matrix([[x] for x in w['numerator']])/w['denominator']
            assert b*z==physical and (physical.transpose()*physical)[0,0]==e
            assert any(w['original_basis_coordinates'])==(e!=0)
        report['independent_all_cosets']=check; theta=check['theta']
    else:
        assert r['status']=='UNKNOWN'
        if 'intersection_index' in r:
            a,_=congruence_intersection(b)
            assert abs(a.det())==r['intersection_index']
            if completed:assert r['intersection_index']>512
        elif completed:assert g.det()!=1
        return report
    minimum=next((e for e in range(1,k) if theta[e]),k)
    assert r['status']=='EXACT' and r['minimum']==minimum
    check_witness(g,r['witness'],minimum)
    reject(lambda:check_witness(g,[0]*n,minimum))
    corrupted=list(theta); corrupted[0]+=1
    reject(lambda:require_equal(corrupted,theta))
    report['corruption_rejections']+=2
    report['minimum']=minimum
    return report

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def source_check(panel):
    expected=[]; hashes={}; inherited=[]
    for k in (1,4,5,6):
        path=ROOT/f'arithmetic-rounded-products/run/case_{k}.json'
        child=json.loads(path.read_text())['result']['children'][0]
        expected.append({'id':f'saved-unary-{k}','G':child['gram'],'J':child['action']})
        hashes[str(path.relative_to(ROOT))]=sha(path)
        process=ROOT/f'arithmetic-rounded-products/run/case_{k}_process.json'
        hashes[str(process.relative_to(ROOT))]=sha(process)
        inherited.append({'id':expected[-1]['id'],
                          'source_case_seconds':json.loads(process.read_text())['seconds']})
    for scale in (1,3):
        expected.append({'id':f'gaussian-{scale}',
                         'G':[[scale,0],[0,scale]],'J':[[0,-1],[1,0]]})
    for n in (8,32):
        s=rotation(n); one=identity(n); t=s+s.transpose()
        gram=integral(one+t+t*t)  # Independent expression, no h coefficient literals.
        expected.append({'id':f'local-obstruction-{n}',
                         'G':[[int(x) for x in row] for row in gram.tolist()],
                         'J':[[int(x) for x in row] for row in s.tolist()]})
    assert panel['cases']==expected and panel['source_hashes']==hashes
    assert panel['inherited_case_costs']==inherited
    assert all(set(case)=={'id','G','J'} for case in panel['cases'])
    return len(hashes)

def publish_exclusive(path,value):
    temporary=path.with_name(path.name+'.tmp-'+uuid.uuid4().hex)
    with temporary.open('x') as stream:
        json.dump(value,stream,indent=2,sort_keys=True)
        stream.flush(); os.fsync(stream.fileno())
    os.link(temporary,path); temporary.unlink()

def main():
    started=time.perf_counter(); out=Path(sys.argv[1])
    panel=json.loads((HERE/'panel.json').read_text())
    frozen=json.loads((HERE/'freeze.json').read_text())
    for name,digest in frozen['hashes'].items():assert sha(HERE/name)==digest
    source_count=source_check(panel)
    results=json.loads((out/'results.json').read_text())
    assert len(results['cases'])==len(panel['cases'])==8
    assert results['inherited_case_costs']==panel['inherited_case_costs']
    digest=sha(HERE/'panel.json'); reports=[]; retained_failures=[]
    for i,(data,item) in enumerate(zip(panel['cases'],results['cases'])):
        assert item['id']==data['id']
        record=item.get('record'); completed=bool(record and not record.get('malformed'))
        if (not completed or item['process']['returncode']!=0
                or item['process']['timed_out']):
            retained_failures.append({'id':data['id'],'process':item['process'],
                                      'record_present':bool(record),
                                      'malformed_record':bool(record and record.get('malformed'))})
        if completed:
            assert record['status']=='completed' and record['index']==i and record['id']==data['id']
            assert record['panel_sha256']==digest; result=record['result']
        else:
            checkpoint=item.get('checkpoint')
            if checkpoint is None:
                reports.append({'id':data['id'],'status':'NO_CHECKPOINT'}); continue
            assert checkpoint['index']==i and checkpoint['panel_sha256']==digest
            result=checkpoint['result']
        report=verify_record(data,result,completed)
        if data['id']=='gaussian-1' and completed:
            assert result['status']=='EXACT' and result['minimum']==1
        if data['id']=='gaussian-3' and completed:
            assert result['status']=='UNKNOWN' and result.get('factor_search_complete') is True
        if data['id'].startswith('local-obstruction-') and completed:
            assert result['status']=='EXACT' and result['minimum']==3
        reports.append(report)
    controls={}
    for scale in (1,3):
        values=Counter(scale*(a*a+b*b) for a,b in product(range(-2,3),repeat=2))
        assert min(e for e in values if e)==scale
        controls[str(scale)]={'box_points':25,'minimum':scale,
                              'counts_through_three':{str(e):v for e,v in values.items() if e<=3}}
    reject(lambda:check_input({'G':[[1,0],[0,1]],'J':[[0,0],[0,0]]}))
    answer={'status':'PARTIAL' if retained_failures else 'PASS','cases':reports,'source_bindings':source_count,
            'retained_process_failures':retained_failures,'gaussian_box_controls':controls,
            'invalid_action_rejected':True,'seconds':time.perf_counter()-started,
            'scope':'Exact independent checks of saved claims; UNKNOWN and interrupted cases remain unresolved.'}
    publish_exclusive(out/'independent_results.json',answer)
    print(json.dumps({'status':answer['status'],'cases':len(reports),'seconds':answer['seconds']}))

if __name__=='__main__':
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
    main()
