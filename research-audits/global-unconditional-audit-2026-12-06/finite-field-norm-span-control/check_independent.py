#!/usr/bin/env python3
"""Independent tiny-field value-space checker. No producer imports."""
import copy
import hashlib
import itertools
import json
import os
from pathlib import Path
import sys
import time

HERE=Path(__file__).resolve().parent
SPECS=((2,1,1,3),(2,2,1,2),(2,3,1,2),(3,1,1,3),
       (3,2,1,3),(2,2,2,2),(2,3,2,2),(3,2,2,2))

def load(path):return json.loads(path.read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def save(path,value):
    tmp=path.with_name(path.name+'.tmp.'+str(os.getpid()))
    with tmp.open('x') as f:
        json.dump(value,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(tmp,path);tmp.unlink()

def rref(rows,p,width=None):
    if width is None:width=len(rows[0]) if rows else 0
    a=[[int(x)%p for x in row] for row in rows]
    assert all(len(row)==width for row in a)
    pivots=[];r=0
    for j in range(width):
        pivot=next((i for i in range(r,len(a)) if a[i][j]),None)
        if pivot is None:continue
        a[r],a[pivot]=a[pivot],a[r];z=pow(a[r][j],p-2,p)
        a[r]=[z*x%p for x in a[r]]
        for i in range(len(a)):
            if i!=r and a[i][j]:
                z=a[i][j];a[i]=[(x-z*y)%p for x,y in zip(a[i],a[r])]
        pivots.append(j);r+=1
        if r==len(a):break
    return a[:r],pivots

def kernel(rows,p,width):
    a,pivots=rref(rows,p,width);answer=[]
    for free in range(width):
        if free in pivots:continue
        v=[0]*width;v[free]=1
        for i,j in enumerate(pivots):v[j]=-a[i][free]%p
        answer.append(v)
    return answer

def determinant(rows,p):
    n=len(rows);a=[[x%p for x in row] for row in rows];value=1
    assert all(len(row)==n for row in a)
    for j in range(n):
        pivot=next((i for i in range(j,n) if a[i][j]),None)
        if pivot is None:return 0
        if pivot!=j:a[j],a[pivot]=a[pivot],a[j];value=-value%p
        z=a[j][j];value=value*z%p;inverse=pow(z,p-2,p)
        for i in range(j+1,n):
            factor=a[i][j]*inverse%p
            for h in range(j,n):a[i][h]=(a[i][h]-factor*a[j][h])%p
    return value

class Field:
    """Tuple-valued polynomial quotient, independent of integer lookup tables."""
    def __init__(self,p,f,modulus):
        assert p in (2,3) and 1<=f<=3
        self.p=p;self.f=f;self.q=p**f;self.mod=tuple(modulus)
        assert len(self.mod)==f+1 and self.mod[-1]==1
        assert all(type(x) is int and 0<=x<p for x in self.mod)
        if f>=2:
            assert all(sum(c*pow(x,j,p) for j,c in enumerate(self.mod))%p for x in range(p))
        self.zero=(0,)*f;self.one=(1,)+(0,)*(f-1)
        self.alpha=self.one if f==1 else (0,1)+(0,)*(f-2)
    def decode(self,a):
        assert type(a) is int and 0<=a<self.q
        result=[]
        for _ in range(self.f):result.append(a%self.p);a//=self.p
        return tuple(result)
    def encode(self,a):return sum(x*self.p**j for j,x in enumerate(a))
    def add(self,a,b):return tuple((x+y)%self.p for x,y in zip(a,b))
    def neg(self,a):return tuple(-x%self.p for x in a)
    def multiply(self,a,b):
        c=[0]*(2*self.f-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):c[i+j]=(c[i+j]+x*y)%self.p
        for j in range(len(c)-1,self.f-1,-1):
            z=c[j]
            for h in range(self.f+1):c[j-self.f+h]=(c[j-self.f+h]-z*self.mod[h])%self.p
        return tuple(c[:self.f])
    def power(self,a,n):
        result=self.one
        while n:
            if n&1:result=self.multiply(result,a)
            a=self.multiply(a,a);n//=2
        return result
    def norm(self,a):
        columns=[]
        for j in range(self.f):
            e=tuple(int(i==j) for i in range(self.f));columns.append(self.multiply(a,e))
        return determinant([list(row) for row in zip(*columns)],self.p)

def polynomial_add(a,b,F):
    out=dict(a)
    for exponent,value in b.items():out[exponent]=F.add(out.get(exponent,F.zero),value)
    return {e:c for e,c in out.items() if c!=F.zero}

def polynomial_multiply(a,b,F):
    out={}
    for e,c in a.items():
        for d,v in b.items():
            z=tuple(x+y for x,y in zip(e,d));out[z]=F.add(out.get(z,F.zero),F.multiply(c,v))
    return {e:c for e,c in out.items() if c!=F.zero}

def polynomial_power(a,n,F):
    dimension=len(next(iter(a))) if a else 1
    out={(0,)*dimension:F.one}
    for _ in range(n):out=polynomial_multiply(out,a,F)
    return out

def evaluate(poly,x,F):
    value=F.zero
    for exponents,coefficient in poly.items():
        term=coefficient
        for a,e in zip(x,exponents):term=F.multiply(term,F.power(a,e))
        value=F.add(value,term)
    return value

def same_space(a,b,p,width):assert rref(a,p,width)[0]==rref(b,p,width)[0]

def reject(call):
    try:call()
    except (AssertionError,ValueError,KeyError):return True
    raise AssertionError('Corruption accepted')

def canonical(poly,F):
    return tuple(sorted((e,F.encode(c)) for e,c in poly.items() if c!=F.zero))

def expected_polynomials(F,R,k):
    zero={};one={(0,)*R:F.one};x={(1,)+(0,)*(R-1):F.one}
    answer=[zero]
    if R==1:
        answer.extend({(j,):F.one} for j in range(k+1))
        a=polynomial_add(x,{(0,):F.alpha},F)
        answer.extend(polynomial_power(a,j,F) for j in range(1,k+1))
        answer.append(polynomial_multiply(x,a,F))
    else:
        assert R==2 and k==2
        answer.extend({e:F.one} for e in itertools.product(range(k+1),repeat=R) if sum(e)<=k)
        y={(0,1):F.one};a=polynomial_add(x,y,F)
        b=polynomial_add(x,{(0,1):F.alpha},F)
        answer.extend([a,b,polynomial_power(a,2,F),polynomial_power(b,2,F),
                       polynomial_multiply(a,b,F),polynomial_add(x,one,F),polynomial_add(y,one,F)])
    return answer

def parse_columns(columns,F,R,k):
    polynomials=[]
    for column in columns:
        poly={}
        for term in column['terms']:
            e=tuple(term['exponents']);assert len(e)==R and all(type(a) is int and a>=0 for a in e) and sum(e)<=k
            assert e not in poly
            c=F.decode(term['coefficient']);assert c!=F.zero
            poly[e]=c
        polynomials.append(poly)
    expected=expected_polynomials(F,R,k)
    assert sorted(canonical(a,F) for a in polynomials)==sorted(canonical(a,F) for a in expected)
    assert len({c['label'] for c in columns})==len(columns)
    return polynomials

def verify_field_table(table,F):
    assert len(table)==F.q and all(len(row)==F.q for row in table)
    for a in range(F.q):
        for b in range(F.q):
            assert type(table[a][b]) is int
            assert table[a][b]==F.encode(F.multiply(F.decode(a),F.decode(b)))

def verify_space(record,truth,p,width):
    expected,unused=rref(truth,p,width)
    assert record['rank']==len(expected)
    assert len(record['row_basis'])==len(expected)
    assert all(len(row)==width and all(type(x) is int and 0<=x<p for x in row) for row in record['row_basis'])
    same_space(record['row_basis'],expected,p,width)
    annihilator=record['annihilator']
    assert len(annihilator)==width-len(expected)
    assert all(len(row)==width and all(type(x) is int and 0<=x<p for x in row) for row in annihilator)
    same_space(annihilator,kernel(expected,p,width),p,width)
    return expected

def truth_tables(polynomials,F,R):
    result=[]
    for point in itertools.product(range(F.q),repeat=R):
        physical=tuple(F.decode(a) for a in point)
        values=[F.norm(evaluate(poly,physical,F)) for poly in polynomials]
        result.append((point,values))
    assert len(result)==F.q**R
    return result

def descend_rows(rows,F,width):
    answer=[]
    for row in rows:
        assert len(row)==width
        coordinates=[F.decode(x) for x in row]
        answer.extend([[a[j] for a in coordinates] for j in range(F.f)])
    return answer

def verify_case(record,case):
    assert record['status']=='PASS' and record['input']==case
    Q,f,R,k=(case[a] for a in ('Q','f','R','k'))
    F=Field(Q,f,case['modulus']);field=record['field']
    assert field['q']==F.q and field['encoding']=='base Q, constant coefficient first'
    verify_field_table(field['multiplication'],F)
    assert field['sha256']==hashlib.sha256(json.dumps(field['multiplication'],separators=(',',':')).encode()).hexdigest()
    polys=parse_columns(record['columns'],F,R,k);P=len(polys)
    tables=truth_tables(polys,F,R);truth=[v for x,v in tables]
    expected=verify_space(record,truth,Q,P)
    assert len(record['strata'])==1<<R
    union=[];strata=[];offers=retained=masks_reached=0
    for mask,part in enumerate(record['strata']):
        active=[j for j in range(R) if mask>>j&1];assert part['active']==active
        local=[v for x,v in tables if all((x[j]!=0)==(j in active) for j in range(R))]
        assert len(local)==(F.q-1)**len(active)
        basis=verify_space(part,local,Q,P);union.extend(basis)
        same_space(descend_rows(part['coefficient_rows'],F,P),local,Q,P)
        r=len(active)
        if not r:
            assert part['carry_bound']==0 and part['carry_width']==1 and part['labels']==[] and part['layers']==[]
            assert part['origin_norm_row']==local[0] and part['coefficient_rows']==local
            assert part['wrap_path'] is None
        else:
            C=k//(Q-1);W=(C+1)**r;labels=[list(a) for a in itertools.product(range(min(Q-1,k+C)+1),repeat=r)]
            assert part['carry_bound']==C and part['carry_width']==W and part['labels']==labels
            assert len(part['layers'])==f;previous={0:1}
            for j,layer in enumerate(part['layers']):
                assert layer['layer']==j and layer['tuple_dimension']==P*W*W
                expected_offers={}
                for old,n in previous.items():
                    if n==0:continue
                    for digit in labels:
                        target=old|sum(1<<i for i,a in enumerate(digit) if a<Q-1)
                        expected_offers[target]=expected_offers.get(target,0)+n
                seen=[a['mask'] for a in layer['masks']]
                assert seen==sorted(expected_offers)
                following={}
                for item in layer['masks']:
                    assert item['offered']==expected_offers[item['mask']]
                    assert type(item['retained']) is int and 0<=item['retained']<=min(item['offered'],P*W*W)
                    following[item['mask']]=item['retained'];offers+=item['offered'];retained+=item['retained'];masks_reached+=1
                previous=following
            assert len(part['coefficient_rows'])==previous.get((1<<r)-1,0)
        strata.append(dict(active=active,points=len(local),rank=len(basis)))
    same_space(union,truth,Q,P)
    work=record['work']
    assert work['tuple_offers']==offers and work['matrices_offered']==P*offers
    assert work['retained_tuple_dimensions']==retained and work['masks_reached']==masks_reached
    assert work['maximum_carry_width']==max(s['carry_width'] for s in record['strata'])
    for field_work,size,degree in ((work['extension_field'],F.q,f),(work['base_field'],Q,1)):
        assert field_work['table_entries']==size*size and field_work['table_coefficient_products']==size*size*degree*degree
        assert all(type(v) is int and v>=0 for v in field_work.values())
    cross=record['tensor_cross_check'];assert cross['eligible']==(Q>k)
    if Q>k:
        verify_space(cross,truth,Q,P);same_space(descend_rows(cross['coefficient_rows'],F,P),truth,Q,P)
        n=1;D=sum(1 for e in itertools.product(range(k+1),repeat=R) if sum(e)<=k)
        assert len(cross['layers'])==f
        for j,layer in enumerate(cross['layers']):
            assert layer['layer']==j and layer['offered']==n*D
            n=layer['retained'];assert 0<=n<=P
        assert len(cross['coefficient_rows'])==n
    else:assert cross=={'eligible':False}
    one={(0,)*R:F.one};power={(Q-1,)+(0,)*(R-1):F.one}
    constant=next(i for i,a in enumerate(polys) if a==one)
    indicator=next(i for i,a in enumerate(polys) if a==power)
    wrap=record['controls']['wrap']
    assert wrap==dict(column=indicator,input_digits=[Q-1]*f,output_digits=[0]*f,carries=[1]*f,
                      unreduced_exponent=F.q-1,canonical_exponent=0,matrix_entries=[1]*f)
    for part in record['strata']:
        assert part['wrap_path']==(wrap if part['active']==[0] else None)
    c=[0]*P;c[constant]=1;c[indicator]=Q-1
    control=record['controls']['zero_support']
    assert control==dict(coefficients=c,torus_annihilated=True,full_annihilated=False,origin_value=1)
    for x,values in tables:assert sum(a*b for a,b in zip(c,values))%Q==int(x[0]==0)
    if Q==2:
        ix=next(i for i,a in enumerate(polys) if a=={(1,)+(0,)*(R-1):F.one})
        ix2=next(i for i,a in enumerate(polys) if a=={(2,)+(0,)*(R-1):F.one})
        relation=[0]*P;relation[ix]=relation[ix2]=1
        assert record['controls']['norm_square_identity']==dict(coefficients=relation,annihilated=True)
        assert all(sum(a*b for a,b in zip(relation,v))%Q==0 for v in truth)
    else:assert record['controls']['norm_square_identity'] is None
    result=dict(id=case['id'],points=len(tables),columns=P,rank=len(expected),strata=strata,
                tuple_offers=offers,maximum_carry_width=work['maximum_carry_width'],
                physical_norm_method='multiplication-matrix determinant',wrap_verified=True,zero_support_verified=True,
                other_field_operation_counts='Producer instrumentation; nonnegativity and table counts checked.')
    return result,(F,truth,constant)

def corruptions(record,context):
    F,truth,constant=context;P=len(record['columns']);out=[]
    bad=copy.deepcopy(record);assert bad['annihilator']
    bad['annihilator'][0][constant]=(bad['annihilator'][0][constant]+1)%F.p
    out.append(reject(lambda:verify_space(bad,truth,F.p,P)))
    # First fixed case is one-dimensional. Omitting its origin leaves only the torus span.
    torus=record['strata'][-1]
    out.append(reject(lambda:verify_space(torus,truth,F.p,P)))
    table=copy.deepcopy(record['field']['multiplication']);table[1][1]=0
    out.append(reject(lambda:verify_field_table(table,F)))
    return out

def main():
    begin=time.perf_counter();out=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'run'
    destination=out/'independent_results.json';assert not destination.exists()
    frozen=load(HERE/'freeze.json')
    for name,digest in frozen['hashes'].items():assert sha(HERE/name)==digest,name
    panel=load(HERE/'panel.json');cases=panel['cases'];binding=sha(HERE/'panel.json')
    assert tuple(tuple(c[a] for a in ('Q','f','R','k')) for c in cases)==SPECS
    assert panel['aggregate_seconds']==30 and panel['independent_domain_points']==187
    for c in cases:
        expected=[0,1] if c['f']==1 else {(2,2):[1,1,1],(2,3):[1,1,0,1],(3,2):[1,0,1]}[(c['Q'],c['f'])]
        assert c['modulus']==expected
    if (out/'results.json').exists():
        summary=load(out/'results.json');assert summary['panel_sha256']==binding
        inventory=summary['cases'];result_hash=sha(out/'results.json')
    else:
        inventory=[dict(file=p.name,sha256=sha(p),status=load(p)['status'])
                   for p in sorted(out.glob('case_*.json'),key=lambda p:int(p.stem.split('_')[1]))]
        summary=dict(status='PARTIAL');result_hash=None
    assert len(inventory)<=len(cases)
    reports=[];passed=[];points=0;completed=0
    for i,entry in enumerate(inventory):
        assert entry['file']==f'case_{i}.json'
        path=out/entry['file'];assert sha(path)==entry['sha256'];record=load(path)
        assert record['panel_sha256']==binding and record['case_index']==i and record['status']==entry['status']
        assert record['status'] in ('PASS','PARTIAL','FAIL')
        if record['status']!='PASS':
            reports.append(dict(id=cases[i]['id'],status='UNVERIFIED',producer_status=record['status'],sha256=entry['sha256']))
            continue
        report,context=verify_case(record['result'],cases[i]);completed+=1;points+=report['points']
        report.update(status='PASS',sha256=entry['sha256']);reports.append(report)
        if i==0:passed=corruptions(record['result'],context)
    if 'completed_cases' in summary:assert summary['completed_cases']==completed
    complete=(len(inventory)==len(cases) and completed==len(cases) and summary['status']=='PASS')
    if complete:assert points==187 and passed==[True,True,True]
    report=dict(status='PASS' if complete else 'PARTIAL',completed_cases=completed,
                independent_domain_points=points,cases=reports,corruptions_rejected=sum(passed),
                corruption_scope=['known constant coefficient in a true relation','origin omitted from the first case','one times one multiplication'],
                panel_sha256=binding,results_sha256=result_hash,freeze_sha256=sha(HERE/'freeze.json'),
                producer_imports=False,seconds=time.perf_counter()-begin)
    save(destination,report)
    print(json.dumps({k:report[k] for k in ('status','completed_cases','independent_domain_points','corruptions_rejected','seconds')}))

if __name__=='__main__':main()
