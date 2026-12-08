"""Sparse parity-support coverage and all-sign mod-four linear certificates."""
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import combinations,product
from math import isqrt
import time
from flint import fmpq,fmpq_mat

def mat(a):return fmpq_mat([[fmpq(Fraction(str(x)).numerator,Fraction(str(x)).denominator) for x in row] for row in a])
def rows(a):return [[str(x) for x in row] for row in a.tolist()]
def eye(n):return mat([[int(i==j) for j in range(n)] for i in range(n)])
def ints(a):
    assert all(x.denominator==1 for row in a.tolist() for x in row)
    return [[int(x) for x in row] for row in a.tolist()]
def rotation(n):return mat([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
def block(a,b):
    n=a.nrows();m=b.nrows();return mat([list(row)+[0]*m for row in a.tolist()]+[[0]*n+list(row) for row in b.tolist()])
def gf2_solve(coefficients,rhs,width):
    n=len(rhs);a=[sum((x&1)<<j for j,x in enumerate(row))|((rhs[i]&1)<<width) for i,row in enumerate(coefficients)];transform=[1<<i for i in range(n)];pivots=[];rank=0;operations=0
    for j in range(width):
        pivot=next((i for i in range(rank,n) if a[i]>>j&1),None)
        if pivot is None:continue
        a[rank],a[pivot]=a[pivot],a[rank];transform[rank],transform[pivot]=transform[pivot],transform[rank]
        for i in range(n):
            if i!=rank and a[i]>>j&1:a[i]^=a[rank];transform[i]^=transform[rank];operations+=1
        pivots.append(j);rank+=1
    for i,row in enumerate(a):
        if row==(1<<width):return dict(consistent=False,rank=rank,pivots=pivots,left_null_mask=transform[i],row_xors=operations)
    solution=[0]*width
    for i,j in enumerate(pivots):solution[j]=(a[i]>>width)&1
    return dict(consistent=True,rank=rank,pivots=pivots,solution=solution,row_xors=operations)
class Budget(Exception):pass

def solve(data,checkpoint=lambda x:None):
    started=time.perf_counter();original=data['input'];n=int(original['n']);d=2*n;g=mat(original['G']);j=mat(original['J']);u=mat(data['U']);gg=ints(g);ints(j);ints(u)
    assert g.nrows()==g.ncols()==j.nrows()==j.ncols()==u.nrows()==u.ncols()==d and g==g.transpose() and abs(u.det())==1
    assert n>=2 and n&(n-1)==0 and j.transpose()*g*j==g
    for size in range(1,d+1):assert mat([[g[a,b] for b in range(size)] for a in range(size)]).det()>0
    jp=eye(d)
    for _ in range(n):jp=jp*j
    assert jp==-eye(d)
    s=rotation(n);action=block(s,s)
    gram=ints(u.transpose()*g*u);index=min(range(d),key=lambda k:gram[k][k]);best=gram[index][index];word=[int(u[i,index]) for i in range(d)]
    count=Counter();hist=Counter();r=dict(status='UNKNOWN',phase='validated',n=n,initial_index=index,initial_basis_energies=[gram[k][k] for k in range(d)],improvements=[],proposal_histogram={},supports=[],contexts=[],counts={})
    def save():
        r['incumbent']=dict(energy=best,witness=word);r['counts']=dict(count);r['proposal_histogram']={str(k):v for k,v in sorted(hist.items())};r['seconds']=time.perf_counter()-started;checkpoint(r)
    def accept(q,z,source):
        nonlocal best,word
        z=[int(x) for x in z];zz=mat([[x] for x in z]);assert any(z) and (zz.transpose()*g*zz)[0,0]==q
        if q<best:
            best=q;word=z;r['improvements'].append(dict(energy=q,witness=z,source=source));save()
    save()
    for size in (1,2,3):
        for support in combinations(range(d),size):
            for tail in product((-1,1),repeat=size-1):
                signs=(1,)+tail;q=sum(gram[a][a] for a in support)+2*sum(signs[a]*signs[b]*gram[support[a]][support[b]] for a in range(size) for b in range(a))
                count['incumbent_proposals']+=1;hist[q]+=1
                if q<best:accept(q,[sum(sign*u[i,k] for sign,k in zip(signs,support)) for i in range(d)],dict(kind='sparse_basis',support=list(support),signs=list(signs)))
        r['proposal_histogram']={str(k):v for k,v in sorted(hist.items())};r['proposal_sizes_complete']=size;r['phase']='incumbent_proposals';save()
    if j!=action:
        r.update(phase='finished',reason='unsupported presentation of the dyadic marking');save();return r
    q2=gg[n][n];q=isqrt(q2)
    if q*q!=q2 or q!=4 or any(gg[n+a][n+b]!=q2*int(a==b) for a in range(n) for b in range(n)):
        r.update(phase='finished',reason='unsupported canonical Q4 graph Gram');save();return r
    if any(gg[n+a][b]%q for a in range(n) for b in range(n)):
        r.update(phase='finished',reason='nonintegral recovered graph row');save();return r
    h=mat([[gg[n+a][b]//q for b in range(n)] for a in range(n)]);i=eye(n)
    m=mat([list(row)+[0]*n for row in i.tolist()]+[list(h.tolist()[a])+[q*int(a==b) for b in range(n)] for a in range(n)])
    if m.transpose()*m!=g or m*j!=action*m:
        r.update(phase='finished',reason='unsupported physical graph factorization');save();return r
    assert h*s==s*h
    a=[[-int(h[i,k]) for k in range(n)]+[int(i==k) for k in range(n)] for i in range(n)]
    k=min(best-1,5);r.update(phase='graph_acquired',Q=q,H=rows(h),physical_map=rows(m),constraint_matrix=a,cap=k,support_weights_complete=0);save()
    try:
        # Each half ranges over ALL positions; it is not a fixed coordinate cut.
        tables={};columns=[sum((a[i][j]&1)<<i for i in range(n)) for j in range(d)]
        for size in range((k+1)//2+1):
            bucket=defaultdict(list)
            for support in combinations(range(d),size):
                syndrome=0
                for pos in support:syndrome^=columns[pos];count['subset_xors']+=1
                bucket[syndrome].append(support);count['subset_entries']+=1
            tables[size]=bucket
        for weight in range(1,k+1):
            r['active_support_weight']=weight;leftsize=weight//2;rightsize=weight-leftsize
            for syndrome,rights in sorted(tables[rightsize].items()):
                for right in rights:
                    for left in tables[leftsize].get(syndrome,[]):
                        count['syndrome_matching_pairs']+=1
                        if count['syndrome_matching_pairs']>100000:raise Budget('syndrome matching-pair budget')
                        if left and left[-1]>=right[0]:count['ordered_join_rejections']+=1;continue
                        r['supports'].append(dict(support=list(left+right),weight=weight,left=list(left),right=list(right)));count['accepted_supports']+=1
            r['supports'].sort(key=lambda x:(x['weight'],x['support']));r['support_weights_complete']=weight;r['phase']='support_acquisition';save()
        r['support_coverage_complete']=True
        contexts=[]
        if k>=4:contexts.extend((4,(),pos) for pos in range(d))
        for rec in r['supports']:
            support=tuple(rec['support']);weight=len(support);contexts.append((weight,support,-1))
            if weight+4<=k:contexts.extend((weight+4,support,pos) for pos in range(d) if pos not in support)
        contexts.sort();r['total_contexts']=len(contexts);r['phase']='contexts_acquired';save()
        for energy,support,even in contexts:
            count['lift_contexts']+=1
            if count['lift_contexts']>100000:raise Budget('lift-context budget')
            sums=[sum(a[i][pos] for pos in support) for i in range(n)];assert all(value%2==0 for value in sums)
            rhs=[(sums[i]//2+(a[i][even] if even>=0 else 0))%2 for i in range(n)]
            coefficients=[[a[i][pos]%2 for pos in support] for i in range(n)];answer=gf2_solve(coefficients,rhs,len(support));count['gf2_row_xors']+=answer['row_xors']
            rec=dict(energy=energy,support=list(support),even_coordinate=even,rhs=rhs,linear=answer)
            if answer['consistent']:
                physical=[0]*d
                for pos,bit in zip(support,answer['solution']):physical[pos]=1-2*bit
                if even>=0:physical[even]=2
                residual=[sum(a[i][j]*physical[j] for j in range(d)) for i in range(n)];assert all(x%q==0 for x in residual)
                z=physical[:n]+[x//q for x in residual];assert m*mat([[x] for x in z])==mat([[x] for x in physical]) and sum(x*x for x in physical)==energy
                rec.update(physical_word=physical,original_word=z);count['consistent_lifts']+=1
                r['contexts'].append(rec);accept(energy,z,dict(kind='mod4_lift',context=len(r['contexts'])-1))
            else:count['inconsistent_lifts']+=1;r['contexts'].append(rec)
            r['phase']='sign_lifting';save()
        r['context_coverage_complete']=True
        attainable=[c['energy'] for c in r['contexts'] if c['linear']['consistent']];lower=min(attainable) if attainable else k+1
        r['proved_lower_bound']=lower
        if lower==best:r.update(status='EXACT',minimum=best,reason='complete parity support and mod-four sign-lift coverage')
        else:r['reason']='complete bounded prefix; incumbent exceeds proved prefix'
        r['phase']='finished';save();return r
    except Budget as error:r.update(phase='budget',reason=str(error));save();return r
