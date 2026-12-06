"""An unpinned native rounded window gives projective cuts at both primes over 3.

Run python3 experiments/ternary_projective_window.py. Pass --line-leaves
for the two first-place HNF/LLL leaves, or --transcript-state for an all-ten-slope
parity preparation from the root LLL cap. Both modes require python-flint.
The scale 2 and window
modulus 63 were explored on small fixtures. Both are fixed across all grades,
all splits, both field places and the independent control. The row transfer
keeps a basis of F3 evaluation vectors per (two energies, one rounded residue).
The same rounded window is repriced with one F9 line counter when one place
cuts and the other is unrestricted. Multiplication by X transfers product
branches between the two orders of the grades. A separate charged diagnostic
tests the complement of a line with coordinate-weighted feature spans.
Only the independent audit explicitly scans all physical grade pairs.
This fixture has F9 residue fields; root scans explicitly cost ten directions.
"""
from collections import Counter
from itertools import product
from math import isqrt
import json

N, P, OMEGA, Q, SCALE = 8, 881, 767, 63, 2
M = N//2
INF, ZERO_POINT, ALL = 9, 10, 11
DEGREES = (1,3,5)
# In F9=F3[t]/(t²+t+2), code a+bt by a+3b.
ADD=[[((x%3+y%3)%3)+3*((x//3+y//3)%3) for y in range(9)] for x in range(9)]
NEG=[(3-x%3)%3+3*((3-x//3)%3) for x in range(9)]
MUL=[[(x%3*(y%3)+x//3*(y//3))%3+
      3*((x%3*(y//3)+x//3*(y%3)+2*(x//3)*(y//3))%3)
      for y in range(9)] for x in range(9)]
POW=[[1] for _ in range(9)]
for x in range(9):
    for j in range(8):
        POW[x].append(MUL[x][POW[x][-1]])
TRACE=[ADD[x][POW[x][3]] for x in range(9)]
INV=[None]+[next(y for y in range(1,9) if MUL[x][y]==1) for x in range(1,9)]
TRACE_DUAL={(TRACE[c],TRACE[MUL[c][3]]):c for c in range(9)}
assert len(TRACE_DUAL)==9 and all(v<3 for v in TRACE)
ROOTS=(3,NEG[3])
assert all(POW[z][4]==2 and POW[z][8]==1 for z in ROOTS)
WEIGHTS=tuple((2*Q*(SCALE*pow(OMEGA,i,P)%P)+P)//(2*P) for i in range(N))


def phi(a,b,d):
    return [MUL[POW[a][d-i]][POW[b][i]] for i in range(d+1)]


def coordinates(field_vector):
    return [x for t in field_vector for x in (t%3,t//3)]


def sum_field(values):
    out=0
    for v in values:
        out=ADD[out][v]
    return out


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def pair_at(x,z):
    return tuple(sum_field(MUL[d%3][POW[z][i]] for i,d in enumerate(x[s::2])) for s in (0,1))


def projective(a,b):
    return MUL[a][INV[b]] if b else (INF if a else ZERO_POINT)


def on_line(pair,t):
    return t==ALL or projective(*pair) in (t,ZERO_POINT)


def passes(x,e):
    r=dot(x,WEIGHTS)%Q
    return 2*min(r,Q-r)<=e


def rotate_eta(x):
    return (-x[-2],-x[-1])+x[:-2]


def row_basis(rows,p=3):
    basis={}
    for row in rows:
        v=list(row)
        for j in sorted(basis):
            if v[j]:
                a=v[j]
                v=[(x-a*y)%p for x,y in zip(v,basis[j],strict=True)]
        pivot=next((i for i,x in enumerate(v) if x),None)
        if pivot is not None:
            basis[pivot]=[x*pow(v[pivot],-1,p)%p for x in v]
    return basis


def nullspace(basis,cols):
    for i in range(cols):
        if i in basis:
            continue
        v=[0]*cols
        v[i]=1
        for pivot in sorted(basis,reverse=True):
            v[pivot]=(-dot(basis[pivot],v))%3
        yield v


def bitplanes(vector):
    return tuple(sum(1<<i for i,c in enumerate(vector) if c==d) for d in (1,2))


def vector_add(v,w):
    a,b=v
    c,d=w
    return (a&~(c|d))|(c&~(a|b))|(b&d), (b&~(c|d))|(d&~(a|b))|(a&c)


FEATURES={(a,b):bitplanes(coordinates([v for d in range(6) for v in phi(a,b,d)]))
          for a,b in product(range(9),repeat=2)}


class Representatives:
    def __init__(self):
        self.pivots={}
        self.pairs=[]

    def insert(self,pair,features=FEATURES):
        pos,neg=features[pair]
        while pos|neg:
            j=(pos|neg).bit_length()-1
            w=self.pivots.get(j)
            if w is None:
                self.pivots[j]=(pos,neg) if pos>>j&1 else (neg,pos)
                self.pairs.append(pair)
                return
            subtract=w[::-1] if pos>>j&1 else w
            pos,neg=vector_add((pos,neg),subtract)


def windows_at_grade(grade,z,charges,split=None,conditional=None,features=FEATURES):
    # Extending by a digit translates (a,b) by a fixed field pair. This acts
    # linearly on evaluations of all monomials through total degree five,
    # including the constant; an attained basis therefore suffices.
    start=Representatives()
    start.insert((0,0),features)
    states={(0,0,0,0):start}
    for i,w in enumerate(WEIGHTS):
        nxt={}
        for (el,er,r,check),span in states.items():
            radius=isqrt(grade-el-er)
            for v in range(-radius,radius+1):
                dl=0 if i%2 else v*v
                dr=v*v-dl
                if i==N-1 and el+er+dl+dr!=grade:
                    continue
                if split is not None and (el+dl>split or er+dr>grade-split):
                    continue
                newcheck=check
                if conditional is not None:
                    z0,s=conditional
                    increment=MUL[v%3][POW[z0][i//2]]
                    if s==INF:
                        increment=increment if i%2 else 0
                    elif i%2:
                        increment=NEG[MUL[s][increment]]
                    newcheck=ADD[check][increment]
                key=(el+dl,er+dr,(r+w*v)%Q,newcheck)
                dest=nxt.get(key)
                if dest is None:
                    dest=Representatives()
                    nxt[key]=dest
                delta=MUL[v%3][POW[z][i//2]]
                for a,b in span.pairs:
                    pair=(a,ADD[b][delta]) if i%2 else (ADD[a][delta],b)
                    dest.insert(pair,features)
                    charges['DP feature insertion attempts']+=1
        states=nxt
        charges['peak one-place DP states']=max(charges['peak one-place DP states'],len(states))
        charges['peak retained pairs in one layer']=max(charges['peak retained pairs in one layer'],
                                                        sum(len(v.pairs) for v in states.values()))
    out=[Representatives() for _ in range(grade+1)]
    for (el,er,r,check),span in states.items():
        if check==0 and el+er==grade and 2*min(r,Q-r)<=grade:
            for pair in span.pairs:
                out[el].insert(pair,features)
                charges['final feature insertion attempts']+=1
    return out


def slope_cut(pairs,charges):
    allowed=set(range(10))
    specs=[]
    for d in DEGREES:
        vectors=[phi(a,b,d) for a,b in pairs]
        span=row_basis([coordinates(v) for v in vectors])
        # Adjoin the field-generator multiples to compute the full field rank.
        extended=row_basis([coordinates([MUL[c][x] for x in v]) for c in (1,3) for v in vectors])
        forms=[tuple(TRACE_DUAL[w[i],w[i+1]] for i in range(0,len(w),2))
               for w in nullspace(span,2*(d+1))]
        roots=set(range(10))
        for co in forms:
            charges['nonzero homogeneous forms']+=1
            zeros=set()
            for s in range(10):
                payload=phi(1,0,d) if s==INF else phi(s,1,d)
                val=sum_field(MUL[x][c] for x,c in zip(payload,co,strict=True))
                charges['projective form evaluations']+=1
                if val==0:
                    zeros.add(s)
            assert len(zeros)<=d
            roots.intersection_update(zeros)
        specs.append({'d':d,'F3 rank':len(span),'F9 rank':len(extended)//2,'forms':forms,
                      'projective roots':sorted(roots)})
        assert len(extended)%2==0
        allowed.intersection_update(roots)
    if len(allowed)==10:
        return [ALL],specs
    # If all projective roots disappear, the zero pair is still possible.
    return sorted(allowed) or [ZERO_POINT],specs


def projective_set(lines):
    if lines==[ALL]:
        return set(range(10))
    return set(lines)-{ZERO_POINT}


def branches(slopes):
    if len(slopes)==10:
        return [ALL]
    return sorted(slopes) or [ZERO_POINT]


def swap_slope(z,s):
    if s in (ZERO_POINT,ALL):
        return s
    if s==0:
        return INF
    if s==INF:
        return 0
    return MUL[z][INV[s]]


def intersect_line(s,t):
    if s==ALL:
        return t
    if t==ALL or s==t:
        return s
    return ZERO_POINT


def intersect_branches(branches1,branches2):
    candidates={tuple(intersect_line(s,t) for s,t in zip(a,b,strict=True))
                for a,b in product(branches1,branches2)}
    # Keep only maximal actual field-subspace products. Two distinct lines
    # meet at the zero pair, which remains an admissible physical residue.
    def contained(a,b):
        return all(s==t or s==ZERO_POINT or t==ALL for s,t in zip(a,b,strict=True))
    return sorted(c for c in candidates
                  if not any(c!=d and contained(c,d) for d in candidates))


def linear_rows(z,s):
    if s==ALL:
        return []
    def value(a,b):
        if s==ZERO_POINT:
            return a,b
        if s==INF:
            return (b,)
        return (ADD[a][NEG[MUL[s][b]]],)
    cols=[]
    for j in range(N):
        a,b=(0,POW[z][j//2]) if j%2 else (POW[z][j//2],0)
        cols.append(coordinates(value(a,b)))
    return list(zip(*cols,strict=True))


def read_branch(el,er,lines,checks):
    basis=row_basis([r for z,t in zip(ROOTS,lines,strict=True) for r in linear_rows(z,t)])
    # Each displayed rational dimension has the same mod-3 index within P:
    # p times every integral word is native, and p is invertible mod 3.
    assert len(basis)==sum(0 if s==ALL else 4 if s==ZERO_POINT else 2 for s in lines)
    pivots=sorted(basis,reverse=True)
    free=[i for i in range(N) if i not in basis]
    checks['lattice branches']+=1
    checks['largest index exponent over 3']=max(checks['largest index exponent over 3'],len(pivots))
    word=[0]*N
    hits=[]
    def visit(k,le,re):
        if k==N:
            if le or re:
                return
            x=tuple(word)
            checks['exact-grade lattice leaves incl duplicates']+=1
            assert all(on_line(pair_at(x,z),t) for z,t in zip(ROOTS,lines,strict=True))
            if passes(x,el+er):
                checks['original prime checks incl duplicates']+=1
                if sum(v*pow(OMEGA,i,P) for i,v in enumerate(x))%P==0:
                    hits.append(x)
            return
        row=None
        if k<len(free):
            j=free[k]
        else:
            j=pivots[k-len(free)]
            row=basis[j]
        rem=re if j%2 else le
        radius=isqrt(rem)
        if row is None:
            digits=range(-radius,radius+1)
        else:
            rem3=-sum(row[i]*word[i] for i in range(N) if i!=j)%3
            digits=range(-radius+((rem3+radius)%3),radius+1,3)
        for v in digits:
            checks['lattice digit extensions']+=1
            word[j]=v
            if j%2: visit(k+1,le,re-v*v)
            else: visit(k+1,le-v*v,re)
        word[j]=0
    visit(0,el,er)
    return hits


def half_shell(e):
    rad=isqrt(e)
    return [x for x in product(range(-rad,rad+1),repeat=M) if dot(x,x)==e]


def audit(history,hits,grade,charges):
    halves=[half_shell(g) for g in range(grade+1)]
    actual=set()
    report=[]
    for (e,a),(slope_lists,specs,final,refinements) in history.items():
        details=[]
        native=set()
        counts=Counter()
        slopes=[set(),set()]
        windows=[]
        for x,y in product(halves[a],halves[e-a]):
            word=tuple(z for pair in zip(x,y,strict=True) for z in pair)
            charges['physical pairs in independent audit']+=1
            counts['whole grade']+=1
            hit=sum(v*pow(OMEGA,i,P) for i,v in enumerate(word))%P==0
            if hit:
                native.add(word)
                actual.add(word)
            if not passes(word,e):
                assert not hit
                continue
            counts['in single rounded window']+=1
            windows.append(word)
            for idx,z in enumerate(ROOTS):
                slopes[idx].add(projective(*pair_at(word,z)))
            good=[any(on_line(pair_at(word,z),t) for t in l) for z,l in zip(ROOTS,slope_lists,strict=True)]
            counts['passes first place']+=good[0]
            counts['passes both places before conditioned pass']+=all(good)
            survives=any(all(on_line(pair_at(word,z),t) for z,t in zip(ROOTS,lines,strict=True))
                         for lines in final)
            counts['passes final branch union']+=survives
            assert not hit or survives
            assert not survives or all(good)
        # Every one of the 2m rotations lies in this same rounded window for
        # each true point, although many foreign records leave it on rotation.
        local=set(windows)
        for word in local:
            w=word
            for _ in range(2*M):
                if w not in local:
                    break
                w=rotate_eta(w)
            else:
                counts['passes all eight literal rotated windows']+=1
        for word in native:
            w=word
            for _ in range(2*M):
                assert w in local and w in native
                w=rotate_eta(w)
            assert w==word
        for idx,t in enumerate(slopes):
            direct={pair_at(x,ROOTS[idx]) for x in local}
            for data in specs[idx]:
                rank=len(row_basis([coordinates(phi(*pair,data['d'])) for pair in direct]))
                assert data['F3 rank']==rank
                assert data['F9 rank']==min(data['d']+1,len(t-{ZERO_POINT}))
            details.append({'place root':ROOTS[idx],'attained projective slopes':sorted(t-{ZERO_POINT}),
                            'zero pair attained':ZERO_POINT in t,'chosen line branches':slope_lists[idx],
                            'homogeneous rank data':specs[idx]})
        for refinement in refinements:
            z0=refinement['source place']
            z1=refinement['other place']
            line=refinement['source line']
            direct={pair_at(w,z1) for w in local if on_line(pair_at(w,z0),line)}
            rr,records=slope_cut(direct,Counter())
            assert refinement['roots']==rr
            assert refinement['degree ranks']==[(d['d'],d['F3 rank'],d['F9 rank']) for d in records]
        if native:
            native_signatures=Counter(tuple(projective(*pair_at(w,z)) for z in ROOTS) for w in native)
            report.append({'grade split':[a,e-a],'physical counts':dict(counts),'native points':len(native),
                           'window words with eta-rotated partner outside':sum(rotate_eta(w) not in local for w in local),
                           'places':details,'final branch codes':final,'conditioned passes':refinements,
                           'native signatures':[(x,v) for x,v in sorted(native_signatures.items())]})
    assert hits==actual and all(dot(x,x)==grade for x in actual)
    return report


def complement_demo(left,right,line):
    # Enlarge the prefix representation by the F3 tensor products of the
    # usual payloads with (1, the four coordinates of (a,b)). Translation
    # acts linearly on each factor and hence on their tensor product.
    features={}
    for p in FEATURES:
        base=coordinates([u for d in range(6) for u in phi(*p,d)])
        marks=[1]+coordinates(p)
        features[p]=bitplanes([t*v%3 for t in marks for v in base])
    charges=Counter()
    grade=left+right
    reps=windows_at_grade(grade,ROOTS[0],charges,left,features=features)[left].pairs
    roots=[]
    for d in DEGREES:
        weighted=[]
        for a,b in reps:
            h=ADD[a][NEG[MUL[line][b]]]
            payload=coordinates(phi(a,b,d))
            for t in (h%3,h//3):
                weighted.append([t*u%3 for u in payload])
        span=row_basis(weighted)
        # In this finite fixture intersections of zero sets are tested
        # on every point of P^1(F9); the zero pair is excluded by H!=0.
        allowed=set(range(10))
        for w in nullspace(span,2*(d+1)):
            co=[TRACE_DUAL[w[k],w[k+1]] for k in range(0,len(w),2)]
            for t in list(allowed):
                payload=phi(1,0,d) if t==INF else phi(t,1,d)
                charges['complement projective form evaluations']+=1
                if sum_field(MUL[c][v] for c,v in zip(co,payload,strict=True))!=0:
                    allowed.remove(t)
        roots.append((d,len(span),allowed,span))
    trial=set.intersection(*(row[2] for row in roots))-{line}
    # Price the previously split-off equality line as well; an empty
    # complement alone would say nothing about words on that line.
    equal_hits=read_branch(left,right,(line,ALL),charges)
    complement_hits=set()
    for t in sorted(trial):
        complement_hits.update(x for x in read_branch(left,right,(t,ALL),charges)
                               if projective(*pair_at(x,ROOTS[0]))!=ZERO_POINT)
    counts=Counter()
    window=[]
    actual=set()
    for a,b in product(half_shell(left),half_shell(right)):
        w=tuple(t for pair in zip(a,b,strict=True) for t in pair)
        counts['independent grade pairs']+=1
        if passes(w,grade):
            window.append(pair_at(w,ROOTS[0]))
        if sum(v*pow(OMEGA,i,P) for i,v in enumerate(w))%P==0:
            actual.add(w)
    assert set(equal_hits)|complement_hits==actual
    comp=[p for p in window if not on_line(p,line)]
    original=slope_cut(sorted(set(window)),Counter())[1]
    constrained=slope_cut(sorted(set(comp)),Counter())[1]
    for (d,rank,allowed,span),info in zip(roots,constrained,strict=True):
        literal=[coordinates(phi(*p,d)) for p in comp]
        # Equality of spans, rather than only dimensions.
        assert len(row_basis(list(span.values())+literal))==rank==len(row_basis(literal))
        assert sorted(allowed)==info['projective roots']
    return {'split':[left,right],'excluded line':line,'window/complement count':[len(window),len(comp)],
            'degree ranks before':[(r['d'],r['F3 rank'],r['F9 rank']) for r in original],
            'degree ranks after':[(r['d'],r['F3 rank'],r['F9 rank']) for r in constrained],
            'complement slopes':sorted(trial),'equality native':len(set(equal_hits)),
            'complement native':len(complement_hits),'charges':dict(charges),'audit':dict(counts)}


def replay():
    cap=N
    charges=Counter()
    histories={}
    hits=set()
    for grade in range(1,cap+1):
        windows=[windows_at_grade(grade,z,charges) for z in ROOTS]
        charges['one-place rounded DPs']+=len(ROOTS)
        first_pass=[]
        for left in range(grade+1):
            charges['grade splits']+=1
            first_pass.append([slope_cut(w[left].pairs,charges) for w in windows])
        second_pass=[]
        for left in range(grade+1):
            choices=[]
            for j,z in enumerate(ROOTS):
                slopes=projective_set(first_pass[left][j][0])
                opposite=projective_set(first_pass[grade-left][j][0])
                # J(a+Xb)=Yb+Xa, with the same original prime check.
                choices.append(branches(slopes & {swap_slope(z,s) for s in opposite}))
            final,refinements=[],[]
            source=next((j for j in (0,1) if choices[j] not in ([ALL],[ZERO_POINT])
                         and choices[1-j]==[ALL]),None)
            if source is None:
                final=list(product(*choices))
            else:
                other=1-source
                for line in choices[source]:
                    table=windows_at_grade(grade,ROOTS[other],charges,left,(ROOTS[source],line))
                    charges['conditioned rounded DPs']+=1
                    sub,datas=slope_cut(table[left].pairs,charges)
                    refinements.append({'source place':ROOTS[source],'source line':line,
                                        'other place':ROOTS[other],'roots':sub,
                                        'degree ranks':[(d['d'],d['F3 rank'],d['F9 rank']) for d in datas]})
                    for t in sub:
                        final.append((line,t) if source==0 else (t,line))
            second_pass.append((choices,final,refinements))
        for left,(choices,prev,refinements) in enumerate(second_pass):
            swapped=[tuple(swap_slope(z,s) for z,s in zip(ROOTS,b,strict=True))
                     for b in second_pass[grade-left][1]]
            charges['transported branch pairs intersected']+=len(prev)*len(swapped)
            final=intersect_branches(prev,swapped)
            histories[grade,left]=choices,[cut[1] for cut in first_pass[left]],final,refinements
            for lines in final:
                hits.update(read_branch(left,grade-left,lines,charges))
        if hits:
            break
    assert hits
    audit_charges=Counter()
    report=audit(histories,hits,grade,audit_charges)
    return {'input':[N,P,OMEGA],'search cap':cap,'rounded row':[Q,SCALE],'coefficients':WEIGHTS,
            'charges':dict(charges),'minimum':grade,'all minimum points':len(hits),
            'sample':min(hits),'independent control':dict(audit_charges),
            'occupied splits':report,'separate complement checks':[complement_demo(2,3,1),complement_demo(4,3,8)],
            'special codes':{'infinity':INF,'joint zero':ZERO_POINT,'unrestricted':ALL}}


def integer_rows(matrix):
    return [tuple(int(matrix[i,j]) for j in range(matrix.ncols())) for i in range(matrix.nrows())]


def saturated_kernel(matrix):
    # The zero rows of U*matrix with unimodular U give the entire *integer*
    # kernel, including any points missed by clearing rational basis denominators.
    from flint import fmpz_mat
    h,u=matrix.hnf(transform=True)
    assert h==u*matrix and abs(u.det())==1
    rows=integer_rows(u)
    return fmpz_mat([r for r,test in zip(rows,integer_rows(h),strict=True) if not any(test)])


def physical_hnf(line):
    from flint import fmpz_mat
    native=[pow(OMEGA,i,P) for i in range(N)]
    rows=[native]+linear_rows(ROOTS[0],line)
    mods=[P]+[3]*(len(rows)-1)
    graph=list(zip(*rows,strict=True))
    graph.extend(tuple(-mod if i==j else 0 for j in range(len(mods))) for i,mod in enumerate(mods))
    kernel=integer_rows(saturated_kernel(fmpz_mat(graph)))
    h=fmpz_mat([x[:N] for x in kernel]).hnf()
    assert h.nrows()==N and abs(h.det())==3**(len(rows)-1)*P
    for x in integer_rows(h):
        assert all(dot(row,x)%mod==0 for row,mod in zip(rows,mods,strict=True))
    return h


def field_product(x,y):
    v=[0]*M
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            v[(i+j)%M]+=(-1 if i+j>=M else 1)*a*b
    return tuple(v)


def exterior(w,x):
    first=field_product(w[::2],x[1::2])
    second=field_product(w[1::2],x[::2])
    return tuple(a-b for a,b in zip(first,second,strict=True))


def line_ball(basis,cap):
    from fractions import Fraction
    n=len(basis)
    orth=[]
    mu=[[Fraction(0)]*n for _ in range(n)]
    lengths=[]
    for i,b in enumerate(basis):
        row=list(b)
        for j in range(i):
            c=Fraction(dot(b,orth[j]),lengths[j])
            mu[i][j]=c
            row=[x-c*y for x,y in zip(row,orth[j],strict=True)]
        orth.append(row)
        lengths.append(dot(row,row))
    stats=Counter()
    z=[0]*n
    output=[]
    def visit(k,rem):
        stats['recursive nodes']+=1
        if k<0:
            w=tuple(sum(z[j]*basis[j][i] for j in range(n)) for i in range(N))
            assert dot(w,w)==cap-rem
            if any(w):
                output.append(w)
            return
        c=sum((z[j]*mu[j][k] for j in range(k+1,n)),Fraction(0))
        v=Fraction(rem*c.denominator**2,lengths[k])
        lim=isqrt(v.numerator//v.denominator)
        lo=-((c.numerator+lim)//c.denominator)
        hi=(lim-c.numerator)//c.denominator
        for t in range(lo,hi+1):
            stats['coefficient choices']+=1
            z[k]=t
            visit(k-1,rem-(c+t)**2*lengths[k])
        z[k]=0
    visit(n-1,Fraction(cap))
    return output,dict(stats)


def lll_rows(matrix):
    reduced,transform=matrix.lll(transform=True,gram='exact',delta=0.99,eta=0.51)
    assert transform*matrix==reduced and abs(transform.det())==1
    return integer_rows(reduced)


def saturated_anchor_line(h,w):
    from flint import fmpz_mat
    axial=fmpz_mat([exterior(w,x) for x in integer_rows(h)])
    leaf=saturated_kernel(axial)*h
    assert leaf.nrows()==M and all(not any(exterior(w,x)) for x in integer_rows(leaf))
    return leaf


def audit_native_branches(expected,cap):
    # Independent exhaustive original-coordinate control used only after
    # pricing the requested branch lattices. Includes every child-grade split.
    native=[pow(OMEGA,i,P) for i in range(N)]
    found={s:set() for s in expected}
    charges=0
    halves=[half_shell(e) for e in range(cap+1)]
    for e in range(1,cap+1):
        for left in range(e+1):
            for a,b in product(halves[left],halves[e-left]):
                word=tuple(t for pair in zip(a,b,strict=True) for t in pair)
                charges+=1
                if dot(word,native)%P:
                    continue
                for s in expected:
                    if on_line(pair_at(word,ROOTS[0]),s):
                        found[s].add(word)
    assert expected==found
    return charges


def line_leaves():
    from flint import fmpz_mat
    from importlib.metadata import version
    bound=7
    source_cost=Counter()
    # Derive all first-place-only slopes anew on the prescribed child grade.
    # No lower shell, second place, native solution or anchor is consulted.
    table=windows_at_grade(bound,ROOTS[0],source_cost,4)
    lines,records=slope_cut(table[4].pairs,source_cost)
    assert lines and all(s!=ALL and s!=ZERO_POINT for s in lines)
    checked=[]
    actual_at_cap={}
    for s in lines:
        h=physical_hnf(s)
        candidates=lll_rows(h)
        w=min(candidates,key=lambda x:dot(x,x))
        qw=dot(w,w)
        assert any(w) and on_line(pair_at(w,ROOTS[0]),s)
        assert sum(w[i]*pow(OMEGA,i,P) for i in range(N))%P==0
        # For x in this same branch, d=w_even*x_odd-w_odd*x_even vanishes
        # at omega^2 mod p and at eta mod the chosen F9 place. If d!=0 then
        # 9p divides its field norm. Embeddingwise Cauchy and AGM give
        # |N(d)| <= (q(w)q(x))^(m/2)=(q(w)q(x))².
        cert=(qw*bound)**2
        assert cert<9*P
        leaf=saturated_anchor_line(h,w)
        small=lll_rows(leaf)
        minball,cost=line_ball(small,qw)
        through=[x for x in minball if dot(x,x)<=bound]
        through2,cost7=line_ball(small,bound)
        assert set(through)==set(through2)
        assert set(minball) and all(on_line(pair_at(x,ROOTS[0]),s) for x in minball)
        assert all(sum(x[i]*pow(OMEGA,i,P) for i in range(N))%P==0 for x in minball)
        counts=Counter(dot(x,x) for x in minball)
        actual_at_cap[s]=set(through)
        norms=[]
        for x in integer_rows(h):
            d=exterior(w,x)
            mult=fmpz_mat([field_product(d,tuple(int(i==j) for i in range(M))) for j in range(M)])
            norm=abs(int(mult.det()))
            assert norm%(9*P)==0
            norms.append(norm)
        checked.append({'line':s,'basis exterior norms':norms,'index in native lattice':abs(int(h.det()))//P,
                        'branch HNF':integer_rows(h),'anchor':w,'LLL row energies':[dot(x,x) for x in candidates],
                        'anchor energy':qw,'Hadamard lhs':cert,'nonzero norm floor':9*P,
                        'saturated leaf rank':leaf.nrows(),'reduced leaf rows':small,
                        'leaf Gram determinant':int((leaf*leaf.transpose()).det()),
                        'through energy seven':len(through),'leaf minimum':min(counts),
                        'grade counts through anchor':dict(counts),'cap-seven enumeration':cost7,
                        'anchor-cap enumeration':cost})
    charge=audit_native_branches(actual_at_cap,bound)
    control=lll_rows(physical_hnf(ALL))
    return {'input':[N,P,OMEGA],'python-flint version':version('python-flint'),
            'independent original nonzero ball points':charge,
            'unrestricted native LLL cheapest row':min(dot(x,x) for x in control),
            'threshold':bound,'child energy split':[4,3],'used lower places':[ROOTS[0]],
            'acquisition charges':dict(source_cost),'acquired slopes':lines,
            'trace ranks':[(r['d'],r['F3 rank'],r['F9 rank']) for r in records],
            'branch proofs':checked}


def parity_hadamard(retained,bits,charges):
    # Compute the marked parity separately at every mask. This is a literal
    # classical simulation of one preparation, including the empty case.
    length=1<<bits
    amp=[]
    expected=0
    for key in retained:
        expected^=key
    for mask in range(length):
        parity=sum((mask&key).bit_count()%2 for key in retained)%2
        amp.append((-1)**parity)
    charges['distinct parity phases audited']+=1
    charges['audited mask parities']+=length
    step=1
    while step<length:
        for base in range(0,length,2*step):
            for j in range(base,base+step):
                x,y=amp[j],amp[j+step]
                amp[j],amp[j+step]=x+y,x-y
        step*=2
    assert amp[expected]==length and sum(v*v for v in amp)==length**2
    return expected


def exact_isolation(witnesses,bits,charges):
    from fractions import Fraction
    max_weight=2*bits
    scores=2*bits*bits+1
    total=max_weight**bits*scores
    # witnesses contains the whole affordable transcript relation on this
    # threshold, obtained by pricing all ten keys before the hash is drawn.
    keys=tuple(sorted(witnesses))
    prob=Counter()
    subsets=Counter()
    for weights in product(range(1,max_weight+1),repeat=bits):
        grouped={}
        for key in keys:
            score=sum(w for i,w in enumerate(weights) if key>>i&1)
            grouped.setdefault(score,[]).append(key)
            charges['classical score evaluations']+=1
        for retained in grouped.values():
            subsets[tuple(retained)]+=1
        subsets[()]+=scores-len(grouped)
        charges['weight tuples fully audited']+=1
    assert sum(subsets.values())==total
    for retained,count in subsets.items():
        key=parity_hadamard(retained,bits,charges)
        prob['singleton draws']+=count*(len(retained)==1)
        prob['empty draws']+=count*(not retained)
        prob['multiple draws']+=count*(len(retained)>1)
        if 0<key<=10 and key in witnesses:
            word=witnesses[key]
            assert on_line(pair_at(word,ROOTS[0]),key-1)
            assert sum(v*pow(OMEGA,i,P) for i,v in enumerate(word))%P==0
            prob['verified outputs']+=count
            prob['output key '+str(key)]+=count
        else:
            prob['rejected decoded key '+str(key)]+=count
    return {'accepting transcript codes':keys,'all weight/score draws':total,
            'event counts':dict(prob),'singleton probability':str(Fraction(prob['singleton draws'],total)),
            'verified output probability':str(Fraction(prob['verified outputs'],total)),
            'outputs':{str(key):{'witness':word,'probability':str(Fraction(prob['output key '+str(key)],total))}
                       for key,word in witnesses.items()}}


def transcript_state():
    from flint import fmpz_mat
    from fractions import Fraction
    from importlib.metadata import version
    root=lll_rows(physical_hnf(ALL))
    cap=min(dot(w,w) for w in root)
    slopes=range(10)  # 9 affine readings in F9 and the infinite direction
    by_slope={}
    leaves=[]
    tree_charges=Counter()
    for s in slopes:
        h=physical_hnf(s)
        reduced=lll_rows(h)
        w=min(reduced,key=lambda x:dot(x,x))
        assert any(w) and on_line(pair_at(w,ROOTS[0]),s)
        # Four independent rotations span the scalar line. If f is off it,
        # any basis of the saturated line together with four rotations of f
        # spans a full index sublattice of h. Fischer and Hadamard give
        # det(h)^2 <= det(Gram(line))*q(f)^4.
        orbit=[]
        u=w
        for _ in range(M):
            orbit.append(u)
            u=rotate_eta(u)
        orbit_matrix=fmpz_mat(orbit)
        orbit_det=int((orbit_matrix*orbit_matrix.transpose()).det())
        leaf=saturated_anchor_line(h,w)
        det=int((leaf*leaf.transpose()).det())
        assert 0<det<=orbit_det
        lhs=det*cap**M
        rhs=int(h.det())**2
        assert lhs<rhs
        words,cost=line_ball(lll_rows(leaf),cap)
        for word in words:
            assert on_line(pair_at(word,ROOTS[0]),s)
            assert 0<dot(word,word)<=cap
            assert sum(v*pow(OMEGA,i,P) for i,v in enumerate(word))%P==0
        by_slope[s]=set(words)
        tree_charges.update(cost)
        leaves.append({'slope':s,'code':s+1,'anchor energy':dot(w,w),'anchor orbit Gram det':orbit_det,
                       'saturated Gram det':det,'volume comparison squared':[lhs,rhs],
                       'affordable physical words':len(words),'enumeration':cost})
    # Every projective reading is present, including infinity. A zero pair
    # belongs to every branch and duplicates are allowed at the transcript level.
    answers={}
    totals=Counter()
    reuse={}
    prior=Fraction(0)
    for threshold in range(1,cap+1):
        witnesses={}
        for s,words in by_slope.items():
            ok=[x for x in words if dot(x,x)<=threshold]
            if ok:
                witnesses[s+1]=min(ok,key=lambda x:(dot(x,x),x))
        signature=tuple(sorted(witnesses.items()))
        if signature not in reuse:
            reuse[signature]=exact_isolation(witnesses,4,totals)
        ans=reuse[signature]
        answers[threshold]=ans
        # The reported witness must actually pass this threshold.
        for r in ans['outputs'].values():
            assert dot(r['witness'],r['witness'])<=threshold
        prior+=Fraction(ans['verified output probability'])/cap
    occupied=min(e for e,r in answers.items() if r['accepting transcript codes'])
    # The original-coordinate audit comes strictly after all leaf prices,
    # probability computations and physical witnesses.
    original_checks=audit_native_branches(by_slope,cap)
    return {'input':[N,P,OMEGA],'python-flint version':version('python-flint'),
            'cap from native root LLL':cap,'first positive threshold':occupied,
            'named child lattices priced':len(leaves),'LLL calls including root and leaves':1+2*len(leaves),
            'leaf price totals':dict(tree_charges),'leaves':leaves,
            'score range':[0,32],'one exact parity predicate price':'Scan all ten cached named child results; test score and mask.',
            'distinct threshold relations audited':len(reuse),'parity audit charges':dict(totals),
            'thresholds':answers,'uniform threshold prior verified mass':str(prior),
            'distinct original words through cap':len(set().union(*by_slope.values())),
            'independent original nonzero ball points audited':original_checks}


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--line-leaves',action='store_true',help='redo the two first-place branches with certified line leaves')
    modes.add_argument('--transcript-state',action='store_true',help='price every slope and audit the complete-path isolation state')
    args=parser.parse_args()
    result=transcript_state() if args.transcript_state else line_leaves() if args.line_leaves else replay()
    print(json.dumps(result,indent=2))
