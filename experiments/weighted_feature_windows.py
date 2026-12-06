"""Spectral certification on an affine sixty-four-site window.

A balanced tree retains greedy Vandermonde representatives per budget and true
residue. An independent left-to-right histogram audits results after discovery.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass

N = 64
WEIGHTS = tuple(i % 3 for i in range(N))
TARGET = sum(WEIGHTS) % 3  # The all-ones input vector supplies the incumbent.
SHIFT = N + 4
INCUMBENT = N + (SHIFT - N)**2
EXCESS = (INCUMBENT-N)//8


def energy(grade, reading):
    return N + 8*grade + (SHIFT-reading)**2


@dataclass
class Entry:
    word: tuple
    ways: int


def price(degree):
    work = Counter()
    exact_everywhere = True

    def vertex(lo, hi):
        nonlocal exact_everywhere
        value = defaultdict(dict)

        def offer(key, reading, word, ways):
            work['join/leaf offers'] += 1
            group = value[key]
            if reading in group:
                group[reading].ways += ways
            elif len(group) < degree+1:
                group[reading] = Entry(word, ways)
            else:
                work['skipped dependent offers'] += 1
                exact_everywhere = False

        if hi-lo == 1:
            for x in (-3,-1,1,3):
                grade = (x*x-1)//8
                if grade <= EXCESS:
                    offer((grade, WEIGHTS[lo]*x%3), x, (x,), 1)
        else:
            mid = (lo+hi)//2
            left, right = vertex(lo,mid), vertex(mid,hi)
            for (a,i), ltable in sorted(left.items()):
                for (b,j), rtable in sorted(right.items()):
                    if a+b > EXCESS:
                        continue
                    for u, lrec in ltable.items():
                        for v, rrec in rtable.items():
                            offer((a+b,(i+j)%3),u+v,lrec.word+rrec.word,lrec.ways*rrec.ways)
        work['retained witness entries'] += sum(map(len,value.values()))
        return value

    root=vertex(0,N)
    by_grade = [root[(i,TARGET)] for i in range(EXCESS+1)]
    accepted = True
    levels = {}
    for i, table in enumerate(by_grade):
        observed = {energy(i,s) for s in table}
        # If the actual S support had a further point, its row would be
        # independent whenever fewer than degree+1 different rows are present.
        exhaustive = len(table) < degree+1
        if not exhaustive and 2*len(observed) > degree:
            accepted = False
        for reading, rec in table.items():
            assert sum(x*x for x in rec.word) == N+8*i
            assert sum(rec.word) == reading
            assert sum(x*w for x,w in zip(rec.word,WEIGHTS))%3 == TARGET
            levels.setdefault(energy(i,reading),rec.word)
    return accepted, exact_everywhere, levels, by_grade, work


def audit():
    counts = {(0,0,0):1}
    work=0
    for w in WEIGHTS:
        new=Counter()
        for (grade,reading,residue), ways in counts.items():
            for x in (-3,-1,1,3):
                g=grade+(x*x-1)//8
                if g<=EXCESS:
                    new[(g,reading+x,(residue+w*x)%3)]+=ways
                    work+=1
        counts=new
    spectrum=Counter()
    for (g,s,r),ways in counts.items():
        if r==TARGET:
            spectrum[energy(g,s)] += ways
    return spectrum,work


if __name__=='__main__':
    combined=Counter()
    for degree in (2,4,8,16,32,64,128,256):
        passed, all_counts, levels, tables, work=price(degree)
        combined.update(work)
        print('degree',degree,'pass',passed,'root representatives',sum(map(len,tables)),
              'offers',work['join/leaf offers'])
        if passed:
            break
    assert passed
    actual, independent_work=audit()
    assert set(levels)==set(actual)
    if all_counts:
        hist=Counter()
        for i,table in enumerate(tables):
            for s,rec in table.items():
                hist[energy(i,s)]+=rec.ways
        assert hist==actual
    print({'incumbent':INCUMBENT,'levels':len(levels),'window population':sum(actual.values()),
           'energy/multiplicity first three':sorted(actual.items())[:3],
           'all counts retained at final degree':all_counts, **combined,
           'independent sequential histogram transitions':independent_work})


def two_detected_levels(n=64):
    # A different affine odd-cube metric has exponentially many physical levels.
    # Retain two w-readings at each attained pair (s,t). This is an independent
    # basis for rectangular features s^i t^j w^k, i,j<=2, k<=1.
    powers = [0]*4 + [1 << j for j in range(n-4)]
    cap_weight = sum(powers)
    diagonal = cap_weight*(n+2)
    penalty = 2*cap_weight

    def cost(x):
        s,t=x[0]+x[1],x[2]+x[3]
        w=sum(a*b for a,b in zip(x,powers))
        return diagonal*sum(a*a for a in x)+penalty*s*s+2*s*w+t*t

    incumbent=cost((1,)*n)
    # Complete the square; w^2/penalty <= cap_weight*Q/2.
    assert (2*diagonal-cap_weight)*(n+8) > 2*incumbent
    work=Counter()

    def records(lo,hi):
        if hi-lo==1:
            return {((x if lo<2 else 0),(x if 2<=lo<4 else 0),x*powers[lo]):(x,)
                    for x in [-1,1]}
        mid=(lo+hi)//2
        left,right=records(lo,mid),records(mid,hi)
        kept,per_group={},Counter()
        for (s,t,w),a in left.items():
            for (ss,tt,ww),b in right.items():
                rt=(s+ss,t+tt,w+ww)
                work['offers']+=1
                if rt not in kept and per_group[rt[:2]]<2:
                    kept[rt]=a+b
                    per_group[rt[:2]]+=1
        return kept

    kept=records(0,n)
    # A cardinal in s,t has separate degree two and is nonzero on just its bin.
    # Its product with G-g in that bin is affine in w. Two retained readings
    # determine that identity for every compatible w, even the unseen ones.
    groups=defaultdict(list)
    for (s,t,w),row in kept.items():
        groups[s,t].append((w,cost(row)))
    detected=sorted({rows[0][1] for rows in groups.values()
                     if len({energy for _,energy in rows})==1})
    assert detected==[n*diagonal,n*diagonal+4]
    # Independent exact separation of all remaining physical energies.
    assert min(4*penalty-4*cap_weight,(2*diagonal-cap_weight)*(n+8)//2-diagonal*n)>4
    witness=[next(x for x in kept.values() if cost(x)==g) for g in detected]
    assert [cost(x) for x in witness]==detected
    print('two-grade detector',{'cube population':2**n, 'distinct physical levels at least':2**(n-4),
          'offers':work['offers'], 'actual endpoint records':len(kept),'grades':detected,
          'exact population per detected grade':2**(n-2)})


if __name__=='__main__':
    two_detected_levels()


def integral_control():
    from flint import fmpz_mat

    width = 8
    cap = 23
    residues = (1,1,1,2,2,2,2,2)
    work = Counter()

    def basis(rows, ceiling):
        kept = []
        form = ()
        for value,word in sorted(rows):
            if value > ceiling:
                break
            work['HNF membership tests'] += 1
            trial = [list(r) for r in form] + [[1,*word]]
            new = tuple(tuple(map(int,r)) for r in fmpz_mat(trial).hnf().tolist() if any(r))
            if new != form:
                work['strict row additions'] += 1
                form = new
                kept.append((value,word))
        return kept,form

    def tree(lo,hi,tag):
        if hi-lo==1:
            rows=[(x*x,(x,)) for x in range(-4,5) if x%4==(residues[lo]*tag)%4]
        else:
            mid=(lo+hi)//2
            left,right=tree(lo,mid,tag),tree(mid,hi,tag)
            rows=[(a+b,x+y) for a,x in left for b,y in right if a+b<=cap]
        return basis(rows,cap)[0]

    proposals=[]
    for tag in range(4):
        proposals+=tree(0,width,tag)
    results={}
    for bound in (12,16,23):
        _, h = basis(proposals,bound)
        index=abs(int(fmpz_mat(h).det()))//(4**(width-1)) if len(h)==width+1 else None
        results[bound]=(len(h)-1,index)
    assert results=={12:(3,None),16:(8,2),23:(8,1)}
    print('integral flag',{'physical span dimension and relative index by cap':results,**work})


if __name__=='__main__':
    integral_control()
