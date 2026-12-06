"""Choose and audit paired native prefixes using common suffix rounding."""
from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product

from folded_anchor_windows import native_basis, energy, evaluate
from native_full_lane_join import lll_basis, matmul, transpose
from translated_prefix_shell import Projection, ball, dot, interval, physical


@dataclass
class Prefix:
    digits: tuple
    center: tuple
    perpendicular: tuple


def batch_mean(left,right,weights):
    """Compute average pair cost from the two marginals without visiting pairs."""
    def averages(records):
        means=[F(sum(col),len(records)) for col in zip(*(x.perpendicular for x in records))]
        return means, F(sum(energy(x.perpendicular) for x in records),len(records))
    a,aa=averages(left)
    b,bb=averages(right)
    result=aa+bb-2*dot(a,b)
    for j,weight in enumerate(weights):
        u=[x.center[j]%1 for x in left]
        v=sorted(x.center[j]%1 for x in right)
        partial=[F(0)]
        for y in v:
            partial.append(partial[-1]+y)
        # For u,v in [0,1), {u-v}(1-{u-v}) = |u-v|-(u-v)^2.
        sum_abs=F(0)
        for y in u:
            i=bisect_left(v,y)
            sum_abs+=y*(2*i-len(v))+partial[-1]-2*partial[i]
        sum_sq=len(v)*energy(u)+len(u)*energy(v)-2*sum(u)*sum(v)
        result+=weight*F(sum_abs-sum_sq,len(u)*len(v))
    return result


def kernel(a,b,weights):
    return (energy(tuple(x-y for x,y in zip(a.perpendicular,b.perpendicular)))
            +sum(w*((x-y)%1)*(1-(x-y)%1) for w,x,y in zip(weights,a.center,b.center)))


def independent_kernel(a,b,weights):
    return (energy(tuple(x-y for x,y in zip(a.perpendicular,b.perpendicular)))
            +sum(w*(x%1)*(1-x%1) for row in (a,b) for w,x in zip(weights,row.center)))


def choose(rows,cap):
    n=len(rows)
    gram=matmul(rows,transpose(rows))
    prefixes=[Prefix((),(0,)*n,(0,)*n)]
    chosen=None
    strict=None
    different=None
    work=Counter()
    for k in range(1,n):
        prev,current=Projection(gram,k-1),Projection(gram,k)
        out=[]
        for p in prefixes:
            lo,hi=interval(-p.center[0],(cap-energy(p.perpendicular))/prev.diagonal)
            for z in range(lo,hi+1):
                digits=p.digits+(z,)
                center=current.projection(digits)
                exterior=physical(digits+tuple(-x for x in center),rows)
                assert energy(exterior)<=cap
                out.append(Prefix(digits,center,exterior))
        prefixes=out
        weights=[energy(v) for v in rows[k:]]
        N=len(out)
        work['proper prefix records']+=N
        if N<4:
            continue
        costs=[[F(0)]*N for _ in range(N)]
        independent=[[F(0)]*N for _ in range(N)]
        for i,j in combinations(range(N),2):
            costs[i][j]=costs[j][i]=kernel(out[i],out[j],weights)
            independent[i][j]=independent[j][i]=independent_kernel(out[i],out[j],weights)
            work['shared and independent pair kernels each']+=1
        # A general supplied pair of books needs just batch_mean. This small
        # exploratory selector explicitly tries all two-record left books.
        for i,j in combinations(range(N),2):
            right=sorted((costs[i][r]+costs[j][r],r) for r in range(N) if r not in (i,j))
            work['left books']+=1
            work['conditional right scores']+=N-2
            score=(right[0][0]+right[1][0])/4
            left=[out[i],out[j]]
            other=[out[r] for _,r in right[:2]]
            if chosen is None or score<chosen[0]:
                chosen=score,k,left,other
            if score<cap and (strict is None or k==strict[1] and score<strict[0]):
                strict=score,k,left,other
            control=sum(independent[h][r] for h in (i,j) for _,r in right[:2])/4
            work['independent four-entry comparisons']+=1
            if score<cap<=control and (different is None or
                                      (score,-control)<(different[0],-different[-1])):
                different=score,k,left,other,control
        mid=N//2
        assert batch_mean(out[:mid],out[mid:],weights)==F(sum(
            costs[i][j] for i in range(mid) for j in range(mid,N)),mid*(N-mid))
    return chosen,strict,different,work


def one_dither(x,y,shared):
    def offsets(c):
        frac=c%1
        ans=Counter({-(c//1):1-frac})
        if frac:
            ans[-(c//1)-1]=frac
        return ans
    if not shared:
        result=Counter()
        for a,pa in offsets(x).items():
            for b,pb in offsets(y).items():
                result[a-b]+=pa*pb
        return result
    cuts=sorted({F(0),F(1),1-x%1,1-y%1})
    result=Counter()
    for lo,hi in zip(cuts,cuts[1:]):
        result[(y+lo)//1-(x+lo)//1]+=hi-lo
    return result


def audit_law(choice,rows,prime,root):
    expected,k,left,right=choice
    weights=[energy(row) for row in rows[k:]]
    assert batch_mean(left,right,weights)==expected
    laws={}
    for shared in (True,False):
        outputs=Counter()
        tests=0
        for a,b in product(left,right):
            diffs=tuple(x-y for x,y in zip(a.digits,b.digits))
            coordinates=[one_dither(x,y,shared) for x,y in zip(a.center,b.center)]
            for tail in product(*(c.items() for c in coordinates)):
                probability=F(1,len(left)*len(right))
                for _,mass in tail:
                    probability*=mass
                word=physical(diffs+tuple(z for z,_ in tail),rows)
                assert any(word) and evaluate(word,root,prime)==0
                outputs[word]+=probability
                tests+=1
        assert sum(outputs.values())==1
        grades=Counter()
        for word,mass in outputs.items():
            grades[energy(word)]+=mass
        mean=sum(q*mass for q,mass in grades.items())
        if shared:
            assert mean==expected
        laws[shared]=(len(outputs),tests,mean,dict(sorted(grades.items())))
    return laws


def show(label,choice,laws):
    print(label,'depth/mean/left/right',choice[1],choice[0],
          [v.digits for v in choice[2]],[v.digits for v in choice[3]])
    for shared in (True,False):
        N,tests,mean,grades=laws[shared]
        print('common' if shared else 'independent','output words / physical cost tests',N,tests,
              'mean',mean,'energy law',[(q,str(v)) for q,v in grades.items()])


if __name__=='__main__':
    n,p,omega=8,3217,279
    seed=native_basis(n,p,omega)
    rows=matmul(transpose(lll_basis(matmul(seed,transpose(seed)))),seed)
    cap=min(map(energy,rows))
    choice,strict,different,work=choose(rows,cap)
    best_laws=audit_law(choice,rows,p,omega)
    early_laws=audit_law(strict,rows,p,omega)
    contrast=audit_law(different[:4],rows,p,omega) if different else None
    # External ground audit after fixed-price book selection and preparation.
    words,nodes=ball(matmul(rows,transpose(rows)), (0,)*n,F(cap))
    mu=min(energy(physical(z,rows)) for z in words if any(z))
    print('input',n,p,omega,'cap',cap,'work',dict(work))
    show('earliest strict depth',strict,early_laws)
    show('least mean',choice,best_laws)
    if different:
        show('strict common-vs-independent mean',different[:4],contrast)
        # Four equiprobable pair indices map bijectively to four words. Each
        # common-dither suffix is deterministic on this selected rectangle.
        assert contrast[True][:2]==(4,4)
    print('independent full sphere nodes, minimum',nodes,mu,
          'initial ground mass',best_laws[True][-1].get(mu,0))
