"""Exact joint Gram of native vanishing polynomials from bivariate digit transfers."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, isqrt, lcm
from flint import fmpq, fmpq_mat, fmpz_mat
from lifted_moment_selection import centered, carry_range, reference


def polynomials(p,js,k):
    coefficients=[1]
    for j in js:
        out=[0]*(len(coefficients)+1)
        for i,a in enumerate(coefficients):
            out[i]-=p*j*a
            out[i+1]+=a
        coefficients=out
    return [[0]*i+coefficients for i in range(k+1)]


def polynomial_value(a,x):
    out=0
    for u in reversed(a):
        out=out*x+u
    return out


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def fit(pop,gram,first):
    size=len(first)
    if not size:
        return fmpq(pop),0,[fmpq(0)]*size
    reduced,rank=fmpq_mat(gram).rref()
    pivots=[next(i for i in range(size) if reduced[j,i]) for j in range(rank)]
    if not pivots:
        return fmpq(pop),0,[fmpq(0)]*size
    block=fmpq_mat([[gram[i][j] for j in pivots] for i in pivots])
    b=fmpq_mat([[first[i]] for i in pivots])
    solution = block.solve(b)
    coefficients = [fmpq(0)]*size
    for j,idx in enumerate(pivots):
        coefficients[idx] = solution[j,0]
    return pop-(b.transpose()*solution)[0,0],rank,coefficients


class JointTransfer:
    def __init__(self,n,p,omega,e,k,gauges):
        self.n,self.p,self.e,self.k=n,p,e,k
        self.gauges=tuple(gauges)
        self.roots=[tuple(centered(g*pow(omega,i,p),p) for i in range(n)) for g in gauges]
        self.weights=tuple(range(1,n+1))
        self.score_norm=[sum(w*w for w in self.weights[i:]) for i in range(n+1)]
        self.max_degrees=[2*(isqrt(e*dot(h,h))//p)+1+k for h in self.roots]
        self.transitions=0
        self.pairs={(g,h):self.pair(g,h) for g,h in combinations_with_replacement(range(len(gauges)),2)}

    @lru_cache(None)
    def shift(self,order,value):
        return fmpz_mat([[comb(i,j)*value**(i-j) if i>=j else 0 for j in range(order+1)]
                         for i in range(order+1)])

    def pair(self,g,h):
        G,H=self.max_degrees[g],self.max_degrees[h]
        zero=fmpz_mat(G+1,H+1)
        one=fmpz_mat(G+1,H+1)
        one[0,0]=1
        a,b=self.roots[g],self.roots[h]
        @lru_cache(None)
        def dp(i,e,t):
            if t*t>e*self.score_norm[i]:
                return zero
            if i==self.n:
                return one if e==0 and t==0 else zero
            out=zero
            for x in range(-isqrt(e),isqrt(e)+1):
                re=e-x*x; rt=t-self.weights[i]*x
                if rt*rt>re*self.score_norm[i+1]:
                    continue
                out=out+self.shift(G,a[i]*x)*dp(i+1,re,rt)*self.shift(H,b[i]*x).transpose()
                self.transitions+=1
            return out
        return dp

    def data(self,t):
        carries=[list(carry_range(h,self.weights,self.e,t,self.p)) for h in self.roots]
        if any(not js for js in carries):
            return None
        features=[polynomials(self.p,js,self.k) for js in carries]
        per=self.k+1
        side=len(self.roots)*per
        gram=[[0]*side for _ in range(side)]
        first=[0]*side
        pop=None
        for (g,h),dp in self.pairs.items():
            m=dp(0,self.e,t)
            pop=int(m[0,0])
            if not pop:
                return None
            fv=features[g];fw=features[h]
            for i,a in enumerate(fv):
                if g==h:
                    first[g*per+i]=sum(x*int(m[l,0]) for l,x in enumerate(a))
                for j,b in enumerate(fw):
                    val=sum(x*y*int(m[r,s]) for r,x in enumerate(a) if x for s,y in enumerate(b) if y)
                    gram[g*per+i][h*per+j]=gram[h*per+j][g*per+i]=val
        return pop,carries,features,gram,first

    def select_prefixes(self,t,features,coefficients):
        """Propagate the globally fitted polynomial without refitting at child prefixes."""
        denominator=lcm(*(int(a.q) for a in coefficients))
        threshold=denominator**2
        per=self.k+1
        polys=[]
        for g,block in enumerate(features):
            raw=[0]*max(map(len,block))
            for i,basis in enumerate(block):
                scale=-int(denominator*coefficients[g*per+i])
                for j,a in enumerate(basis):
                    raw[j]+=scale*a
            polys.append(raw)
        calls=0

        def price(i,e,score,offsets):
            nonlocal calls
            calls+=1
            shifted=[]
            for a,h in zip(polys,offsets):
                shifted.append([sum(v*comb(k,j)*h**(k-j) for k,v in enumerate(a) if k>=j)
                                for j in range(len(a))])
            total=0
            for (g,h),dp in self.pairs.items():
                table=dp(i,e,score)
                if g==h==0:
                    total+=threshold*int(table[0,0])
                moment=sum(v*w*int(table[a,b]) for a,v in enumerate(shifted[g]) if v
                           for b,w in enumerate(shifted[h]) if w)
                total+=(1 if g==h else 2)*moment
                if g==h:
                    total+=2*denominator*sum(v*int(table[a,0]) for a,v in enumerate(shifted[g]))
            return total

        layer=[((),self.e,t,[0]*len(self.roots))]
        for i in range(self.n):
            nxt=[]
            for prefix,e,score,offsets in layer:
                for digit in range(-isqrt(e),isqrt(e)+1):
                    left=e-digit*digit
                    remaining=score-self.weights[i]*digit
                    if remaining*remaining>left*self.score_norm[i+1]:
                        continue
                    new=[v+digit*h[i] for v,h in zip(offsets,self.roots)]
                    if price(i+1,left,remaining,new)>=threshold:
                        nxt.append((prefix+(digit,),left,remaining,new))
            assert len(nxt)<=1  # called only when root upper bound is below two
            layer=nxt
        return [x for x,e,s,off in layer if e==s==0 and off[0]%self.p==0],calls

    def verify(self,t,entry):
        # This is invoked only after all target scores have been chosen by the DP.
        pop,js,features,gram,first=entry
        vals=[]; natives=[]
        for x in reference(self.n,self.e):
            if dot(x,self.weights)!=t:
                continue
            v=[dot(x,h) for h in self.roots]
            if v[0]%self.p==0:
                natives.append(x)
                assert all(y%self.p==0 for y in v)
            vals.append([polynomial_value(a,y) for pols,y in zip(features,v) for a in pols])
        assert len(vals)==pop
        assert [sum(v[i] for v in vals) for i in range(len(first))]==first
        direct=[[sum(v[i]*v[j] for v in vals) for j in range(len(first))] for i in range(len(first))]
        assert direct==gram
        return natives


def trial(n,p,omega,e,k,gauges):
    tr=JointTransfer(n,p,omega,e,k,gauges)
    selected=[]
    counts=Counter()
    per=k+1
    for t in range(-isqrt(e*tr.score_norm[0]),0):
        counts['scores']+=1
        data=tr.data(t)
        if data is None: continue
        pop,js,fs,gram,first=data
        counts['nonempty']+=1
        singles=[]
        for g in range(len(gauges)):
            idx=list(range(g*per,(g+1)*per))
            singles.append(fit(pop,[[gram[i][j] for j in idx] for i in idx],[first[j] for j in idx])[0])
        if min(singles)<1:
            continue
        bound,rank,coef=fit(pop,gram,first)
        counts['joint_fits']+=1
        if (bound<1<=min(singles)) or (1<=bound<2<=min(singles)):
            selected.append((t,data,bound,singles,rank,coef))
    print(f'n={n} p={p} e={e} k={k} gauges={tuple(gauges)} work={dict(counts)} '
          f'pair_DP_transitions={tr.transitions}; selected scores={[s[0] for s in selected]}',flush=True)
    # Extract candidates directly on all potentially occupied selected slices.
    prefix_work={}
    input_hits={}
    for t,data,bound,singles,rank,coef in selected:
        if bound>=1:
            input_hits[t],prefix_work[t]=tr.select_prefixes(t,data[2],coef)
    print(f'  Prefix queries by score={prefix_work}; physically verified={input_hits}',flush=True)
    # Independent audit only now, including every entry in the bivariate Gram.
    examples=[]
    for t,data,bound,singles,rank,coef in selected:
        native=tr.verify(t,data)
        assert len(native)<=bound and native==input_hits.get(t,[])
        examples.append((bool(native),data[0],t,data[1],bound,singles,rank,native))
    for label,criterion in [('certified empty',lambda v: v[4]<1),
                            ('occupied',lambda v: bool(v[-1]))]:
        rows=[v for v in examples if criterion(v)]
        if rows:
            _,pop,t,js,bound,singles,rank,native=max(rows,key=lambda v:v[1])
            def bracket(value,denominator=1000):
                low=int(value*denominator)
                if fmpq(low,denominator)==value:
                    return str(value)
                assert fmpq(low,denominator)<value<fmpq(low+1,denominator)
                return f'({low}/{denominator},{low+1}/{denominator})'
            print(f'  {label}: t={t}, pop={pop}, per-gauge carry counts={list(map(len,js))}, '
                  f'joint rank={rank}, joint bound={bracket(bound)}, '
                  f'least single-gauge bound={bracket(min(singles))}, native={native}',flush=True)
    print(f'  Total cached pair-DP translations after prefix verification={tr.transitions}',flush=True)
    return examples


if __name__=='__main__':
    result=trial(8,337,191,6,3,range(1,9))
    assert any(0<row[4]<1<=min(row[5]) and row[6]<row[1] for row in result)
    assert any(row[0] and 1<row[4]<2<=min(row[5]) and row[6]<row[1]-1 for row in result)
    print('PASS exact joint empty and isolated-witness certificates')
