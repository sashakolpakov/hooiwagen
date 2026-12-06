"""Two-level planted physical tower with one unknown filter parameter per level.

The two child moments are multiplied before either shared parameter is chosen.
The source never enumerates the Cartesian product of the two parent catalogs.
Direct global enumeration is reserved for the independent audit. The physical
catalogs and internal reading were engineered for this fixture.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, isqrt, prod
from sympy import Poly, Rational, symbols

P=17
WEIGHTS=(1,2,4,8)
# Each leaf independently supplies a physical word. Their supports overlap.
LEAVES=(
    ((2,0,2,1),(1,0,0,1)),
    ((-1,0,0,1),(-1,-1,2,1)),
    ((0,-1,2,-1),(1,-1,0,-1)),
    ((1,0,0,-1),(1,1,2,-1)),
)
DOMAINS=((0,1),)*4+((-1,0),(0,1),(0,1))
T=17
ZERO=(0,0,(),0)  # exponents of evaluation, energy, coordinate factors, left defect-square
X=symbols("x")


def add_words(a,b):
    return tuple(x+y for x,y in zip(a,b))


def energy(y):
    return sum(x*x for x in y)


def ev(y):
    return sum(x*h for x,h in zip(y,WEIGHTS))


def poly_times(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            out[i+j]+=u*v
    return tuple(out)


def at(coeff,t):
    out=0
    for c in reversed(coeff):
        out=out*t+c
    return out


@cache
def local(s):
    out=(1,)
    for j in range(1,5):
        out=poly_times(out,(j,s))
    return poly_times(out,out)


def times_fun(a,b):
    return (a[0]+b[0],a[1]+b[1],tuple(sorted(a[2]+b[2])),a[3]+b[3])


def add_factorization(out,A,B,weight=1):
    for (a,b),m in A.items():
        for (c,d),n in B.items():
            out[times_fun(a,c),times_fun(b,d)]+=weight*m*n


def root_terms(a,k,wraps,marked=True):
    """Separable monomials for h times the product of the two root basis functions."""
    def power(j):
        out=Counter()
        for w in wraps:
            for s in range(j+1):
                for t in range(j-s+1):
                    out[(s,0,(),0),(t,0,(),0)]+=comb(j,s)*comb(j-s,t)*(-P*w)**(j-s-t)
        return out

    if not marked:
        return {key:v for key,v in power(2*k).items() if v}

    # q(L+R)-a = q(L)+q(R)-a+2 sum_i L_i R_i.
    q=Counter({(ZERO,ZERO):-a,((0,1,(),0),ZERO):1,(ZERO,(0,1,(),0)):1})
    for i in range(len(WEIGHTS)):
        node=(0,0,(i,),0)
        q[node,node]+=2
    h=Counter({(ZERO,ZERO):1, ((0,0,(),1),ZERO):-1})
    add_factorization(h,q,q,-1)
    out=Counter()
    add_factorization(out,h,power(2*k))
    out.subtract(power(2*k+2))
    return {key:value for key,value in out.items() if value}


class Contract:
    def __init__(self,domains=DOMAINS,theta=None):
        self.domains=domains
        self.theta=theta
        self.products=0
        self.nodes=[]
        for side in range(2):
            rows=[]
            i=2*side
            for ix,iy in product(domains[i],domains[i+1]):
                y=add_words(LEAVES[i][ix],LEAVES[i+1][iy])
                pairs=product(domains[4],domains[5]) if side==0 else [(0,0)]
                for digit,w in pairs:
                    defect=ev(y)-digit-P*w if side==0 else 0
                    # Left readings also distinguish the interval digit and its wrap.
                    s=y[2]+2*(digit+1)+2*(1-w) if side==0 else y[2]
                    coeff=local(s)
                    if theta is not None:
                        coeff=(at(coeff,theta),)
                    rows.append((y,ev(y),energy(y),defect*defect,coeff))
            self.nodes.append(rows)
        self.cache={}

    def moment(self,side,fun):
        key=side,fun
        if key not in self.cache:
            ep,qp,indices,dp=fun
            total=[0]*(9 if self.theta is None else 1)
            for y,label,q,cost,coeff in self.nodes[side]:
                weight=label**ep*q**qp*prod(y[i] for i in indices)*cost**dp
                for j,v in enumerate(coeff):
                    total[j]+=weight*v
            self.cache[key]=tuple(total)
        return self.cache[key]

    def entries(self,a,marked=True):
        results=[]
        for k in range(3):
            terms=root_terms(a,k,self.domains[6],marked)
            total=[0]*(17 if self.theta is None else 1)
            for (left,right),weight in terms.items():
                value=poly_times(self.moment(0,left),self.moment(1,right))
                for i,t in enumerate(value):
                    total[i]+=weight*t
                self.products+=1
            results.append(tuple(total))
        return results


def sign_sample(coeff):
    """A rational point of strict positivity, if one exists on the real line."""
    poly=Poly(sum(c*X**i for i,c in enumerate(coeff)),X)
    if poly.is_zero or poly.degree()==0:
        return Fraction(0) if poly.eval(0)>0 else None
    bits=8
    while True:
        intervals=[(Fraction(a),Fraction(b)) for (a,b),_ in poly.intervals(eps=Rational(1,1<<bits))]
        if all(a[1]<b[0] for a,b in zip(intervals,intervals[1:])):
            break
        bits*=2
    samples=[Fraction(0)] if not intervals else (
        [intervals[0][0]-1,intervals[-1][1]+1]+[(l[1]+r[0])/2 for l,r in zip(intervals,intervals[1:])])
    return next((t for t in samples if at(coeff,t)>0),None)


def root_weight(entries,t,s):
    a,b,c=(at(row,t) for row in entries)
    return a+2*b*s+c*s*s


def simplify(point, passes):
    point=Fraction(point)
    cap=1
    while cap<point.denominator:
        trial=point.limit_denominator(cap)
        if passes(trial):
            return trial
        cap*=2
    return point


def acquire(entries):
    a,b,c=entries
    detneg=tuple(x-y for x,y in zip(poly_times(b,b),poly_times(a,c)))
    for test in (a,c,detneg):
        t=sign_sample(test)
        if t is None:
            continue
        t=simplify(t,lambda x:at(test,x)>0)
        u,v,w=(at(row,t) for row in entries)
        if u>0:
            s=Fraction(0)
        elif w>0:
            s=(abs(u)+2*abs(v)+w+1)/w
        elif w<0:
            s=-v/w
        else:
            s=(1-u)/(2*v)
        assert root_weight(entries,t,s)>0
        s=simplify(s,lambda value:root_weight(entries,t,value)>0)
        return t,s
    return None


def signed(physical_domains,e,t,s):
    C=Contract(physical_domains,t)
    values=C.entries(e)
    return root_weight(values,0,s), C.products


def direct(domains,e,t,s,marked=True):
    result=0
    for i,j,k,l,d,w,wr in product(*domains):
        left=add_words(LEAVES[0][i],LEAVES[1][j])
        right=add_words(LEAVES[2][k],LEAVES[3][l])
        word=add_words(left,right)
        dl=ev(left)-d-P*w
        dr=ev(word)-P*wr
        sl=left[2]+2*(d+1)+2*(1-w)
        sr=right[2]
        lc=prod(h+t*sl for h in range(1,5))**2
        rc=prod(h+t*sr for h in range(1,5))**2
        charge=1-(energy(word)-e)**2-dl*dl-dr*dr if marked else 1
        result+=lc*rc*(1+s*dr*dr)**2*charge
    return result


def run():
    # All energies and all real parameter choices are priced before branch selection.
    C=Contract()
    # The wrap intervals cover every admissible labeled pair. The signed
    # filters still have to assign positive total price despite wrong wraps.
    left_vals=[row[1] for row in C.nodes[0]]
    right_vals=[row[1] for row in C.nodes[1]]
    assert min(left_vals)==16 and max(left_vals)==31
    assert min(left_vals)+min(right_vals)==0 and max(left_vals)+max(right_vals)==32
    solution=None
    for e in range(1,T+1):
        gram=C.entries(e)
        pair=acquire(gram)
        if pair is not None:
            solution=(e,gram,*pair)
            break
    assert solution is not None
    e,gram,t,s=solution
    score=root_weight(gram,t,s)
    assert score>0
    acquisition_products=C.products
    normalizer=root_weight(C.entries(e,marked=False),t,s)
    assert score==normalizer
    success_lower=Fraction(score,normalizer)
    assert sign_sample(gram[0]) is None  # no right-level deformation
    zero_left=[(at(row,0),) for row in gram]
    assert acquire(zero_left) is None
    domains=list(DOMAINS)
    chosen=[]
    checks=[]
    contractions=0
    for site,choices in enumerate(DOMAINS):
        kids=[]
        for value in choices:
            updated=domains.copy()
            updated[site]=(value,)
            price,work=signed(updated,e,t,s)
            kids.append((value,price))
            checks.append((updated,price))
            contractions+=work
        assert sum(v for _,v in kids)==score and score>0
        digit,score=next((v,z) for v,z in kids if z>0)
        domains[site]=(digit,)
        chosen.append(digit)
    i,j,k,l,d,w,wr=chosen
    parent=add_words(LEAVES[0][i],LEAVES[1][j])
    word=add_words(parent,add_words(LEAVES[2][k],LEAVES[3][l]))
    assert ev(parent)==d+P*w and ev(word)==P*wr and energy(word)==e
    assert ev(parent)%P and (ev(word)-ev(parent))%P
    print(f"native planted catalog: p={P}, {len(C.nodes[0])} left and {len(C.nodes[1])} "
          f"right records, energies 1..{e}, shared theta={t}, root eta={s}, "
          f"null single-level searches; acquisition pair-moment products {acquisition_products}, "
          f"normalizer {normalizer} ({C.products-acquisition_products} extra products), "
          f"pre-audit certified physical hit probability {success_lower}")
    print(f"selected leaf/interval/wrap tuple {chosen}, physical child residues "
          f"{ev(parent)%P},{(ev(word)-ev(parent))%P}, word {word}, energy {e}; "
          f"{len(checks)} prefix prices and {contractions} specialized pair-moment products")
    # Independent checks begin only after the signed search picks its physical word.
    assert direct(DOMAINS,e,t,s,marked=False)==normalizer
    assert all(direct(restriction,e,t,s)==price for restriction,price in checks)
    for u,v in [(0,0),(1,2),(Fraction(-1,3),Fraction(1,7)),(t,s)]:
        assert root_weight(gram,u,v)==direct(DOMAINS,e,u,v)
    width=isqrt(T)
    ground=min(energy(x) for x in product(range(-width,width+1),repeat=4)
               if any(x) and ev(x)%P==0 and energy(x)<=T)
    assert ground==e
    print(f"full Cartesian reference {prod(map(len,DOMAINS))} trials per direct check; "
          f"the independent original-lattice minimum is {ground}")


if __name__=="__main__":
    run()
