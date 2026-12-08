"""Actual two-place reciprocal Padé + projective interpolation over F_31[i].

Run with python-flint 0.9. Rational-root extraction uses two affine charts
and local power-series lifting. The reference product enumeration is separate.
"""
from collections import Counter, defaultdict
from argparse import ArgumentParser
from itertools import combinations, product
from multiprocessing import Pool
from math import comb
from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_mat

p, n, k, d = 31, 8, 1, 4
K = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)([1, 0, 1]), var="i")
P = fq_default_poly_ctx(K)
Z, one, zero = P.gen(), P.one(), P.zero()
gamma, root = K(2), K([7, 13])
assert root**n == -K.one() and root**p == 1/root
loc = [root**j for j in range(2*n)]
assert gamma not in loc
blocks = [[0,5,6,7], [1], [2,3], [4]]
options = [tuple(j+s for j in sites for s in (0,n)) for sites in blocks]
block_of = {j: i for i, opts in enumerate(options) for j in opts}
menu = {0, 1, 9, 2, 3, 4, 12}
a = 3
assert a*a > len(menu)*(d-2*k-1)
M0, Mi = (Z + K.one()/gamma)**(2*k+1), Z**(2*k+1)
modulus = M0*Mi


def physical(word):
    """Direct homogeneous numerator and denominator after T=gamma+1/Z."""
    num, den = one, one
    for j in word:
        term = (Z*gamma+one)*loc[j]
        num, den = num*(Z+term), den*(Z-term)
    return num, den


def jets(b, degree=d):
    # k=1: exp(2 b T) through degree two at T=0, and its reciprocal jet.
    finite_arg = (Z.inverse_mod(M0) + gamma) % M0
    infinite_arg = (Z * (one+Z*gamma).inverse_mod(Mi)) % Mi
    def series(argument, moment, mod):
        x = argument * moment
        return (one + 2*x + 2*x*x) % mod
    f0 = series(finite_arg, b, M0)
    fi = ((-1)**degree) * series(infinite_arg, b**p, Mi)
    J = (f0 + M0*((fi-f0)*M0.inverse_mod(Mi) % Mi)) % modulus
    assert J % M0 == f0 and J % Mi == fi
    return J


def basis_for(J):
    base = [(modulus, zero), (J, one)]
    def pivot(v):
        return max((f.degree(), i) for i, f in enumerate(v) if not f.is_zero())
    while pivot(base[0])[1] == pivot(base[1])[1]:
        short, long = sorted(range(2), key=lambda i: pivot(base[i]))
        j = pivot(base[short])[1]
        s, t = base[short][j], base[long][j]
        step = Z**(t.degree()-s.degree()) * (t.leading_coefficient()/s.leading_coefficient())
        base[long] = tuple(x-step*y for x,y in zip(base[long],base[short]))
    assert base[0][0]*base[1][1]-base[0][1]*base[1][0] == modulus
    weights = tuple(d-pivot(v)[0] for v in base)
    assert sum(weights)==2*d-(4*k+2)
    return base, weights


def data_points(base):
    pts=[]
    for j in sorted(menu):
        for col, sign in [(1,1),(0,-1)]:
            z = 1/(sign/loc[j] - gamma)
            g,h = (row[col](z) for row in base)
            assert not (g.is_zero() and h.is_zero())
            pts.append((z,h,-g))
    return pts


def monomial(x, e, h):
    return K(comb(e,h))*x**(e-h) if e>=h else K.zero()


def interpolate(pts, weights, stats):
    wu,wv=weights
    # Use the first small shape with more columns than Hasse conditions.
    for m in range(1, 2 + (len(pts)*sum(weights))//((2*a)**2-len(pts)*sum(weights))):
        for L in range(1,2*a*m//sum(weights)+1):
            terms=[(i,j) for j in range(L+1)
                   for i in range(2*a*m-(L-j)*wu-j*wv)]
            if len(terms)>len(pts)*comb(m+1,2):
                break
        else: continue
        break
    else: raise AssertionError("no strict interpolation shape")
    mat=[]
    for z,u,v in pts:
        finite=not u.is_zero()
        y=v/u if finite else K.zero()
        for hz in range(m):
            for hy in range(m-hz):
                row=[monomial(z,i,hz)*monomial(y,j if finite else L-j,hy)
                     for i,j in terms]
                real,imag=[],[]
                for entry in row:
                    x,y0=map(int,entry.to_list())
                    real.extend([x,-y0]); imag.extend([y0,x])
                mat.extend([real,imag])
    ker,dim=nmod_mat(mat,p).nullspace()
    assert dim>=2
    coeff=[zero for _ in range(L+1)]
    for i,(v,j) in enumerate(terms):
        coeff[j] += (Z**v)*K([int(ker[2*i,0]),int(ker[2*i+1,0])])
    assert any(not f.is_zero() for f in coeff)
    stats["multiplicity"]=m
    stats["field rows"]=len(mat)//2
    stats["field columns"]=len(terms)
    return coeff


def reconstruct(series, wd, wn):
    """Reconstruct num/den from wd+wn+1 series terms with den(0)=1."""
    rows=[]
    for j in range(wn+1,len(series)):
        rows.append([series[j-i] if i<=j else K.zero() for i in range(1,wd+1)]
                    +[-series[j]])
    pivots=[]
    for col in range(wd):
        j0=next((j for j in range(len(pivots),len(rows))
                 if not rows[j][col].is_zero()),None)
        if j0 is None: continue
        i=len(pivots)
        rows[i],rows[j0]=rows[j0],rows[i]
        mult=rows[i][col]
        rows[i]=[v/mult for v in rows[i]]
        for j in range(len(rows)):
            if j==i: continue
            m=rows[j][col]
            rows[j]=[v-m*w for v,w in zip(rows[j],rows[i])]
        pivots.append(col)
    if any(not row[-1].is_zero() for row in rows[len(pivots):]): return None
    den=[K.one()] + [K.zero()]*wd
    for j,col in enumerate(pivots): den[1+col]=rows[j][-1]
    den=P(den); num=(den*P(series)).truncate(len(series))
    if num.degree()>wn: return None
    g=den.gcd(num)
    return den//g,num//g


def local_series(q, depth):
    """Lift every F_{p²} root of Q(Z,Y) one coefficient at a time."""
    if depth==0:
        yield []
        return
    val=min(next(i for i in range(f.degree()+1) if not f[i].is_zero())
            for f in q if not f.is_zero())
    q=[f.right_shift(val) for f in q]
    initials=P([f[0] for f in q])
    assert not initials.is_zero()
    for z,_multiplicity in initials.roots():
        transformed=[]
        for i in range(len(q)):
            part=zero
            for j in range(i,len(q)):
                part += q[j]*(K(comb(j,i))*z**(j-i))
            transformed.append(part.left_shift(i))
        for tail in local_series(transformed,depth-1):
            yield [z]+tail


def rational_roots(q, weights, stats):
    out=[]
    for reverse in (False,True):
        polys=q[::-1] if reverse else q
        wd,wn=weights[::-1] if reverse else weights
        for series in local_series(polys,wd+wn+1):
            stats["series"]+=1
            pair=reconstruct(series,wd,wn)
            if pair is None: continue
            den,num=pair
            if sum((f*num**j*den**(len(polys)-1-j) for j,f in enumerate(polys)),zero)!=zero:
                continue
            out.append((num,den) if reverse else (den,num))
    stats["rational root trials"]=len(out)
    return out


def decode(b):
    base,weights=basis_for(jets(b))
    pts=data_points(base)
    stats=Counter()
    if min(weights)<0:
        directions=[(one,zero) if weights[0]>=0 else (zero,one)]
    else:
        directions=rational_roots(interpolate(pts,weights,stats),weights,stats)
    recovered=set()
    for u,v in directions:
        A,B=[u*base[0][i]+v*base[1][i] for i in range(2)]
        if B.is_zero(): continue
        g=A.gcd(B); A,B=A//g,B//g
        w=[j for j,z in enumerate(loc) if B(1/(1/z-gamma)).is_zero()]
        if len(w)!=d or len({block_of[j] for j in w})!=d or len(set(w)&menu)<a:
            continue
        w=tuple(sorted(w,key=block_of.__getitem__))
        num,den=physical(w)
        if A*den==B*num and sum((loc[j] for j in w),K.zero())==b:
            recovered.add(w)
    return recovered,weights,dict(stats)


def report_field_target(coords):
    answers, weights, stats = decode(K(list(coords)))
    return tuple(coords), sorted(answers), min(weights) < 0

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--all-syndromes", action="store_true",
                        help="independently decode all 961 field elements")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    assert args.workers >= 1
    by_syndrome=defaultdict(set)
    total=0
    for word in product(*options):
        total+=1
        b=sum((loc[j] for j in word),K.zero())
        A,B=physical(word); J=jets(b)
        assert not B(K.zero()).is_zero() and not B(-1/gamma).is_zero()
        assert ((A-J*B) % M0).is_zero() and ((A-J*B) % Mi).is_zero()
        if len(set(word)&menu)>=a:
            by_syndrome[b].add(word)
    odd_count = 0
    for positions in combinations(range(n), 3):
        for signs in product((0,n), repeat=3):
            word = [j+s for j,s in zip(positions, signs)]
            b = sum((loc[j] for j in word),K.zero())
            A,B = physical(word)
            J = jets(b, degree=3)
            assert ((A-J*B) % modulus).is_zero()
            odd_count += 1
    print("odd-degree triples verifying both jets and sign", odd_count)
    positive=K([12,10])
    assert len(by_syndrome[positive])>=2
    targets=[positive,K([0,1]),K.zero()]
    for b in targets:
        answers,weights,stats=decode(b)
        assert answers==by_syndrome[b]
        print("syndrome",tuple(map(int,b.to_list())),"weights",weights,
              "words",sorted(answers),"work",stats)
    assert not by_syndrome[targets[1]] and not by_syndrome[targets[2]]
    print("physical words with both jets verified",total,"qualifying words",
          sum(map(len,by_syndrome.values())),"nonempty syndromes",
          sum(bool(v) for v in by_syndrome.values()))
    if args.all_syndromes:
        coords = list(product(range(p), repeat=2))
        with Pool(processes=args.workers) as pool:
            hist = Counter()
            forced = 0
            for xy, words, negative_weight in pool.imap_unordered(
                    report_field_target, coords, chunksize=8):
                assert set(words) == by_syndrome[K(list(xy))]
                hist[len(words)] += 1
                forced += negative_weight
        print("all", len(coords), "syndromes; exact list-size histogram",
              sorted(hist.items()), "forced-direction cases", forced)


if __name__=="__main__": main()
