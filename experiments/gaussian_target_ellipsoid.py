"""Search native energies using Gaussian labels from fitted rational ellipsoids.

Run with Python 3 and python-flint. The independent shell audit follows
the search and does not select its energy, score, or label.
"""
import argparse
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, lcm
from flint import fmpq, fmpq_mat as Q, fmpz_mat as Z
from joint_carry_selection import JointTransfer, dot
from lifted_moment_selection import reference
from gaussian_terminal import gaussian_target, price
from native_target_selection import _parameters


class MarkedTransfer:
    """Price all digit marks and powers of a single linear form."""
    def __init__(self, tr):
        self.tr = tr
        self.transitions = 0
        self.lift = [self.table(h, degree) for h, degree in zip(tr.roots, tr.max_degrees)]
        self.digit = [self.table(tuple(int(i == j) for i in range(tr.n)), 1)
                      for j in range(tr.n)]

    def table(self, h, degree):
        tr = self.tr
        zero = Z(tr.n+1, degree+1)
        one = Z(tr.n+1, degree+1)
        one[0, 0] = 1

        @lru_cache(None)
        def dp(i, e, t):
            if t*t > e*tr.score_norm[i]:
                return zero
            if i == tr.n:
                return one if e == 0 and t == 0 else zero
            out = zero
            for digit in range(-isqrt(e), isqrt(e)+1):
                re, rt = e-digit*digit, t-(i+1)*digit
                if rt*rt > re*tr.score_norm[i+1]:
                    continue
                sub = dp(i+1, re, rt) * tr.shift(degree, h[i]*digit).transpose()
                for j in range(degree+1):
                    sub[i+1, j] = digit*sub[0, j]
                out = out + sub
                self.transitions += 1
            return out
        return dp

    def covariance(self, t, data):
        tr = self.tr
        pop, _, features, gram, first = data
        side = len(first)
        bx = Q(tr.n+1, side)
        bb = Q(tr.n+1, tr.n+1)
        bb[0, 0] = pop
        for g, polys in enumerate(features):
            moments = self.lift[g](0, tr.e, t)
            for l, a in enumerate(polys):
                j = g*(tr.k+1)+l
                for i in range(tr.n+1):
                    bx[i, j] = sum(v*moments[i, k] for k, v in enumerate(a))
                assert bx[0, j] == first[j]
        for i, dp in enumerate(self.digit):
            moments = dp(0, tr.e, t)
            for j in range(tr.n+1):
                bb[i+1, j] = bb[j, i+1] = moments[j, 1]
        matrix = Q(gram)
        rr, rank = matrix.rref()
        piv = [next(i for i in range(side) if rr[j, i]) for j in range(rank)]
        if not piv:
            return bb, 0
        col = Q([[bx[i,j] for j in piv] for i in range(tr.n+1)])
        sub = Q([[matrix[i,j] for j in piv] for i in piv])
        return bb-col*sub.solve(col.transpose()), rank


class PrefixTest:
    """Test the exact ellipsoid projection, including singular range constraints."""
    def __init__(self, h, size):
        part = Q([[h[i,j] for j in range(size)] for i in range(size)])
        rref, rank = part.rref()
        self.piv = [next(i for i in range(size) if rref[j,i]) for j in range(rank)]
        self.dep = [j for j in range(size) if j not in self.piv]
        if rank:
            pp = Q([[part[i,j] for j in self.piv] for i in self.piv])
            self.inv = pp.inv()
            self.relations = [[sum(part[i,j]*self.inv[k,l] for k,j in enumerate(self.piv))
                               for l in range(rank)] for i in self.dep]

    def __call__(self, v):
        if not self.piv:
            return not any(v)
        x = [v[i] for i in self.piv]
        for i, row in zip(self.dep, self.relations):
            if v[i] != dot(row, x):
                return False
        return sum(x[i]*x[j]*self.inv[i,j] for i in range(len(x)) if x[i]
                   for j in range(len(x)) if x[j]) <= 1


def make_rows(mat):
    return [[mat[i,j] for j in range(mat.ncols())] for i in range(mat.nrows())]


def pivots(a):
    h, r = a.rref()
    return [next(i for i in range(a.ncols()) if h[j,i]) for j in range(r)]


def integral_row(row):
    den = lcm(*(int(v.q) for v in row))
    out = [int(v*den) for v in row]
    g = 0
    for a in out:
        g = gcd(g,a)
    return [a//g for a in out]


def range_constraints(h):
    p = pivots(h)
    if not p:
        return [[int(i==j) for j in range(h.nrows())] for i in range(h.nrows())]
    hp = Q([[h[i,j] for j in p] for i in p])
    constraints = []
    for j in range(h.nrows()):
        if j in p:
            continue
        coeff = (Q([[h[j,i] for i in p]]) * hp.inv())
        line = [fmpq(int(i==j)) for i in range(h.nrows())]
        for l,i in enumerate(p):
            line[i] -= coeff[0,l]
        constraints.append(integral_row(line))
    return constraints


def affine_image(rows, rhs, transform):
    """HNF solves all physical integer equations and transforms the FULL kernel."""
    variables = len(rows[0])
    h, unim = Z(rows).transpose().hnf(transform=True)
    resid = list(rhs)
    weights = [0]*variables
    free = []
    for i, row in enumerate(make_rows(h)):
        pivot = next((j for j, v in enumerate(row) if v), None)
        if pivot is None:
            free.append(i)
            continue
        a, rem = divmod(resid[pivot],int(row[pivot]))
        if rem:
            return None
        weights[i] = a
        resid = [x-a*int(y) for x,y in zip(resid,row)]
    if any(resid):
        return None
    physical = (Z([weights])*unim).transpose()
    origin = transform*physical
    if not free:
        return [int(origin[i,0]) for i in range(2)], []
    directions = transform * Z([[unim[i,j] for i in free] for j in range(variables)])
    basis = [list(map(int,row)) for row in make_rows(directions.transpose().hnf()) if any(row)]
    return [int(origin[i,0]) for i in range(2)],basis


def nearest(y):
    return (2*int(y.p)+int(y.q))//(2*int(y.q))


def gauss_basis(metric):
    u=Q([[1,0],[0,1]])
    while True:
        g=u.transpose()*metric*u
        if g[0,0]>g[1,1]:
            u = u*Q([[0,1],[1,0]])
            continue
        k=nearest(g[0,1]/g[0,0])
        if not k:
            return u
        u = u*Q([[1,-k],[0,1]])


def interval(c,r2):
    if r2<0:
        return range(0)
    den=int(c.q)
    radius=isqrt(int(r2.p)*den*den//int(r2.q))
    return range(-((radius-int(c.p))//den), (int(c.p)+radius)//den+1)


def capped_labels(origin, rows, center, shape, budget, cap, counts):
    """Affine image has exactly the rational span of the continuous section."""
    if budget<0:
        return []
    rank=len(rows)
    counts[f'rank{rank}']+=1
    if not rank or not budget:
        if not budget:
            val=[center[i,0] for i in range(2)]
            if any(v.q!=1 for v in val):
                return []
            if not rank:
                return [tuple(origin)] if origin==list(map(int,val)) else []
            # Exact coordinate test in the unsaturated arithmetic image.
            b=Q(rows).transpose()
            left=(b.transpose()*b).inv()*b.transpose()
            y=Q([[v] for v in val])-Q([[v] for v in origin])
            z=left*y
            return [tuple(map(int,val))] if b*z==y and all(z[i,0].q==1 for i in range(rank)) else []
        assert center==Q([[v] for v in origin]) and shape==Q(2,2)
        return [tuple(origin)]
    b=Q(rows).transpose()
    left=(b.transpose()*b).inv()*b.transpose()
    offset=Q([[z] for z in origin])
    c=left*(center-offset)
    d=left*shape*left.transpose()
    assert b*c==center-offset and b*d*b.transpose()==shape and d.det()>0
    if rank==2:
        basis=gauss_basis(d.inv())
        b=b*basis
        c=basis.inv()*c
        d=basis.inv()*d*basis.inv().transpose()
    last=rank-1
    outer=interval(c[last,0],budget*d[last,last])
    rows_visited=0
    out=[]
    for u in outer:
        rows_visited+=1
        counts['ellipse_outer_rows']+=1
        if rows_visited>2*cap+4:
            counts['outer_spills']+=1
            return None
        if rank==1:
            labels=[(u,)]
        else:
            delta=u-c[1,0]
            center0=c[0,0]+d[0,1]*delta/d[1,1]
            rad=(budget-delta*delta/d[1,1])*(d[0,0]-d[0,1]**2/d[1,1])
            labels=((v,u) for v in interval(center0,rad))
        for z in labels:
            counts['ellipse_points_tested']+=1
            if len(out)==cap:
                counts['point_spills']+=1
                return None
            y=offset+b*Q([[v] for v in z])
            out.append(tuple(int(y[i,0]) for i in range(2)))
    return out


def target_matrix(n, p, omega):
    """The terminal map is linear, so its images on unit words are its columns."""
    labels = []
    for column in range(n):
        unit = [int(i == column) for i in range(n)]
        gauge, label = gaussian_target(p, omega, unit)
        labels.append(label)
    return gauge, Q(labels).transpose()


def bounded_digit_tuples(size, energy):
    """Yield exactly the integer tuples of squared norm at most energy."""
    if size == 0:
        yield ()
        return
    radius = isqrt(energy)
    for digit in range(-radius, radius + 1):
        for suffix in bounded_digit_tuples(size - 1, energy - digit*digit):
            yield (digit, *suffix)


def select_with_pivots(tr, score, h, omega, counts):
    """Exhaust the pivot ball. Its size is at most (2*isqrt(e)+1)**len(rows).

    The ellipsoid for the digits has center c and shape A. After conditioning
    on pivot values, the shape is at most their Schur complement in A.
    Each remaining diagonal below 1/4 makes coordinate rounding unique.
    """
    mass = h[0, 0]
    center = Q([[h[i+1, 0] / mass] for i in range(tr.n)])
    shape = (1 - 1/mass) * Q([
        [h[i+1, j+1] - center[i, 0]*h[0, j+1] for j in range(tr.n)]
        for i in range(tr.n)
    ])
    remainder = Q(shape)
    rows = []
    while True:
        i = max(range(tr.n), key=lambda j: remainder[j, j])
        variance = remainder[i, i]
        if variance < fmpq(1, 4):
            break
        rows.append(i)
        column = Q([[remainder[j, i]] for j in range(tr.n)])
        remainder -= column * column.transpose() / variance
    counts["max_pivots"] = max(counts["max_pivots"], len(rows))
    if rows:
        inverse = Q([[shape[i, j] for j in rows] for i in rows]).inv()
        predictor = Q([[shape[i, j] for j in rows] for i in range(tr.n)]) * inverse

    selected = None
    tuples = inside = ordinary = 0
    for digits in bounded_digit_tuples(len(rows), tr.e):
        tuples += 1
        prediction = center
        if rows:
            delta = Q([[digit - center[i, 0]] for i, digit in zip(rows, digits)])
            if (delta.transpose() * inverse * delta)[0, 0] > 1:
                continue
            prediction = center + predictor * delta
        inside += 1
        word = tuple(nearest(prediction[i, 0]) for i in range(tr.n))
        if dot(word, word) != tr.e or dot(word, tr.weights) != score:
            continue
        ordinary += 1
        if dot(word, tr.roots[0]) % tr.p == 0 and selected is None:
            _, label = gaussian_target(tr.p, omega, word)
            selected = dict(energy=tr.e, word=word, label=label)
    counts["pivot_tuples"] += tuples
    counts["projected_pivot_tuples"] += inside
    counts["rounded_ordinary_words"] += ordinary
    if selected is not None:
        selected.update(pivots=tuple(rows), tuples=tuples, projected=inside, ordinary=ordinary)
    return selected


class Pricer:
    def __init__(self,tr,t,h,transform,k,cap,cache,counts,order):
        self.tr,self.t,self.h=tr,t,h
        self.transform,self.k,self.cap=transform,k,cap
        self.cache,self.counts=cache,counts
        self.relations=range_constraints(h)
        self.order=order
        perm=[0]+[v+1 for v in order]
        permh=Q([[h[i,j] for j in perm] for i in perm])
        self.checks=[PrefixTest(permh,i+1) for i in range(tr.n+1)]
        self.tail=[sum(tr.weights[j]**2 for j in order[i:]) for i in range(tr.n+1)]

    @lru_cache(None)
    def ordinary(self,i,e,t):
        self.counts['ordinary_suffix_states']+=1
        if self.order==tuple(range(self.tr.n)):
            return int(self.tr.pairs[0,0](i,e,t)[0,0])
        if t*t>e*self.tail[i]:
            return 0
        if i==self.tr.n:
            return int(e==t==0)
        return sum(self.ordinary(i+1,e-z*z,t-z*self.tr.weights[self.order[i]])
                   for z in range(-isqrt(e),isqrt(e)+1))

    @lru_cache(None)
    def setup(self,i):
        n=self.tr.n
        # First constraints fix the intercept, prefix and score in the real ellipsoid.
        rows=[[int(j==a) for j in range(n+1)] for a in [0,*[v+1 for v in self.order[:i]]]]
        rows.append([0,*self.tr.weights])
        m=Q(rows)
        tf=Q([[0,*row] for row in make_rows(self.transform)])
        s=m*self.h*m.transpose()
        p=pivots(s)
        if not p:
            return None
        mi=Q([rows[j] for j in p])
        inverse=(mi*self.h*mi.transpose()).inv()
        correction=self.h*mi.transpose()*inverse
        shape=tf*(self.h-correction*mi*self.h)*tf.transpose()
        return p,m*correction,inverse,tf*correction,shape

    def labels(self,prefix):
        self.counts['attempts']+=1
        i=len(prefix); n=self.tr.n
        self.counts['max_prefix']=max(self.counts['max_prefix'],i)
        setup=self.setup(i)
        if setup is None:
            return []
        p,prolong,inverse,target,shape=setup
        values=Q([[v] for v in (1,*prefix,self.t)])
        vp=Q([[values[j,0]] for j in p])
        if prolong*vp!=values:
            return []
        budget=1-(vp.transpose()*inverse*vp)[0,0]
        if budget<0:
            return []
        rows=[[int(j==a) for j in range(n)]+[0] for a in self.order[:i]]
        rhs=list(prefix)
        rows.append([*self.tr.weights,0]);rhs.append(self.t)
        for r in self.relations:
            rows.append(r[1:]+[0]);rhs.append(-r[0])
        rows.append([*self.tr.roots[0],-self.tr.p]);rhs.append(0)
        tm=Z([[*(int(x) for x in row),0] for row in make_rows(self.transform)])
        self.counts['hnf_queries']+=1
        image=affine_image(rows,rhs,tm)
        if image is None:
            return []
        return capped_labels(*image,target*vp,shape,budget,self.cap,self.counts)

    def solve(self):
        tr=self.tr
        layer=[((),tr.e,self.t)]
        widths=[]
        for i in range(tr.n+1):
            widths.append(len(layer))
            nxt=[]
            for prefix,e,t in layer:
                labels=self.labels(prefix)
                if labels is not None:
                    self.counts['completed_target_sets']+=1
                    for label in labels:
                        if label not in self.cache:
                            self.counts['terminal_prices']+=1
                            q,a,b=price(tr.n//2,self.k,label,nonzero=True)
                            word=tuple(v for pair in zip(a,b) for v in pair)
                            assert q==dot(word,word) and any(word) and dot(tr.roots[0],word)%tr.p==0
                            recovered_label = self.transform * Q([[digit] for digit in word])
                            assert tuple(int(recovered_label[i, 0]) for i in range(2)) == label
                            self.cache[label]=(q,word)
                        q,word=self.cache[label]
                        if q<=tr.e:
                            return dict(energy=q,word=word,label=label,prefix=prefix,
                                        ordinary_extensions=self.ordinary(i,e,t),
                                        labels=len(labels),widths=widths,winning_batch=tuple(labels))
                    continue
                assert i<tr.n
                for x in range(-isqrt(e),isqrt(e)+1):
                    re,rt=e-x*x,t-tr.weights[self.order[i]]*x
                    if rt*rt>re*self.tail[i+1] or not self.ordinary(i+1,re,rt):
                        continue
                    self.counts['physical_prefix_tests']+=1
                    if self.checks[i+1]((1,*prefix,x)):
                        nxt.append(((*prefix,x),re,rt))
            layer=nxt
            if not layer:
                return None
        return None



def audit_degenerate_geometry():
    # x+y=3, x=0 mod 5 maps to the line (x,3-x) in the Gaussian plane.
    projection=Z([[1,0,0],[0,1,0]])
    image=affine_image([[1,1,0],[1,0,-5]], [3,0], projection)
    center=Q([[fmpq(5,2)],[fmpq(1,2)]])
    shape=Q([[25,-25],[-25,25]])
    subset=capped_labels(*image,center,shape,fmpq(1,4),8,Counter())
    assert set(subset)=={(0,3),(5,-2)}
    assert not capped_labels(*image,center,shape,0,8,Counter())
    assert capped_labels(*image,Q([[0],[3]]),shape,0,8,Counter())==[(0,3)]
    singleton=affine_image([[1,0,0],[0,1,0],[1,1,-5]], [1,-1,0], projection)
    assert capped_labels(*singleton,Q([[1],[-1]]),Q(2,2),1,8,Counter())==[(1,-1)]
    assert affine_image([[1,0,0],[0,1,0],[1,1,-5]], [1,0,0], projection) is None
    image2=affine_image([[1,1,-3]], [1], projection)
    center2=Q([[1],[0]])
    shape2=Q([[17,3],[3,5]])
    values=capped_labels(*image2,center2,shape2,1,64,Counter())
    inverse=shape2.inv()
    control=set()
    for x in range(-7,8):
        for y in range(-7,8):
            d=Q([[x-1],[y]])
            if (x+y)%3==1 and (d.transpose()*inverse*d)[0,0]<=1:
                control.add((x,y))
    assert set(values)==control
    assert capped_labels(*image2,center2,shape2,1,1,Counter()) is None

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", metavar="N_P_OMEGA", type=int, nargs="*",
                        help="dyadic degree, split prime, and root of order twice the degree")
    parser.add_argument("--method", choices=["ellipse", "pivots"], default="ellipse",
                        help="select terminal labels or round from conditioned coordinates")
    parser.add_argument("--cap", type=int, default=8, help="ellipse label cap per prefix")
    parser.add_argument("--order", choices=["forward", "reverse", "even", "odd", "outside", "inside"],
                        default="even", help="physical prefix order for the ellipse method")
    parser.add_argument("--audit", action="store_true",
                        help="independently enumerate the smaller energy shells after selection")
    args = parser.parse_args()
    if args.cap < 1:
        parser.error("cap must be positive")
    if len(args.native) not in (0, 3):
        parser.error("supply all three native parameters together")
    fixture = (8, 337, 191)
    n, p, omega = _parameters(*(tuple(args.native) if args.native else fixture))
    k, tf = target_matrix(n, p, omega)
    seq=tuple(range(n))
    outside=tuple(v for pair in zip(seq[:n//2],seq[n//2:][::-1]) for v in pair)
    order={'forward':seq,'reverse':seq[::-1],'even':seq[::2]+seq[1::2],
           'odd':seq[1::2]+seq[::2],'outside':outside,'inside':outside[::-1]}[args.order]
    counts=Counter(); cache={}
    hit=None
    # Differences of two words in {0,...,side}^n give a nonzero native word.
    low = 0
    side = 1 << ((p.bit_length() + n - 1) // n)
    while low + 1 < side:
        middle = (low + side) // 2
        if (middle + 1)**n > p:
            side = middle
        else:
            low = middle
    for e in range(1, n*side**2+1):
        tr=JointTransfer(n,p,omega,e,2,range(1,8))
        marked=MarkedTransfer(tr)
        for t in range(-isqrt(e*tr.score_norm[0]),1):
            counts['score_trials']+=1
            data=tr.data(t)
            if data is None:
                continue
            h,rank=marked.covariance(t,data)
            counts['fits']+=1
            if h[0,0]<1:
                continue
            counts['nonexcluded_scores']+=1
            if args.method == "pivots":
                hit = select_with_pivots(tr, t, h, omega, counts)
            else:
                solver=Pricer(tr,t,h,tf,k,args.cap,cache,counts,order)
                hit=solver.solve()
                solver.setup.cache_clear()
                solver.ordinary.cache_clear()
            if hit:
                print('win',e,t,k,(int(h[0,0]*1000), int(h[0,0]*1000)+1),hit,flush=True)
                break
        counts['pair_updates']+=tr.transitions
        counts['marked_updates']+=marked.transitions
        tr.shift.cache_clear()
        if hit:
            break
    assert hit is not None
    word, label = hit["word"], hit["label"]
    assert len(word) == n and any(word) and dot(word, word) == hit["energy"] == e
    assert sum(digit*pow(omega, i, p) for i, digit in enumerate(word)) % p == 0
    assert gaussian_target(p, omega, word) == (k, label)
    if args.method == "pivots":
        # Terminal pricing also checks the label of a directly rounded winner.
        cost, a, b = price(n//2, k, label, nonzero=True)
        counts["terminal_prices"] += 1
        priced_word = tuple(v for pair in zip(a, b) for v in pair)
        assert any(priced_word) and dot(priced_word, priced_word) == cost == e
        assert dot(priced_word, tr.roots[0]) % p == 0
        assert gaussian_target(p, omega, priced_word) == (k, label)
    print('cost',dict(counts),flush=True)
    if args.method == "ellipse":
        audit_degenerate_geometry()
    if args.audit or (n, p, omega) == fixture:
        previous = 0
        for energy in range(1, e):
            for earlier_word in reference(n, energy):
                assert dot(earlier_word, tr.roots[0]) % p
                previous += 1
        assert hit['energy'] == e
        ordinary = [word for word in reference(n, e) if dot(word, tr.weights) == t]
        natives = [word for word in ordinary if dot(word, tr.roots[0]) % p == 0]
        if args.method == "pivots":
            assert word in natives
        if args.method == "ellipse" and (n, p, omega) == fixture and args.order == "even" and args.cap == 8:
            # In this replay the winning label also comes from a native continuation
            # of the prefix. A terminal price generally optimizes the entire fiber.
            prefix = hit["prefix"]
            assert hit["labels"] == 1 and hit["ordinary_extensions"] == 2
            assert any(tuple(word[j] for j in order[:len(prefix)]) == prefix
                       and gaussian_target(p, omega, word)[1] == hit["label"] for word in natives)
        print("audit", previous, len(ordinary), len(natives), "smaller shells checked")


if __name__=='__main__':
    main()
