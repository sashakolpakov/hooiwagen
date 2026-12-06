"""Unknown additive jump directions from coefficient-axis moments.

Run: python3 experiments/native_jump_direction.py
Requires python-flint. No residue table or field scan is used by the selector.
Native moments, augmentation and complex character values come from an actual
coefficient-axis energy DP. Only AFTER selection, an independent enumeration
constructs a reference histogram and scans steps on these tiny fixtures.

The generic-consistent case is accepted only after a sparse-plus-constant
Fourier certificate. Consistency by itself is not a sparsity certificate.
A single primitive character plus zero augmentation is certified here by an
integer cyclotomic norm bound, requiring O(p log L) precision. This small-p
replay does not assert that deterministic precision is polynomial in log p.
Centered Prony recovery is complete when the true signed integer weights
have absolute value below p/2. The certificate prevents accepting a wrong
integer lift. Synthetic profiles may have signed coefficients; native
sources below are actual nonnegative coefficient-word counts.
"""
from functools import lru_cache
from itertools import product
from math import comb, isqrt
from time import perf_counter
from flint import acb, ctx, nmod_mat, nmod_poly


class RationalFunction:
    """Small exact fraction field for nmod_poly; every operation cancels gcds."""
    def __init__(self, n, d=None):
        p = n.modulus()
        d = nmod_poly([1], p) if d is None else d
        assert d
        if not n:
            self.n, self.d = nmod_poly([], p), nmod_poly([1], p)
            return
        g = n.gcd(d)
        n, nr = divmod(n, g); d, dr = divmod(d, g)
        assert not nr and not dr
        inverse = pow(int(d[d.degree()]), -1, p)
        self.n, self.d = n*inverse, d*inverse

    def __bool__(self): return bool(self.n)
    def __add__(self, other):
        return RationalFunction(self.n*other.d+other.n*self.d, self.d*other.d)
    def __sub__(self, other):
        return RationalFunction(self.n*other.d-other.n*self.d, self.d*other.d)
    def __mul__(self, other):
        return RationalFunction(self.n*other.n, self.d*other.d)
    def __truediv__(self, other):
        assert other
        return RationalFunction(self.n*other.d, self.d*other.n)


def determinant(matrix, p):
    """Fraction-free polynomial determinant, including pivot swaps."""
    n = len(matrix)
    if not n: return nmod_poly([1], p)
    a = [row[:] for row in matrix]
    previous, sign = nmod_poly([1], p), 1
    for j in range(n-1):
        pivot = next((i for i in range(j,n) if a[i][j]), None)
        if pivot is None: return nmod_poly([], p)
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]; sign = -sign
        value = a[j][j]
        for i in range(j+1,n):
            for h in range(j+1,n):
                numerator = value*a[i][h]-a[i][j]*a[j][h]
                a[i][h], remainder = divmod(numerator, previous)
                assert not remainder
            a[i][j] = nmod_poly([], p)
        previous = value
    return a[-1][-1]*sign


def independent_rows(matrix, p):
    """Record original row/pivot indices, so the witness is an ORIGINAL minor."""
    basis, selected, pivots = [], [], []
    for index, row in enumerate(matrix):
        vector = list(map(RationalFunction, row))
        for pivot, normalized in basis:
            factor = vector[pivot]
            if factor:
                vector = [a-factor*b for a,b in zip(vector,normalized)]
        pivot = next((j for j,value in enumerate(vector) if value), None)
        if pivot is None: continue
        divisor = vector[pivot]
        vector = [value/divisor for value in vector]
        basis.append((pivot,vector)); basis.sort(key=lambda pair:pair[0])
        selected.append(index); pivots.append(pivot)
        if len(basis) == len(row): break
    return selected, pivots



def difference_moments(s, p):
    result = []
    for j, value in enumerate(s):
        coefficients = [0]*(j+1); coefficients[0] = value
        for h in range(j+1): coefficients[j-h] -= comb(j,h)*s[h]
        result.append(nmod_poly(coefficients,p))
    return result


@lru_cache(None)
def power_sums(length, degree, p):
    """sum_{j<length} j^h mod p, without enumerating the interval."""
    sums = [length % p]
    for h in range(1,degree+1):
        value = pow(length,h+1,p)-sum(comb(h+1,i)*sums[i] for i in range(h))
        sums.append(value*pow(h+1,-1,p) % p)
    return tuple(sums)


def phase(p, x):
    return (acb(2*(x % p))/p).exp_pi_i()


class AxisSource:
    """Actual bounded coefficient axes, optional exact squared-energy selector."""
    def __init__(self,n,p,omega,axes,energy=None,shift=0,remove_zero=False):
        self.n,self.p,self.omega = n,p,omega
        self.axes = tuple((i,tuple(digits)) for i,digits in axes)
        self.energy,self.shift,self.remove_zero = energy,shift%p,remove_zero
        self.cap = sum(max(d*d for d in digits) for _,digits in self.axes) if energy is None else energy
        assert not remove_zero or (self.shift == 0 and energy in (None,0))
        assert not remove_zero or all(0 in digits for _,digits in self.axes)
        counts = {0:1}
        for _,digits in self.axes:
            new = {}
            for old,value in counts.items():
                for d in digits:
                    if old+d*d <= self.cap: new[old+d*d] = new.get(old+d*d,0)+value
            counts = new
        self.augmentation = (sum(counts.values()) if energy is None else counts.get(energy,0))-int(remove_zero)
        self.l1_bound = self.augmentation+2*int(remove_zero)

    def moments(self,degree):
        p = self.p
        row = {0:[1]+[0]*degree}
        for i,digits in self.axes:
            new = {}
            for old,values in row.items():
                for d in digits:
                    spent = old+d*d
                    if spent > self.cap: continue
                    target = new.setdefault(spent,[0]*(degree+1))
                    z = d*pow(self.omega,i,p) % p
                    powers = [pow(z,j,p) for j in range(degree+1)]
                    for j in range(degree+1):
                        target[j] = (target[j]+sum(comb(j,h)*powers[j-h]*values[h]
                                                  for h in range(j+1))) % p
            row = new
        values = [sum(v[j] for e,v in row.items() if self.energy is None or e == self.energy) % p
                  for j in range(degree+1)]
        if self.remove_zero: values[0] = (values[0]-1) % p
        return [sum(comb(j,h)*pow(-self.shift,j-h,p)*values[h] for h in range(j+1)) % p
                for j in range(degree+1)]

    def character_value(self,k):
        row = {0:acb(1)}
        for i,digits in self.axes:
            new = {}
            for old,value in row.items():
                for d in digits:
                    spent = old+d*d
                    if spent <= self.cap:
                        new[spent] = new.get(spent,acb(0))+value*phase(self.p,k*d*pow(self.omega,i,self.p))
            row = new
        total = sum((v for e,v in row.items() if self.energy is None or e == self.energy),acb(0))
        return (total-int(self.remove_zero))*phase(self.p,-k*self.shift)

    def reference(self):
        """Independent enumeration, called only after pricing."""
        out = {}
        for word in product(*(digits for _,digits in self.axes)):
            if self.energy is not None and sum(d*d for d in word) != self.energy: continue
            if self.remove_zero and not any(word): continue
            value = (sum(d*pow(self.omega,i,self.p) for (i,_),d in zip(self.axes,word))-self.shift) % self.p
            out[value] = out.get(value,0)+1
        return out


class SegmentSource:
    """Constant pieces along a supplied arithmetic traversal; no histogram."""
    def __init__(self,p,start,step,pieces,spikes=()):
        self.p,self.start,self.step = p,start,step
        self.pieces,self.spikes = tuple(pieces),tuple(spikes)
        self.augmentation = sum(length*value for length,value in pieces)+sum(value for _,value in spikes)
        self.l1_bound = sum(length*abs(value) for length,value in pieces)+sum(abs(value) for _,value in spikes)

    def moments(self,degree):
        out,offset,p = [0]*(degree+1),0,self.p
        for length,value in self.pieces:
            start = self.start+offset*self.step
            sums = power_sums(length,degree,p)
            for j in range(degree+1):
                out[j] += value*sum(comb(j,h)*pow(start,j-h,p)*pow(self.step,h,p)*sums[h]
                                    for h in range(j+1))
            offset += length
        for x,value in self.spikes:
            for j in range(degree+1): out[j] += value*pow(x,j,p)
        return [v % p for v in out]

    def character_value(self,k):
        out,offset = acb(0),0
        for length,value in self.pieces:
            first = phase(self.p,k*(self.start+offset*self.step))
            ratio = phase(self.p,k*self.step)
            geometric = acb(length) if k*self.step % self.p == 0 else (1-ratio**length)/(1-ratio)
            out += value*first*geometric
            offset += length
        return out+sum((value*phase(self.p,k*x) for x,value in self.spikes),acb(0))

    def reference(self):
        out,offset = {},0
        for length,value in self.pieces:
            for j in range(length):
                x = (self.start+(offset+j)*self.step) % self.p
                out[x] = out.get(x,0)+value
            offset += length
        for x,value in self.spikes: out[x] = out.get(x,0)+value
        return {x:value for x,value in out.items() if value}


class LinearGuard:
    """All low moments vanish, but no nonzero step has few jumps."""
    def __init__(self,p):
        self.p=p; self.augmentation=self.l1_bound=p*(p-1)//2
    def moments(self,degree):
        assert degree+1 < self.p-1
        return [0]*(degree+1)
    def character_value(self,k):
        return acb(self.augmentation) if k % self.p == 0 else self.p/(phase(self.p,k)-1)
    def reference(self): return {x:x for x in range(1,self.p)}


def prony(sequence,p,cap):
    """Monic recurrences, distinct finite-field roots, and centered signed weights."""
    for rank in range(cap+1):
        if not rank:
            if not any(sequence): yield {}
            continue
        hankel=nmod_mat([[sequence[i+j] for j in range(rank)] for i in range(rank)],p)
        if not hankel.det(): continue
        solution=hankel.solve(nmod_mat([[-sequence[rank+i] % p] for i in range(rank)],p))
        polynomial=nmod_poly([int(solution[i,0]) for i in range(rank)]+[1],p)
        roots=[int(x) for x,multiplicity in polynomial.roots() if multiplicity == 1]
        if len(roots) != rank: continue
        vand=nmod_mat([[pow(x,j,p) for x in roots] for j in range(rank)],p)
        weights=vand.solve(nmod_mat([[x] for x in sequence[:rank]],p))
        result={x:(int(weights[i,0])+p//2)%p-p//2 for i,x in enumerate(roots)}
        if all(sum(value*pow(x,j,p) for x,value in result.items())%p == target
               for j,target in enumerate(sequence)):
            yield {x:value for x,value in result.items() if value}


def norm_certificate(source,atoms,step=None,constant=None):
    """Certify an INTEGER identity at one primitive pth root plus augmentation."""
    p=source.p
    if step is not None:
        if sum(atoms.values()): return False
        bound=2*source.l1_bound+sum(map(abs,atoms.values()))
    else:
        assert constant is not None
        if source.augmentation != p*constant+sum(atoms.values()): return False
        bound=source.l1_bound+p*abs(constant)+sum(map(abs,atoms.values()))
    bound=max(2,bound)
    old_precision=ctx.prec
    ctx.prec=48+(p+2)*bound.bit_length()
    try:
        value=source.character_value(1)
        if step is not None: value *= 1-phase(p,step)
        # The constant profile vanishes at every primitive character.
        value -= sum((weight*phase(p,x) for x,weight in atoms.items()),acb(0))
        return bool((abs(value)*bound**(p-2)).upper() < 1)
    finally:
        ctx.prec=old_precision


def integrate_zero(augmentation,jumps,step,p):
    """D(x)=c(x)-c(x-step); index 0 by p, not by 0."""
    inverse=pow(step,-1,p)
    numerator=augmentation+sum(((x*inverse-1)%p+1)*value for x,value in jumps.items())
    assert numerator % p == 0
    return numerator//p


def price(source,k):
    p=source.p
    assert p > 4*k+1
    sequence=source.moments(4*k)
    moments=difference_moments(sequence,p)
    augmented=[[moments[j+h] for h in range(k+1)] for j in range(3*k+1)]
    rows,columns=independent_rows(augmented,p)
    if k not in columns:
        for residual in prony(sequence,p,k//2):
            mass=source.augmentation-sum(residual.values())
            if mass % p: continue
            constant=mass//p
            if norm_certificate(source,residual,constant=constant):
                return dict(branch='near-constant',count=constant+residual.get(0,0),
                            residual=residual,constant=constant,rank=len(columns))
        return dict(branch='generic-consistent/unresolved',count=None,rank=len(columns))
    minor=determinant([[augmented[i][j] for j in columns] for i in rows],p)
    assert minor
    candidates=sorted(int(y) for y,_ in minor.roots() if y)
    certified=[]
    for step in candidates:
        sample=[int(moment(step)) for moment in moments]
        for atoms in prony(sample,p,k):
            if norm_certificate(source,atoms,step=step):
                count=integrate_zero(source.augmentation,atoms,step,p)
                certified.append((step,atoms,count));break
    if not certified:
        return dict(branch='minor/unresolved',count=None,degree=minor.degree(),candidates=len(candidates))
    assert len({count for _,_,count in certified}) == 1
    return dict(branch='minor',count=certified[0][2],certified=certified,
                degree=minor.degree(),candidates=len(candidates))


def reference_jumps(histogram,step,p):
    keys=set(histogram).union((x+step)%p for x in histogram)
    return {x:histogram.get(x,0)-histogram.get((x-step)%p,0) for x in keys
            if histogram.get(x,0) != histogram.get((x-step)%p,0)}


def replay(name,source,k,expected_steps=()):
    started=perf_counter(); result=price(source,k)
    print(f'{name}: {result["branch"]}, c(0)={result["count"]}, '
          f'degree/candidates={result.get("degree")}/{result.get("candidates")}, '
          f'seconds={perf_counter()-started:.3f}')
    # This is the first construction of a histogram in this replay.
    histogram=source.reference()
    assert sum(histogram.values()) == source.augmentation
    if result['count'] is not None: assert result['count'] == histogram.get(0,0)
    if result['branch'] == 'minor':
        true=[step for step in range(1,source.p) if len(reference_jumps(histogram,step,source.p)) <= k]
        assert [step for step,_,_ in result['certified']] == true
        assert set(expected_steps) <= set(true)
        for step,atoms,_ in result['certified']:
            assert atoms == reference_jumps(histogram,step,source.p)
        print(f'  PASS independently: {len(true)} true directions, exact signed jumps and integral zero count')
    elif result['branch'] == 'near-constant':
        constant=result['constant']
        residual={x:histogram.get(x,0)-constant for x in range(source.p)
                  if histogram.get(x,0) != constant}
        assert residual == result['residual']
        print(f'  PASS independently: background={constant}, residual sites={len(residual)}')
    else:
        assert not any(len(reference_jumps(histogram,step,source.p)) <= k
                       for step in range(1,source.p))
        print('  PASS guard: consistent low moments did not authorize a false jump or count')
    return result


def run():
    p=257
    replay('dense unknown-step rectangle',SegmentSource(p,19,73,((80,1),)),2,(73,184))
    replay('rank-drop true directions',SegmentSource(p,19,73,((80,1),)),4,(73,111,146,184))
    replay('four constant pieces',SegmentSource(p,31,73,((57,1),(61,3),(79,-2),(60,0))),4,(73,184))
    near=SegmentSource(p,0,1,((p,11),),((9,3),(201,-5)))
    near_answer=replay('near constant',near,4)
    assert not norm_certificate(near,near_answer['residual'],constant=near_answer['constant']+1)
    replay('generic-consistent guard',LinearGuard(p),4)
    n,omega=16,136
    assert pow(omega,n,p)==p-1
    axes=((0,range(-3,4)),(1,range(-1,2)))
    box=AxisSource(n,p,omega,axes)
    box_answer=replay('native first-two-axis box',box,6,(1,256))
    step,atoms,_=box_answer['certified'][0]
    bad=dict(atoms); sites=sorted(bad)
    bad[sites[0]]+=p; bad[sites[-1]]-=p
    assert sum(bad.values()) == 0
    assert not norm_certificate(box,bad,step=step)
    replay('native affine target box',AxisSource(n,p,omega,axes,shift=1+omega),6,(1,256))
    replay('native box excluding zero',AxisSource(n,p,omega,axes,remove_zero=True),8,(1,256))
    # A supplied sparse axis mask tests a positive NONZERO native shell count.
    # The replay does not claim to discover a covering mask on general inputs.
    mask=((0,(-1,0,1)),(1,(-1,0,1)),(9,(-1,0,1)))
    answer=replay('native supplied-mask exact energy three',AxisSource(n,p,omega,mask,energy=3),14)
    assert answer['count'] == 2
    print('PASS all blind counts, wrong lift and wrong augmentation rejection; no histogram before pricing')


if __name__ == '__main__':
    run()
