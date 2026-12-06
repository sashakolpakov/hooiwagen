"""Same-place scalar-orbit invariants and a native two-child moment readout."""

from collections import Counter, defaultdict
from itertools import product
from math import comb, isqrt


class LocalRing:
    """(Z/3^t)[Y]/(Y^d+cY^(d/2)-1), with c^2=-2 and c=1 mod 3."""

    def __init__(self, order, precision):
        self.order = order
        self.d = order // 4
        self.precision = precision
        self.q = 3**precision
        c, base = 1, 3
        for _ in range(1, precision):
            digit = (-(c*c + 2) // base * pow(2*c, -1, 3)) % 3
            c += base * digit
            base *= 3
        assert (c*c + 2) % self.q == 0
        self.c = c
        self.zero = (0,) * self.d
        self.one = (1,) + (0,) * (self.d-1)
        eta = (0, 1) + (0,) * (self.d-2)
        self.roots = [self.one]
        for _ in range(order-1):
            self.roots.append(self.mul(self.roots[-1], eta))
        assert self.mul(self.roots[-1], eta) == self.one
        assert len(set(self.roots)) == order

    def scale(self, a, amount):
        return tuple((x * amount) % self.q for x in a)

    def add(self, a, b):
        return tuple((x+y) % self.q for x, y in zip(a, b, strict=True))

    def mul(self, l, r):
        a = [0] * (2 * self.d-1)
        for i, x in enumerate(l):
            for j, y in enumerate(r):
                a[i+j] += x*y
        for i in range(len(a)-1, self.d-1, -1):
            a[i-self.d] += a[i]
            a[i-self.d//2] -= self.c * a[i]
        return tuple(x % self.q for x in a[:self.d])

    def power(self, z, exponent):
        result = self.one
        while exponent:
            if exponent & 1:
                result = self.mul(result, z)
            z = self.mul(z, z)
            exponent //= 2
        return result

    def unit(self, x):
        return any(y % 3 for y in x)

    def divide(self, x, y):
        assert self.unit(y)
        unit_order = (3**self.d-1) * 3**(self.d*(self.precision-1))
        return self.mul(x, self.power(y, unit_order-1))

    def sigma(self, z, a):
        return tuple(sum(z[j] * self.roots[(a*j) % self.order][i] for j in range(self.d))
                     % self.q for i in range(self.d))

    def local_word(self, digits):
        return tuple(sum(d*self.roots[j][i] for j,d in enumerate(digits)) % self.q
                     for i in range(self.d))

    def roots_of_power(self, target):
        # Only the residue field is scanned on this small fixture.
        out = []
        for prefix in product(range(3), repeat=self.d):
            v = prefix
            if not self.unit(v):
                continue
            if any((x-y) % 3 for x,y in zip(self.power(v, self.order), target, strict=True)):
                continue
            good = 1
            while good < self.precision:
                err = self.add(self.power(v, self.order), self.scale(target, -1))
                derivative = self.scale(self.power(v, self.order-1), self.order)
                v = self.add(v, self.scale(self.divide(err, derivative), -1))
                good *= 2
            assert self.power(v, self.order) == target
            out.append(v)
        return out


def invariant_catalog(order):
    group = sorted(a for a in range(order) if a % 8 in (1,3))
    relations = [((a, 9 % order), ((a+8) % order, 1)) for a in group]
    relations += [((3,), (1,1,1)), ((9 % order,), (3,3,3))]
    certificates = []
    for left, right in relations:
        weight = sum(left) % order
        assert sum(right) % order == weight
        for length in range(4):
            complement = next((c for c in product(group, repeat=length)
                               if (sum(c) + weight) % order == 0), None)
            if complement is not None:
                break
        assert complement is not None
        certificates.append((tuple(sorted(left+complement)), tuple(sorted(right+complement))))
    keys = sorted({m for pair in certificates for m in pair})
    assert all(len(m) <= 6 and sum(m) % order == 0 for m in keys)
    return group, certificates, keys


def products(ring, z, keys):
    conjugates = {i:ring.sigma(z,i) for i in {j for monomial in keys for j in monomial}}
    values = {():ring.one}

    def compute(monomial):
        if monomial not in values:
            values[monomial] = ring.mul(compute(monomial[:-1]), conjugates[monomial[-1]])
        return values[monomial]

    return {key:compute(key) for key in keys}


def exhaustive_separator():
    ring = LocalRing(16, 2)
    _, _, keys = invariant_catalog(ring.order)
    quartics = [i for i, k in enumerate(keys) if len(k) <= 4]
    full, lower = Counter(), Counter()
    for z in product(range(ring.q), repeat=ring.d):
        if ring.unit(z):
            values = products(ring,z,keys)
            key = tuple(values[k] for k in keys)
            full[key] += 1
            lower[tuple(key[i] for i in quartics)] += 1
    assert set(full.values()) == {ring.order}
    print("local order 16, precision 2:", sum(full.values()), "units,", len(keys), "features,",
          len(full), "fibers of size", ring.order, ", degree<=4 subcatalog sizes", dict(Counter(lower.values())))


def two_orbit_slopes(ring, p, omega, grade):
    # New chart u=a, v=a+b. Work across all splits at once, including empty ones.
    # At order 8, tau_(-7) is the identity.
    exponents=list(product(range(7),repeat=2))
    tables=[{} for _ in range(grade+1)]
    limit=isqrt(grade)
    for digits in product(range(-limit,limit+1),repeat=4):
        energy=sum(x*x for x in digits)
        if energy>grade:
            continue
        g=sum(v*pow(omega,2*i,p) for i,v in enumerate(digits))%p
        z=ring.local_word(digits)
        conjugate=ring.sigma(z,3)
        powers=[ring.power(z,i) for i in range(7)]
        conjugate_powers=[ring.power(conjugate,i) for i in range(7)]
        if g not in tables[energy]:
            tables[energy][g]={e:ring.zero for e in exponents}
        row=tables[energy][g]
        for j,k in exponents:
            row[j,k]=ring.add(row[j,k],ring.mul(powers[j],conjugate_powers[k]))
    moments=[ring.zero]*4
    probes=terms=0
    for el in range(grade+1):
        for g,right in tables[grade-el].items():
            left=tables[el].get(-omega*g%p)
            probes+=1
            if left is None:
                continue
            for i in range(4):
                for j,k in product(range(7-i),range(7)):
                    term=ring.mul(left[i+j,k],right[6-i-j,6-k])
                    moments[i]=ring.add(moments[i],ring.scale(term,comb(6-i,j)*comb(6,k)))
                    terms+=1
    m0,m1,m2,m3=moments

    def det(a,b,c,d):
        return ring.add(ring.mul(a,d),ring.scale(ring.mul(b,c),-1))

    discriminating=det(m0,m1,m1,m2)
    assert ring.unit(discriminating)
    s1=ring.divide(det(m0,m1,m2,m3),discriminating)
    s2=ring.divide(det(m1,m2,m2,m3),discriminating)
    slopes=set()
    for residue in product(range(3),repeat=ring.d):
        x=residue
        def evaluation(z):
            return ring.add(ring.mul(z,ring.add(z,ring.scale(s1,-1))),s2)
        if any(v%3 for v in evaluation(x)):
            continue
        precision=1
        while precision<ring.precision:
            derivative=ring.add(ring.scale(x,2),ring.scale(s1,-1))
            x=ring.add(x,ring.scale(ring.divide(evaluation(x),derivative),-1))
            precision*=2
        assert evaluation(x)==ring.zero
        slopes.add(x)
    assert len(slopes)==2
    print("single whole-grade chart: 49 child marks, 4 joined moments,",
          probes,"bin probes,",terms,"product terms, selected slopes",sorted(slopes))
    return slopes


def native_readout():
    n,p,omega=8,881,767
    cap=n
    ring=LocalRing(8,4)
    group, relations, keys = invariant_catalog(ring.order)
    third = tuple(sorted((3,3,(-7) % ring.order)))
    denominator = tuple(sorted((1,) + third))
    keys = sorted(set(keys) | {third, denominator, (1,)})
    bound=isqrt(cap)
    # Each table entry contains a count and scalar sums, never a child representative.
    tables = [defaultdict(lambda: [0, {k:ring.zero for k in keys}]) for _ in range(cap+1)]
    child_root=omega**2 % p
    examined=admitted=0
    for digits in product(range(-bound,bound+1),repeat=n//2):
        examined+=1
        energy=sum(x*x for x in digits)
        if energy>cap:
            continue
        admitted+=1
        g=sum(x*pow(child_root,j,p) for j,x in enumerate(digits))%p
        row=tables[energy][g]
        row[0]+=1
        features=products(ring,ring.local_word(digits),keys)
        for key,value in features.items():
            row[1][key]=ring.add(row[1][key],value)
    probes=0
    splits=[]
    for energy in range(1,cap+1):
        for e in range(energy+1):
            total=0
            for g, (right_count, _) in tables[energy-e].items():
                left=tables[e].get(-omega*g%p)
                probes+=1
                if left is not None:
                    total+=right_count*left[0]
            if total:
                splits.append((e,energy-e,total))
        if splits:
            break
    assert splits and all(count==ring.order for _,_,count in splits)
    selected_slopes=two_orbit_slopes(ring,p,omega,energy)
    local_pairs=set()
    moment_probes=0
    for el,er,_ in splits:
        for pivot in (0,1):
            sums={k:ring.zero for k in keys}
            numerator=ring.zero
            for g,right in tables[er].items():
                left=tables[el].get(-omega*g%p)
                moment_probes+=1
                if left is None:
                    continue
                v,u=(left,right) if pivot==0 else (right,left)
                for k in keys:
                    sums[k]=ring.add(sums[k],ring.scale(v[1][k],u[0]))
                numerator=ring.add(numerator,ring.mul(v[1][third],u[1][(1,)]))
            if not ring.unit(sums[denominator]):
                continue
            slope=ring.divide(numerator,sums[denominator])
            # Ratios cancel the (known or unknown) common orbit multiplicity.
            ratios=[ring.divide(sums[a],sums[b]) for a,b in relations]
            r1,r2=ratios[-2:]
            step=ring.mul(r2,ring.power(r1,3))
            # Catalog stores z_a z_9 / (z_(a+8) z_1), the reciprocal of the step residual.
            target=ring.one
            for a in range(1,ring.order,8):
                target=ring.mul(target,ratios[group.index(a)])
            target=ring.divide(target,ring.power(step,ring.order//8))
            for v in ring.roots_of_power(target):
                u=ring.mul(slope,v)
                local_pairs.add((v,u) if pivot==0 else (u,v))
    # The local classes have been selected. Price physical recovery and audit independently.
    needed={z for pair in local_pairs for z in pair}
    lifts={}
    for digits in product(range(-bound,bound+1),repeat=n//2):
        if sum(x*x for x in digits)<=energy:
            z=ring.local_word(digits)
            if z in needed:
                assert z not in lifts
                lifts[z]=digits
    decoded=set()
    for a,b in local_pairs:
        if a in lifts and b in lifts:
            x=tuple(v for pair in zip(lifts[a],lifts[b],strict=True) for v in pair)
            if sum(v*v for v in x)==energy and sum(v*pow(omega,i,p) for i,v in enumerate(x))%p==0:
                decoded.add(x)
    audit=set()
    for word in product(range(-bound,bound+1),repeat=n):
        q=sum(v*v for v in word)
        if 0<q<=energy and sum(v*pow(omega,i,p) for i,v in enumerate(word))%p==0:
            assert q==energy
            audit.add(word)
    assert decoded == audit and len(decoded)==16
    actual_slopes=set()
    for word in audit:
        a,b=ring.local_word(word[::2]),ring.local_word(word[1::2])
        actual_slopes.add(ring.divide(a,ring.add(a,b)))
    assert actual_slopes==selected_slopes
    print("native", (n,p,omega), "first energy",energy,"splits",splits,
          "child trials",examined,"affordable",admitted,"nonempty bins",sum(map(len,tables)))
    print("unmarked probes",probes,"moment probes",moment_probes,"moment coordinates",len(keys),
          "selected local records",len(local_pairs),"verified words",len(decoded),
          "independent audit", (2*bound+1)**n)


if __name__ == "__main__":
    exhaustive_separator()
    native_readout()
