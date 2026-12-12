"""Small exact Euclidean SVP distributions for H w=0 over a negacyclic ring."""
from collections import Counter
from itertools import product
from math import isqrt


def ring_tables(n,q):
    elements = list(product(range(q),repeat=n))
    labels = {v:i for i,v in enumerate(elements)}
    add,mul = [],[]
    for a in elements:
        add.append([labels[tuple((u+v)%q for u,v in zip(a,b))] for b in elements])
        row = []
        for b in elements:
            c = [0]*n
            for i,u in enumerate(a):
                for j,v in enumerate(b):
                    k = i+j
                    c[k%n] += u*v if k<n else -u*v
            row.append(labels[tuple(x%q for x in c)])
        mul.append(row)
    return elements,add,mul,labels[(1,)+(0,)*(n-1)]


def valuation(v):
    """Multiplicity of 1+T for a binary coefficient vector (n for zero)."""
    a = sum(t << i for i,t in enumerate(v))
    if not a:
        return len(v)
    k = 0
    while a.bit_count()%2==0:
        b = a
        while b:
            b >>= 1
            a ^= b
        a >>= 1
        k += 1
    return k


def setup(n,q):
    k = 3
    elements,add,mul,one = ring_tables(n,q)
    size = len(elements)
    rows = list(product(range(size),repeat=k))
    costs = [sum(min(t,q-t)**2 for t in a) for a in elements]
    words = sorted((sum(costs[i] for i in w),w) for w in rows
                   if any(w) and sum(costs[i] for i in w)<=q*q)
    # Each bit represents one possible nonzero residue word, visited in
    # increasing least physical energy. Zero contributes the coordinate shell.
    word_masks = {}
    for i,(price,w) in enumerate(words):
        word_masks[price] = word_masks.get(price,0) | (1 << i)
    masks = {}
    for row in rows:
        p,r,s = (mul[h] for h in row)
        mask = 0
        for i,(_, (x,y,z)) in enumerate(words):
            if add[add[p[x]][r[y]]][s[z]]==0:
                mask |= 1 << i
        masks[row] = mask
    classes = Counter(masks.values())
    if q==2:
        v = list(map(valuation,elements))
        tested = 0
        for i,(_,w) in enumerate(words):
            t = min(v[a] for a in w)
            accepted = sum(num for key,num in classes.items() if (key >> i)&1)
            assert accepted*2**(n-t)==len(rows)
            # For s=2 this is the actual number of ordered pairs of passing rows.
            assert accepted**2*(2**(n-t))**2==len(rows)**2
            tested += 0<t<n
        assert tested>0
    def profile(mask):
        if not mask:
            return q*q,2*k*n,True
        i = (mask & -mask).bit_length()-1
        mu = words[i][0]
        count = (mask & word_masks[mu]).bit_count()
        # For the tested alphabets a nonzero binary digit lifts to +/-1;
        # each ternary digit has one closest lift. Both costs are 1 per digit.
        lifts = count*(2**mu if q==2 else 1)
        return mu,lifts+(2*k*n if mu==q*q else 0),False
    return elements,one,rows,masks,classes,profile


def physical(n,q,H):
    """Raw integer coefficient sphere, independent of all residue word tables."""
    best,mult,standard = q*q,0,True
    def visit(w,left):
        nonlocal best,mult,standard
        if len(w)<3*n:
            for a in range(-isqrt(left),isqrt(left)+1):
                visit(w+(a,),left-a*a)
            return
        if not any(w):
            return
        mu = q*q-left
        if mu>best:
            return
        for row in H:
            h = [0]*(2*n)
            for j,coef in enumerate(row):
                for a,t in enumerate(coef):
                    for b,z in enumerate(w[n*j:n*(j+1)]):
                        h[a+b] += t*z
            if any((h[i]-h[n+i])%q for i in range(n)):
                return
        if mu<best:
            best,mult,standard = mu,0,True
        mult += 1
        standard &= sum(x!=0 for x in w)==1 and max(map(abs,w))==q
    visit((),q*q)
    return best,mult,standard


def run(n,q):
    elements,one,rows,masks,classes,profile = setup(n,q)
    size = len(elements)
    for s in (1,2):
        full,systematic = Counter(),Counter()
        if s==1:
            for m,num in classes.items():
                full[profile(m)] += num
        else:
            items = list(classes.items())
            for i,(m,a) in enumerate(items):
                full[profile(m)] += a*a
                for j in range(i):
                    v,b = items[j]
                    full[profile(m&v)] += 2*a*b
        # Uniform [-A I_s]: -A runs over every possible coefficient.
        for data in product(range(size),repeat=s*(3-s)):
            if s==1:
                key = masks[data+(one,)]
            else:
                key = masks[data[0],one,0] & masks[data[1],0,one]
            systematic[profile(key)] += 1
        for name,counts,total in [('full',full,size**(3*s)),
                                  ('systematic',systematic,size**(s*(3-s)))]:
            assert sum(counts.values())==total
            hist = Counter()
            for (mu,mult,standard),freq in counts.items():
                hist[mu] += freq
                assert not standard or (mu==q*q and mult==6*n)
            hits = counts[q*q,6*n,True]
            print(f'n={n}, Q={q}, {s}x3 {name}: {dict(sorted(hist.items()))}, '
                  f'only {6*n} coordinate minimizers {hits}/{total}')
        if n==2:
            examples = [rows[0],rows[len(rows)//2+1],rows[-1]]
            for H in product(examples,repeat=s):
                mask = masks[H[0]]
                if s==2:
                    mask &= masks[H[1]]
                physical_H = [tuple(elements[a] for a in row) for row in H]
                assert physical(n,q,physical_H)==profile(mask)


if __name__=='__main__':
    for n,q in ((2,2),(4,2),(2,3)):
        run(n,q)
