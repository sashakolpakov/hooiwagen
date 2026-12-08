"""Check true two-word affine floors at the even-Lee parity boundary."""
from collections import defaultdict
from itertools import product

n, p, per, primitive, cs = 256, 65537, 32, 15028, (0,5,2,11)
sites = [tuple(range(c,2*n,per)) for c in cs]
for u in (7,9):
    root = pow(primitive,u,p)
    assert pow(root,n,p)==p-1
    z = [(pow(root,j,p),pow(root,3*j,p)) for j in range(2*n)]
    words = defaultdict(list)
    for w in product(*sites):
        key = tuple(sum(z[j][i] for j in w)%p for i in (0,1))
        words[key].append(w)
    double = {b:pair for b,pair in words.items() if len(pair)==2}
    admissible_b = {b for b in double if 0 not in b}
    # At h=5, a nonzero even tag of squared weight four would require x=0
    # (x has even parity), hence S(y)=0 when b is unit. Two odd moments
    # exclude signed Lee weight <=4. For a weight-two tag normalize by a
    # root to y=1 +- X^j. If j is nonzero mod per, two translates of the
    # Sidon layout overlap in <=1 slot, forcing wt(D_per(x))>=6.
    ys = [(j + sign*n)%(2*n) for j in range(per,n,per) for sign in (0,1)]
    inverses = [tuple(pow((1+z[j][i])%p,-1,p) for i in (0,1)) for j in ys]
    qs = tuple((j, h) for j in range(2*n)
               for d in range(per,n,per) for h in ((j+d)%(2*n),(j+d+n)%(2*n)))
    bad = set()
    for j,h in qs:
        x0,x1 = [(z[j][i]+z[h][i])%p for i in (0,1)]
        for v0,v1 in inverses:
            b=(x0*v0%p,x1*v1%p)
            if b in admissible_b:
                bad.add(b)
    good = sorted(admissible_b-bad)
    two_positive = []
    for b in good:
        x,y = double[b]
        for i in range(4):
            if x[i] < n and y[i] < n and x[i] != y[i]:
                two_positive.append((b,i,x,y))
                break
    print("root",u,"double",len(double),"both checks nonzero",len(admissible_b),
          "bad even-tag hits",len(bad),"good",len(good),
          "with two distinct positive positions in some block",len(two_positive))
    if two_positive:
        print("first (syndrome, payload block, word 1, word 2)",two_positive[0])
