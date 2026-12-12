"""Independent arithmetic checks for the neighbor norm-integrality lemma."""
import json
from random import Random


def check():
    rng = Random(20261206)
    panel = [(2,5),(2,13),(2,17),(4,17),(4,41),(8,17),(8,97),
             (16,97),(16,193),(32,193),(32,257),(64,257)]
    rows = []
    for n, p in panel:
        r = 94 if (n,p)==(32,193) else next(
            r for r in range(2,p) if pow(r,n,p)==p-1)
        invn = pow(n,-1,p)
        v = [invn*pow(r,j,p)%p for j in range(n)]
        f = (pow(r,n,p*p)+1)//p
        rho = (r-p*f*pow(n*pow(r,n-1,p),-1,p))%(p*p)
        assert pow(rho,n,p*p)==p*p-1
        ev = sum(a*pow(rho,j,p*p) for j,a in enumerate(v))%(p*p)
        assert ev%p==0
        c = ev//p
        qv = sum(a*a for a in v)
        assert qv%p==0 and (qv//p-2*c*invn)%p==0
        for _ in range(1000):
            t = rng.randrange(1,p)
            a = [((t*x+p//2)%p)-p//2 for x in v]
            u = [rng.randrange(-3,4) for _ in range(n)]
            z = [p*y+x for x,y in zip(a,u)]
            norm = sum(x*x for x in z)
            member = sum(x*pow(rho,j,p*p) for j,x in enumerate(z))%(p*p)==0
            assert member == (norm%(p*p)==0)
            baseline = sum(x*x for x in a)
            assert baseline%p==0
            costs = [p*y*y+2*x*y for x,y in zip(a,u)]
            assert min(costs)>=0
            assert norm==p*(baseline//p+sum(costs))
        # The integral vector 1 has integer energy, but is outside P.
        zero_fiber_numerator = [p]+[0]*(n-1)
        assert sum(z*z for z in zero_fiber_numerator)==p*p
        assert sum(z*pow(rho,j,p*p) for j,z in enumerate(zero_fiber_numerator))%(p*p)!=0
        rows.append(dict(n=n,p=p,root=r,nonzero_coset_checks=1000,
                         trace_identity=True,zero_coset_exception_checked=True))
    return dict(seed=20261206,rows=rows,nonzero_coset_checks=12000,
                all_checks_passed=True,
                scope="Arithmetic identity and centered-cost checks; not an SVP solver run.")


if __name__ == "__main__":
    print(json.dumps(check(),indent=2))
