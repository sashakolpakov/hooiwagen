"""Fixed tensor norm and determinant, subgroup intersections and local covers.

Run with python3 (SymPy >= 1.14) and PARI/GP. Smith forms are exact.
"""

from itertools import product
from math import gcd, prod
from pathlib import Path
import json
import subprocess

from sympy import Matrix, ZZ, diag, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp


def cut_states(moduli, labels, target, cut):
    """All prefix classes compatible with the two unbounded subgroups."""
    relations = diag(*moduli)
    rank = len(moduli)
    left = hermite_normal_form(relations.row_join(labels[:, :cut]))
    right = hermite_normal_form(relations.row_join(labels[:, cut:]))
    smith, row_map, col_map = smith_normal_decomp(left.row_join(-right), domain=ZZ)
    rhs = row_map * Matrix(target)
    if any(rhs[i] % smith[i, i] for i in range(rank)):
        return []
    particular = Matrix([rhs[i] // smith[i, i] for i in range(rank)] + [0] * rank)
    offset = left * (col_map * particular)[:rank, :]
    intersection = left * col_map[:rank, rank:]
    rel_coords = intersection.inv() * relations
    assert all(c.is_Integer for c in rel_coords)
    periods = hermite_normal_form(Matrix(rel_coords.tolist()))
    bounds = [int(periods[i, i]) for i in range(rank)]
    states = []
    for digit in product(*(range(bound) for bound in bounds)):
        rep = offset + intersection * Matrix(digit)
        states.append(tuple(int(x % m) for x, m in zip(rep, moduli)))
    assert len(set(states)) == len(states)
    return states


def bounded_digit(label, difference, moduli, cap):
    """Least nonnegative a with a*label=difference, if it fits the cap."""
    residue, period = 0, 1
    for coeff, goal, modulus in zip(label, difference, moduli):
        common = gcd(coeff, modulus)
        if goal % common:
            return None
        modulus //= common
        if modulus == 1:
            continue
        need = (goal // common) * pow(coeff // common, -1, modulus) % modulus
        common = gcd(period, modulus)
        if (need - residue) % common:
            return None
        reduced = modulus // common
        if reduced > 1:
            step = ((need - residue) // common) * pow(period // common, -1, reduced) % reduced
            residue += period * step
            period *= reduced
    return residue if residue <= cap else None


def allocate(moduli, charges, caps, target):
    """Return one bounded sum witness, or None, and the visited cut sizes."""
    assert len(charges) == len(caps) and len(moduli) == len(target)
    if not moduli:
        return [0] * len(caps), [1] * (len(caps) + 1)
    labels = Matrix.hstack(*(Matrix(c) for c in charges)) if charges else zeros(len(moduli), 0)
    target = tuple(x % m for x, m in zip(target, moduli))
    zero = (0,) * len(moduli)
    previous = {zero}
    backs = []
    widths = [1]
    for i, (label, cap) in enumerate(zip(charges, caps), 1):
        states = cut_states(moduli, labels, target, i)
        widths.append(len(states))
        edges = {}
        for end in states:
            for start in sorted(previous):
                difference = [y - x for y, x in zip(end, start)]
                digit = bounded_digit(label, difference, moduli, cap)
                if digit is not None:
                    edges[end] = start, digit
                    break
        backs.append(edges)
        previous = edges.keys()
        if not edges:
            return None, widths
    if target not in previous:
        return None, widths
    result = []
    for edges in reversed(backs):
        target, digit = edges[target]
        result.append(digit)
    return list(reversed(result)), widths


def group_tests():
    moduli, charges, caps = (4, 6), [(2, 1), (1, 2), (2, 3)], [1, 2, 1]
    reachable = {tuple(sum(d*c[j] for c, d in zip(charges, a)) % m
                       for j, m in enumerate(moduli))
                 for a in product(*(range(k + 1) for k in caps))}
    for target in product(*(range(m) for m in moduli)):
        witness, _ = allocate(moduli, charges, caps, target)
        assert (witness is not None) == (target in reachable)
        if witness is not None:
            assert all(0 <= a <= c for a, c in zip(witness, caps))
            assert all(sum(a*c[i] for a, c in zip(witness, charges)) % m == target[i]
                       for i, m in enumerate(moduli))
    rank = 8
    labels = [tuple(int(i == j) for j in range(rank)) for i in range(rank) for _ in range(2)]
    witness, widths = allocate([17] * rank, labels, [1] * len(labels), [1] * rank)
    assert all(sum(witness[i:i+2]) == 1 for i in range(0, len(witness), 2))
    assert widths == [1, 17] * rank + [1]
    print(f"finite_groups exhaustive_targets={prod(moduli)} reachable={len(reachable)} "
          f"independent_pairs={rank} group_order={17**rank} box={4**rank} max_cut={max(widths)}")


GP_SETUP = r"""
check(ok,msg)=if(!ok,error(msg));
bn=bnfinit(y^32+1,1); z=Mod(y,y^32+1); root2=z^2; u=z-1/z; thh=z+1/z; s=root2+1/root2;
barof(f)=subst(lift(f),y,1/z);
sig(f)=subst(lift(f),y,-z);
primeat(a)=idealhnf(bn,193,y-a);
old=idealdiv(bn,primeat(94),primeat(154));
allowed=idealdiv(bn,old,idealdiv(bn,primeat(99),primeat(39)));
genco(A)={my(t=nfbasistoalg(bn,bnfisprincipal(bn,A,1)[2]));check(idealhnf(bn,t)==idealhnf(bn,A),"generator");t};
cf=[3,5,7,8,9,10,12,15]; pp=vector(8,j,idealhnf(bn,31,y^2+cf[j]*y-1)); qq=vector(8,j,idealhnf(bn,31,y^2-cf[j]*y-1));
inc=vector(8,j,idealdiv(bn,pp[j],qq[j])); base=allowed; fac=matid(32);
for(j=1,8, base=idealmul(bn,base,qq[j]); fac=idealmul(bn,fac,idealmul(bn,pp[j],qq[j])); check(polisirreducible(Mod(1,31)*(y^2+cf[j]*y-1)) && idealnorm(bn,pp[j])==31^2 && idealnorm(bn,qq[j])==31^2,"prime norm"));
check(fac==idealhnf(bn,31),"factorization");
check(bn.cyc==[17],"proposed class coordinates"); invcoord=Mod(bnfisprincipal(bn,inc[1],0)[1],17)^-1;
charge(A)=lift(invcoord*bnfisprincipal(bn,A,0)[1]);
cert(A)={my(k=charge(A));genco(idealdiv(bn,A,idealpow(bn,inc[1],k)));k};
genco(idealpow(bn,inc[1],17));check(cert(old)!=0 && cert(allowed)!=0,"order-17 ideal");
labels=vector(8,j,cert(inc[j])); target=(-cert(base))%17;
b=31*(3+s); dval=62/u^2; h=b+u^2*thh*dval; check(h==31*(1+thh)^2,"Hermitian profile");
check(idealhnf(bn,h)==idealhnf(bn,31),"allocation support");
"""

GP_WITNESS = r"""
A=base; for(j=1,8,A=idealmul(bn,A,idealpow(bn,inc[j],chosen[j])));
t=genco(A); rt=nfroots(bn,x^2-h/(t*barof(t)));check(#rt==2,"real unit square"); v=t*rt[1];
check(idealhnf(bn,v)==A && idealadd(bn,A,allowed)==allowed,"ideal membership");
oddsum(vv)=sum(k=0,15,polcoef(lift(vv),2*k+1));
if(lift(Mod(oddsum(v),2)),v=z*v);
check(!lift(Mod(oddsum(v),2)) && v*barof(v)==h,"product lattice or profile");
check((h+sig(h))/2==b && (h-sig(h))/(2*u^2*thh)==dval,"tensor measurements");
print("verified");
"""


def run_gp(program):
    result = subprocess.run(["gp", "-fq", "-s", "100000000"], input=program,
                            text=True, capture_output=True, check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    return result.stdout.strip()


def arithmetic_test():
    from nonfree_class import replay

    data = json.loads(Path(__file__).with_name("nonfree_class_data.json").read_text())
    assert replay(data)["ordinary_class_order_from_principality_square_argument"] == 17
    labels, target = json.loads(run_gp(GP_SETUP + 'print([labels,target]);'))
    labels = [(int(x),) for x in labels]
    chosen, widths = allocate((17,), labels, [1] * len(labels), (target,))
    valid = [a for a in product(range(2), repeat=len(labels))
             if sum(x * c[0] for x, c in zip(a, labels)) % 17 == target]
    assert tuple(chosen) in valid
    assert run_gp(GP_SETUP + f"chosen={chosen};\n" + GP_WITNESS) == "verified"
    print(f"nonprincipal n=32 fixed_b=31(3+s) fixed_delta=62/u^2 "
          f"box={2**len(labels)} feasible={len(valid)} max_cut={max(widths)} verified_witnesses=1")


def separation():
    program = r"""
check(ok,msg)=if(!ok,error(msg));
example(n)={
  my(z=Mod(y,y^n+1),u=z-1/z,thh=z+1/z,s=z^2+z^-2,pi=1-z);
  my(w=z*(1+z+z^2),h=w*subst(lift(w),y,1/z),b=3+s,dd=2/u^2);
  check(denominator(lift(dd))==1 && h==b+u^2*thh*dd && (h+subst(lift(h),y,-z))/2==b,"measurements");
  check(sum(k=0,n/2-1,polcoef(lift(w),2*k+1))%2==0 && pi*w==z*(1-z^3),"product-order witness");
  check(abs(polresultant(y^n+1,lift(h)))==1 && polcoef(lift(pi*w*subst(lift(pi*w),y,1/z)),0)==2,"unit and branch energy");
  my(N=abs(polcoef(minpoly(b),0)));check(N%2 && N^2>5^(n/4),"quaternion norm size");
  my(k=(2/(1-z^3)));check(denominator(lift(k))==1 && polcoef(lift(k*pi*w*subst(lift(k*pi*w),y,1/z)),0)==4,"integral twisted energy");
  print([n,N]);
};
forstep(j=3,7,1,example(2^j));
"""
    for line in run_gp(program).splitlines():
        n, norm = json.loads(line)
        print(f"separation n={n} odd_norm={norm} split_pairs=0 allocations=1 "
              "canonical_piP_min=2 twisted_parent_min=4")
    from conductor_quotient_proposals import shortest_coefficients

    small_grams = r"""
n=8; eye=matid(n); rot=matrix(n,n,j,k,(k<n && j==k+1)-(k==n && j==1));
ob=eye; ob[2,2]=2; forstep(j=4,n,2,ob[2,j]=-1);
linear=[(eye-rot)*ob,2*(eye-rot^3)^-1];
for(j=1,2,g=linear[j]~*linear[j]; print(vector(n,k,Vec(g[k,]))));
"""
    minima = []
    for line, cap in zip(run_gp(small_grams).splitlines(), [2, 4], strict=True):
        gram = json.loads(line)
        words, _ = shortest_coefficients(gram, cap)
        x = words[0]
        value = sum(x[i]*sum(a*b for a, b in zip(row, x)) for i, row in enumerate(gram))
        minima.append((value, len(words)))
    assert [m for m, _ in minima] == [2, 4]
    print(f"exact_enumeration n=8 minima_and_counts(piP,twisted_parent)={minima}")
    for p, a in [(3, 1), (3, 2), (5, 1)]:
        modulus = p ** a
        count = sum((x*w-y*z) % modulus == 0 and any(v % p for v in (x,y,z,w))
                    for x, y, z, w in product(range(modulus), repeat=4))
        expected = (p**(2*a) - p**(2*a-2)) * (p**a + p**(a-1))
        assert count == expected and count >= modulus**3
        print(f"local modulus={modulus} primitive_singular={count} "
              f"largest_isotropic={modulus**2}")


if __name__ == "__main__":
    group_tests()
    arithmetic_test()
    separation()
