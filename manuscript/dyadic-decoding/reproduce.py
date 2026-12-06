#!/usr/bin/env python3
"""Run from any directory with Python 3 and PARI/GP on PATH."""

from pathlib import Path
from fractions import Fraction
from math import isqrt
import subprocess
import sys


ROOT = next(directory for directory in Path(__file__).resolve().parents
            if (directory / "experiments/exact_gram_ball.gp").is_file())


def run(command, *, source=None):
    result = subprocess.run(command, input=source, text=True,
                            capture_output=True, cwd=ROOT)
    if result.returncode or result.stderr.strip():
        raise RuntimeError(f"{' '.join(command)}\n{result.stdout}{result.stderr}")
    return result.stdout


# This comparison constructs the defining lattices, independently of the
# signed-prime and graph trellises. An extra coordinate embeds each target
# into a homogeneous rational ellipsoid for complete enumeration.
DIRECT = r"""
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
column(a,n)=Vecrev(lift(a),n)~;
coeffs(nf)=matrix(#nf.zk,#nf.zk,i,j,column(nf.zk[j],#nf.zk)[i]);
nearest(B,t,cap,svp)={
  my(n=#t,g=sqrtint(ceil(cap))+1,M=matconcat([B,-t;matrix(1,n),Mat(g)]));
  my(points=List(),best=cap);
  foreach(ball(M~*M,cap+g^2),v,if(v[n+1]==1,
    my(w=B*v[1..n],u=w-t,e=u~*u);
    if(svp && w==0,next);
    if(e<best,best=e;points=List());
    if(e==best,listput(points,w))));
  check(#points>0,"empty enumeration");[best,Set(Vec(points))];
};

benchmarks()={
  my(z=Mod('x,'x^8+1),nf=nfinit('x^8+1),C=coeffs(nf),p=17);
  my(P=idealhnf(nf,p,z-3),V=idealhnf(nf,p,z-5),W=idealhnf(nf,5,z^4-2));
  my(B=C*idealmul(nf,W,idealdiv(nf,P,V)),t=[41,-19,34,22,-37,20,-36,44]~/34);
  my(s=nearest(B,0*t,115/17,1),c=nearest(B,t,4447/1156,0));
  check(s[1]==115/17 && #s[2]==16 && c[1]==4447/1156 && #c[2]==1,"mixed prime shells");
  print("Mixed signed ideal (n=8) | ",s[1]," (",#s[2],") | ",c[1]," (",#c[2],")");

  my(aa=Mod(0,'x^8+1),chi=vector(p),r=Mod(1,p));
  for(j=0,p-2,chi[lift(r)+1]=z^j;r*=3);
  for(j=0,p-1,aa+=chi[j+1]*chi[lift(Mod(1-j,p))+1]);
  my(I=matid(8));
  forstep(j=1,7,2,I=idealmul(nf,I,idealhnf(nf,p,z-lift(Mod(3,p)^j))));
  check(idealhnf(nf,aa)==I && aa*subst(lift(aa),'x,1/z)==p,"half ideal and similarity");
  t=column(aa*(3+3*z+2*z^2)/6,8);
  c=nearest(C*I,t,187/18,0);
  check(c[1]==187/18 && c[2]==Set(apply(v->column(aa*v,8),[0,1,z,1+z])),"half CVP ties");
  print("Half-rate CVP (n=8, p=17) | -- | ",c[1]," (",#c[2],")");
  I=matid(8);
  forstep(j=3,9,2,I=idealmul(nf,I,idealhnf(nf,p,z-lift(Mod(3,p)^j))));
  s=nearest(C*I,vector(8)~,27,1);
  check(s[1]==27 && #s[2]==16,"cyclically shifted four-check set");
  print("Shifted exponents 3,5,7,9 (n=8, p=17) | ",s[1]," (",#s[2],") | --");

  z=Mod('x,'x^4+1);
  my(e=sum(j=0,3,lift(1/(4*Mod(2,p)^j))*z^j));
  my(H=matrix(4,4,i,j,column((2+e)*z^(j-1),4)[i]));
  B=matconcat([matid(4),matrix(4,4);H,p*matid(4)]);
  t=[15,-11,6,3,-13,24,7,-2]~/2;
  s=nearest(B,0*t,20,1);c=nearest(B,t,25/4,0);
  check(s[1]==20 && #s[2]==8 && c[1]==25/4 && #c[2]==1,"graph full shells");
  print("One-slot NTRU graph (n=4, p=17) | ",s[1]," (",#s[2],") | ",c[1]," (",#c[2],")");

  B=matrix(4,4,i,j,column(z^(j-1)/(1-z),4)[i]);
  s=nearest(B,vector(4)~,1,1);
  check(s[1]==1 && #s[2]==24,"even denominator boundary");
  print("Quartic overideal (index 2) | ",s[1]," (",#s[2],") | --");
};
iferr(benchmarks(),err,print(err);quit(1));
quit;
"""


def exp_bounds(x):
    """Enclose exp(x) by rational Taylor sums for the arguments |x| < 8 used here."""
    if x < 0:
        lower, upper = exp_bounds(-x)
        return 1/upper, 1/lower
    assert x < 8
    term = total = Fraction(1)
    for i in range(1, 65):
        term *= x/i
        total += term
    return total, total + term*x/65/(1-x/66)


def denominator_constants():
    # Enclose F(t)^16, avoiding any fractional powers.
    scale = 10**12
    root = isqrt(43*scale**2)
    lo, hi = Fraction(root, scale), Fraction(root+1, scale)
    powers = []
    for left, right in [((15-hi)/28, (15-lo)/28), ((15+lo)/28, (15+hi)/28)]:
        factors = [abs(2*t-1) for t in (left, right)]
        low = left**13 * min(factors)**3 * exp_bounds(14-28*right)[0]
        high = right**13 * max(factors)**3 * exp_bounds(14-28*left)[1]
        powers.append((low, high))
    # c1 is the negative sixty-fourth root of the largest of these powers.
    lower, upper = Fraction(122140782, 10**8), Fraction(122140783, 10**8)
    assert max(lo for lo, _ in powers) * upper**64 > 1
    assert max(hi for _, hi in powers) * lower**64 < 1

    n, p, r = 32, 7937, 1707
    assert all(p % i for i in range(2, isqrt(p)+1))
    assert pow(r, n, p) == p-1
    coeff = [(9*pow(r, i, p) + p//2) % p - p//2 for i in range(n)]
    assert coeff[0] == 9 and sum(v*v for v in coeff) == 62995969 == p*p
    shift = [-coeff[-1], *coeff[:-1]]
    assert all((r*a-b) % p == 0 for a, b in zip(shift, coeff))
    # Nonzero numerator mod p and scalar shift r^{-1} give denominator (p, X-r^{-1}).
    return p


def main():
    odd_index = denominator_constants()
    jacobi = run(["gp", "-q", "-f", "experiments/jacobi_half_syndrome.gp"])
    denominator = run([sys.executable, "experiments/small_denominator_svp.py"])
    required = [
        (jacobi, "k=3,4,5 minima=[12, 17, 51] minimizer_counts=[16, 16, 32]"),
        (jacobi, "degree=64 prime=257 checks=35 squared_minimum=1799"),
        (denominator, "first_nonintegral_dual_energy=220020/65537"),
        (denominator, "squared_minima=65537,65537,196611 lower_and_half_shell_sizes=128"),
    ]
    for output, certificate in required:
        if certificate not in output:
            raise RuntimeError(f"Missing expected certificate {certificate!r}\n{output}")
    direct = run(["gp", "-q", "-f"], source=DIRECT)
    print("Instance | squared minimum (ties where counted) | squared CVP distance (ties)")
    print(direct, end="")
    print("3/4/5 checks (n=8, p=17) | 12 (16), 17 (16), 51 (32) | --")
    print("35 checks (n=64, p=257) | 1799 | --")
    print("31/32/33 checks (n=64, p=65537) | 65537 (128), 65537 (128), 196611 | --")
    print("Least nonintegral dual squared length at n=64, p=65537 is 220020/65537.")
    print(f"Odd shell bound 1.22140782 < c1 < 1.22140783; "
          f"n=32 nonintegral word has squared length 1 and denominator norm {odd_index}.")


if __name__ == "__main__":
    main()
