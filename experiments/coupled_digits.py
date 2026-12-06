"""Exact small two-stream digit graphs. Requires SymPy, PARI/GP and exact_gram_ball.gp."""
from ast import literal_eval
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
from subprocess import run

from sympy import Matrix, ZZ, eye
from sympy.matrices.normalforms import smith_normal_form


def evaluate(coefficients, m):
    value = 0
    for c in reversed(coefficients):
        value = m*value+c
    return value


def multiply(a,b):
    """Negacyclic convolution in the coefficient basis."""
    n = len(a)
    c = [0]*n
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            k = i+j
            c[k%n] += x*y if k<n else -x*y
    return tuple(c)


def norm(v):
    return sum(c*c for c in v)


def short_source(n,p,omega,cap):
    """Independent enumeration of physical words with squared norm through cap."""
    assert pow(omega,n,p) == p-1
    found = set()

    def visit(w, left):
        if len(w) == n:
            if any(w) and evaluate(w,omega)%p == 0:
                found.add(w)
            return
        for x in range(-isqrt(left),isqrt(left)+1):
            visit(w+(x,),left-x*x)
    visit((),cap)
    mu = min(map(norm,found))
    return mu, {w for w in found if norm(w)==mu}


def graph_shell(n,m,modulus,h,cap):
    """Build the ordinary integer congruence kernel and enumerate its full first shell."""
    assert gcd(h,modulus)==1 and m**(n-1)<modulus<=m**n
    weights = [(-h*pow(m,i,modulus))%modulus for i in range(n)]
    weights += [pow(m,i,modulus) for i in range(n)]
    basis = eye(2*n)
    for j,g in enumerate(weights):
        basis[n,j] = modulus if j==n else (-g)%modulus
    assert all(int(v)%modulus==0 for v in Matrix([weights])*basis)
    smith = smith_normal_form(basis,domain=ZZ)
    assert sorted(abs(int(x)) for x in smith.diagonal()) == [1]*(2*n-1)+[modulus]

    # Reduce the original coefficient-basis matrix first; verify its unimodular
    # transformation, then use an independent exact rational Gram-ball search.
    gp = Path(__file__).with_name('exact_gram_ball.gp').read_text()
    data = '['+';'.join(','.join(map(str,row)) for row in basis.tolist())+']'
    gp += '''
shell(B,cap)={
  my(T=qflll(B,1));if(abs(matdet(T))!=1,error("unimodular basis expected"));
  my(A=B*T,G=A~*A,words=ball(G,cap),best=cap+1,S=List());
  for(j=1,#words,my(w=A*words[j],s=w~*w);
    if(s>0 && s<=best,if(s<best,best=s;S=List());listput(S,Vec(w))));
  print(best);print(Vec(S));
};
'''
    result = run(['gp','-q','-f'],input=gp+f'shell({data},{cap});\n',
                 text=True,capture_output=True,check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    lines = result.stdout.strip().splitlines()
    best = int(lines[0])
    words = {tuple(w) for w in literal_eval(lines[1])}
    assert words and all(norm(w)==best for w in words)
    assert all((evaluate(w[n:],m)-h*evaluate(w[:n],m))%modulus==0 for w in words)
    return best, words


def involution():
    n,p,omega,B = 8,17,3,3
    mu, source = short_source(n,p,omega,B)
    m = omega
    while m <= 1+4*p*(isqrt(B)+1) or m%2==0 or (m**n+1)%(p*p)==0:
        m += p
    modulus = (m**n+1)//2
    g = modulus//p
    assert gcd(g,p)==1 and modulus==g*p
    # h=+1 modulo g, h=-1 modulo p.
    h = 1+g*((-2*pow(g,-1,p))%p)
    assert h%g==1 and h%p==p-1 and pow(h,2,modulus)==1
    assert m**(n-1)<modulus<=m**n
    energy, words = graph_shell(n,m,modulus,h,2*B)
    assert words == {w+w for w in source} and energy == 2*mu
    print(f'native involution: n={n}, p={p}, m={m}, N={modulus}, mu={mu}, '
          f'graph minimum={energy}, diagonal minimizers={len(words)}')


def rounded_check(n,p,omega,B,skip_factor=None):
    mu,source = short_source(n,p,omega,B)
    m = 3**32
    modulus = (m**n+1)//2
    assert m**(n-1)<modulus<=m**n and modulus%p!=0
    # (m-zeta)/(1-zeta)=1+(m-1)/2 * (1+zeta+...+zeta^(n-1)).
    g = ((m+1)//2,)+((m-1)//2,)*(n-1)
    assert evaluate(g,m)==modulus
    centered = [pow(omega,-j,p) for j in range(n)]
    u = tuple(F(v-p if 2*v>p else v,p) for v in centered)
    # U_0 has exact denominator p, and (zeta-omega)U is integral.
    # This verifies the kernel of multiplication by U modulo the ring.
    assert u[0]==F(1,p)
    assert all(t.denominator==1 for t in multiply((-omega,1)+(0,)*(n-2),u))
    gu = multiply(g,u)
    f = tuple(round(c) for c in gu)
    err = tuple(c-d for c,d in zip(f,gu))
    delta = sum(map(abs,err))  # rigorous l2 operator-norm upper bound
    assert 0<delta<=F(n,2)
    a = 32*n*(B+1)
    if skip_factor:
        assert modulus%skip_factor==0
        a += (-evaluate(f,m)-a)%skip_factor
    initial_a = a
    while gcd(evaluate(f,m)+a,modulus)>1:
        a += 1
    h = (evaluate(f,m)+a)%modulus
    k = 1+a*a
    if skip_factor:
        assert a>initial_a

    def predicted(x):
        ux = multiply(u,x)
        assert all(t.denominator==1 for t in ux)
        y = tuple(a*c+d for c,d in zip(x,multiply(err,x)))
        assert all(t.denominator==1 for t in y)
        return x+tuple(map(int,y))
    images = {predicted(x) for x in source}
    cap = min(map(norm,images))
    # gR is the evaluation kernel since g(m)=N and |Norm(g)|=N.
    # Any word with Ux-z nonzero has a residual of norm >=(m-1)/(2p).
    # Certify the whole range used for nearest-integer recovery.
    threshold = k*(B+F(1,2))
    assert cap < threshold
    assert (m-1)**2 > 4*p*p*(1+a+delta)**2*threshold
    assert (B+2)*(2*a*delta+delta**2) < F(k,4)
    assert (1+(a-delta)**2)*(mu+1) > (1+(a+delta)**2)*mu
    energy, actual = graph_shell(n,m,modulus,h,cap)
    assert round(F(energy,k))==mu and actual=={w for w in images if norm(w)==cap}
    print(f'rounded graph: n={n}, p={p}, m={m}, N bits={modulus.bit_length()}, '
          f'a={a}, ||error||_1={delta}, mu={mu}, graph minimum={energy}, '
          f'K={k}, offsets skipped={a-initial_a}, '
          f'source/graph minimizers={len(source)}/{len(actual)}')


if __name__=='__main__':
    involution()
    rounded_check(4,17,2,5,skip_factor=257)
    rounded_check(8,113,35,8)
