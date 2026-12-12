"""Exact finite test of rank-preserving width-one graph reduction. SymPy and PARI/GP."""
from ast import literal_eval
from fractions import Fraction
from math import isqrt
from pathlib import Path
from subprocess import run

from sympy import Matrix, diag, eye, zeros


def blocks(rows):
    return Matrix.vstack(*(Matrix.hstack(*row) for row in rows))


def ceil_sqrt(x):
    return isqrt(x) + int(isqrt(x)**2 < x)


def poly_matrix(coefficients, variable):
    """Evaluate each polynomial at the same square matrix in the power basis."""
    rows = []
    for row in coefficients:
        evaluated = []
        for poly in row:
            value = zeros(variable.rows)
            for c in reversed(poly):
                value = value*variable + c*eye(variable.rows)
            evaluated.append(value)
        rows.append(evaluated)
    return blocks(rows)


def cyclic_width(gram, n):
    # Coefficient i of every polynomial channel belongs to the same block.
    return max(min(abs(i%n-j%n), n-abs(i%n-j%n))
               for i in range(gram.rows) for j in range(gram.cols) if gram[i,j])


def shells(cases):
    # Enumerate the entire exact rational LDL ball and extract its nonzero first shell.
    code = Path(__file__).with_name('exact_gram_ball.gp').read_text()
    code += '''
shell(G,B)={
  my(A=ball(G,B), best=B+1, S=List());
  for(i=1,#A, my(w=A[i], q=w~*G*w);
    if(q>0 && q<=best,if(q<best,best=q;S=List());listput(S,Vec(w))));
  print(best);print(#A);print(Vec(S));
};
'''
    for gram, cap in cases:
        rows = [','.join(str(c) for c in row) for row in gram.tolist()]
        code += 'shell(['+';'.join(rows)+f'],{cap});\n'
    proc = run(['gp','-q','-f'],input=code,text=True,capture_output=True,check=True)
    if proc.stderr.strip():
        raise RuntimeError(proc.stderr)
    out = proc.stdout.strip().splitlines()
    assert len(out) == 3*len(cases), out
    return [(int(out[i]),int(out[i+1]),{tuple(v) for v in literal_eval(out[i+2])})
            for i in range(0,len(out),3)]


def fixture(coefficients, q, unsafe=None):
    r, n = len(coefficients), len(coefficients[0][0])
    dim = n*r
    ident, zero = eye(dim), zeros(dim)
    shift = (-eye(n)[-1:,:]).col_join(eye(n)[:-1,:])
    jmat = diag(*([shift]*r))
    h = poly_matrix(coefficients,shift)
    maxrow = max(sum(abs(x) for x in row) for row in h.tolist())
    maxcol = max(sum(abs(x) for x in col) for col in h.T.tolist())
    c = ceil_sqrt(int(maxrow*maxcol))
    # x=0, e=q times a signed coefficient unit is an explicit source vector.
    B = q*q
    m = q*((16*(1+c)*(B+1)+q-1)//q) if unsafe is None else unsafe
    assert m%q == 0

    hm = poly_matrix(coefficients,m*eye(n))
    quotients = [[[sum(p[i]*m**(i-1-j) for i in range(j+1,len(p)))
                    for j in range(len(p))] for p in row] for row in coefficients]
    divided = poly_matrix(quotients,shift)
    assert hm-h == (m*ident-jmat)*divided

    source = blocks([[ident,zero], [h,q*ident]])
    actual = blocks([[m*ident,zero], [m*hm,q*(m*ident-jmat)]])
    # The only change in integral variables is z=y+(m/q)Lx.
    shear = blocks([[ident,zero], [(m//q)*divided,ident]])
    physical = blocks([[m*ident,zero], [jmat*h,m*ident-jmat]])
    reduced = physical*source
    assert abs(shear.det()) == 1 and actual == reduced*shear
    actual_gram, source_gram = actual.T*actual, source.T*source
    assert cyclic_width(actual_gram,n) == 1
    # With x=0, y a unit the target energy is q^2(m^2+1).
    cap = B*(m*m+1)
    src, raw, alt = shells(((source_gram,B), (actual_gram,cap), (reduced.T*reduced,cap)))
    mu, source_points, source_shell = src
    nu, target_points, target_shell = raw
    assert raw[:2] == alt[:2]
    recovered = {tuple(shear*Matrix(v)) for v in target_shell}
    assert recovered == alt[2]
    source_energies = set()
    for v in target_shell:
        w = Matrix(v)
        u = source*shear*w
        x,e = u[:dim,:],u[dim:,:]
        enc = actual*w
        assert enc[:dim,:] == m*x and enc[dim:,:] == m*e-jmat*(e-h*x)
        assert all(int(a)%q == 0 for a in e-h*x)
        source_energies.add(int(u.dot(u)))
    rounded = round(Fraction(nu,m*m))
    if unsafe is None:
        assert recovered <= source_shell and source_energies == {mu} and rounded == mu
        # Compare the observed scalar minima to both rational distortion bounds.
        eps = Fraction(c+1,m)
        ratio = Fraction(nu,m*m)
        assert (1-eps)**2*mu <= ratio <= (1+eps)**2*mu
    else:
        assert mu == 2 and nu == 9 and rounded == 1 and source_energies == {17}
    print(f'n={n}, r={r}, q={q}, C={c}, m={m}; widths '
          f'{cyclic_width(source_gram,n)} -> {cyclic_width(actual_gram,n)}; '
          f'mu={mu}, target minimum={nu}, rounded={rounded}; '
          f'shell sizes {len(source_shell)}/{len(target_shell)}, '
          f'recovered energies={sorted(source_energies)}, '
          f'points through caps {source_points}/{target_points}')


if __name__ == '__main__':
    fixture([[[1,2,-1,1,-2,1,2,-1]]], 3)
    fixture([[[1,-1,2,1], [2,1,-1,-1]], [[-1,1,1,2], [1,2,1,-1]]], 3)
    # H=4(3-zeta) vanishes at m=3 but reduces to -zeta modulo 3.
    fixture([[[12,-4,0,0]]], 3, unsafe=3)
