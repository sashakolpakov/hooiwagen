"""Construct the predeclared rational fixtures; no selector is imported."""
import hashlib
import json
from pathlib import Path
import sys
import time
import sympy as sp

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parent


def compositions(total, width):
    if width == 1:
        yield (total,)
    else:
        for head in range(total, -1, -1):
            for tail in compositions(total-head, width-1):
                yield (head,)+tail


def build():
    start = time.monotonic()
    x = sp.symbols('x0:8')
    a,b = sp.symbols('a b')
    u0 = x[0]-a*x[4]+b*x[6]
    u1 = (x[1]-x[3]-a*(x[5]-x[7])+b*(x[5]+x[7]))/2
    v0 = x[2]-a*x[6]-b*x[4]
    v1 = (x[1]+x[3]-a*(x[5]+x[7])-b*(x[5]-x[7]))/2
    q0 = sp.expand(u0*u0+v0*v0+2*u1*u1+2*v1*v1)
    q1 = sp.expand(2*(u0*u1+v0*v1))
    family = sp.expand(q0*q0-2*q1*q1)
    monomials = list(compositions(4,8))
    grid = [(i,j) for i in range(5) for j in range(5)]
    columns = []
    for i,j in grid:
        values = sp.Poly(family.subs({a:i,b:j}), *x).as_dict()
        columns.append([str(values.get(e,0)) for e in monomials])
    lagrange = [sp.prod((a-j)/sp.Rational(i-j) for j in range(5) if j!=i)
                for i in range(5)]
    even,odd,infinity = [],[],[]
    for i,j in grid:
        value = sp.Poly(lagrange[i],a).rem(sp.Poly(a*a-2,a)) if j==0 else sp.Poly(0,a)
        even.append(value.nth(0)); odd.append(value.nth(1))
        infinity.append(sp.Poly(lagrange[i],a).nth(4) if j==0 else sp.Integer(0))
    rows = [[str(e+o) for e,o in zip(even,odd)],
            [str(e-2*o) for e,o in zip(even,odd)]]
    j4 = sp.zeros(4)
    for k in range(3):
        j4[k+1,k] = 1
    j4[0,3] = -1
    panel = dict(format='slope-family-selector-v1', degree=4,
                 gram=sp.eye(8).tolist(), action=sp.diag(j4,j4).tolist(),
                 grid=grid, monomials=monomials, columns=columns,
                 cases=[dict(id='mixed_relation_basis', relation_rows=rows),
                        dict(id='empty_relation_space', relation_rows=[]),
                        dict(id='infinity_relation', relation_rows=[[str(v) for v in infinity]])])
    # JSON integers must be ordinary Python integers; all rational columns are strings.
    panel['gram'] = [[int(v) for v in row] for row in panel['gram']]
    panel['action'] = [[int(v) for v in row] for row in panel['action']]
    raw = json.dumps(panel,indent=2)+'\n'
    with (ROOT/'panel.json').open('x') as out:
        out.write(raw)
    provenance = dict(panel_sha256=hashlib.sha256(raw.encode()).hexdigest(),
                      construction_seconds=time.monotonic()-start,
                      constructor_uses_no_svp=True,
                      relation_fixture_not_profile_acquired=True,
                      expected_main_equations=['b=0','a^2=2'])
    with (ROOT/'provenance.json').open('x') as out:
        json.dump(provenance,out,indent=2)
        out.write('\n')


if __name__=='__main__':
    build()
