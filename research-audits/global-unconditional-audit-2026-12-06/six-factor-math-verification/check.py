"""Exact symbolic checks for the six-factor theorem; no lattice solver imports."""
import hashlib
import json
from pathlib import Path
import sympy as s

x, y, xb, yb, u, v, ub, vb = s.symbols('x y xb yb u v ub vb')
M = s.symbols('M', integer=True, positive=True)
i = s.I
checks = {}

def check(name, expression):
    residual = s.expand(expression)
    if residual != 0:
        residual = s.simplify(residual)
    assert residual == 0, (name, residual)
    checks[name] = True

def conjugate_form(p, source=(x, y), target=(xb, yb)):
    return s.conjugate(p).xreplace({s.conjugate(a): b for a, b in zip(source, target)})

H0 = s.Matrix([[2, 1+i], [1-i, 2]])
HM = s.Matrix([[2*M, M*(1+i)], [M*(1-i), 2*M+1]])
f = s.expand(x*y*(x+y)*(x-i*y)*(x+(1-i)*y)*((1+i)*x+y))
fbar = conjugate_form(f)
c = s.sqrt(2)*(1+i)/8
fu = c*u*v*(u**4+v**4)
check('linear_change_factorization', f.subs(x, u/s.sqrt(2)-(1-i)*v/2).subs(y,v)-fu)
h0 = (s.Matrix([[x,y]])*H0*s.Matrix([xb,yb]))[0]
w0 = x+(1-i)*y/2
w0b = xb+(1+i)*yb/2
check('metric_completion', h0-(2*w0*w0b+y*yb))
check('M_metric_completion', (s.Matrix([[x,y]])*HM*s.Matrix([xb,yb]))[0]
      -(2*M*w0*w0b+(M+1)*y*yb))
check('determinant', HM.det()-2*M*(M+1))

a, b = 2*w0*w0b, y*yb
Ipoly = (2*w0**2*yb**2-2*w0b**2*y**2)/(2*i)
rhs = (a+b)**2-6*a*b
rhs = rhs**2*(2*a**2+a*b+2*b**2)/2+54*a*b*Ipoly**2
check('rational_original_variable_SOS_identity', h0**6-216*f*fbar-rhs)
for name, p in [('a',a), ('b',b), ('I',Ipoly)]:
    assert all(s.re(z).is_Rational and s.im(z).is_Rational
               for z in s.Poly(s.expand(p), x,y,xb,yb).coeffs())
    checks['rational_Gaussian_'+name] = True

w = s.symbols('w')
check('sharp_scalar_factorization', s.Rational(2,27)-w*(1-2*w)**2
      -(1-6*w)**2*(2-3*w)/27)
assert s.Rational(1,16)*s.Rational(2,27)==s.Rational(1,216)
checks['sharp_constant'] = True

# Direct differential contraction in the original metric, independent of SOS.
cov = H0.inv().T
fock = 0
for (a0,b0), coeff in s.Poly(f,x,y).terms():
    operator = s.Poly(s.expand((cov[0,0]*xb+cov[0,1]*yb)**a0
                              *(cov[1,0]*xb+cov[1,1]*yb)**b0),xb,yb)
    for (p,q), weight in operator.terms():
        fock += coeff*weight*s.diff(fbar,xb,p,yb,q).subs({xb:0,yb:0})
fock = s.simplify(fock/s.factorial(6))
assert fock == s.Rational(1,48)
checks['original_metric_Fock_1_over_48'] = True
fock_unit = sum(s.simplify(z*s.conjugate(z))/s.binomial(6,a0)
                for (a0,b0),z in s.Poly(fu,u,v).terms())
assert s.simplify(fock_unit-fock)==0
checks['independent_unit_metric_Fock'] = True

directions = [(1,0),(0,1),(-1,1),(i,1),(-1+i,1),(-1,1+i)]
expected = [2*M,2*M+1,2*M+1,2*M+1,2*M+1,2*M+2]
energies = []
for j, ((a0,b0), target) in enumerate(zip(directions,expected)):
    check(f'line_{j}_zero', f.subs({x:a0,y:b0}))
    e = s.expand((s.Matrix([[a0,b0]])*HM*s.Matrix([s.conjugate(a0),s.conjugate(b0)]))[0])
    check(f'line_{j}_energy', e-target)
    assert a0*s.conjugate(a0)==1 or b0*s.conjugate(b0)==1
    checks[f'line_{j}_unit_coordinate'] = True
    energies.append(str(e))

result = {
    'kind': 'symbolic_math_verification_not_SVP_benchmark',
    'sympy_version': s.__version__,
    'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'checks': checks,
    'check_count': len(checks),
    'f_expanded': str(f),
    'local_Fock_norm': str(fock),
    'sharp_pointwise_constant': '1/216',
    'Fock_threshold_ratio': '4/3',
    'corrected_threshold_ratio_per_embedding': '8/27',
    'line_energies': energies,
    'status': 'PASS',
}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'status':'PASS','checks':len(checks),'results':'results.json'}))
