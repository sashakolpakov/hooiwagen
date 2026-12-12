"""Isolated copy of reviewed roots and saturated paired readout.

Antecedent: unary-trace-square-acquisition/solver.py. No historical solver
or main is imported or called. Intersections are freshly acquired.
"""
from fractions import Fraction as F
import exact as e

def quadratic_roots(field,a,b,c):
    """Zeros of a*x²+b*x*y+c*y²; use the actual constant c."""
    if a==field.zero:
        if b==field.zero:
            assert c!=field.zero
            return dict(kind='infinity_only',slopes=[None],square_trace=[])
        return dict(kind='linear_with_infinity',slopes=[None,field.neg(field.div(c,b))],square_trace=[])
    linear=field.div(b,a);constant=field.div(c,a)
    delta=field.sub(field.mul(linear,linear),field.scale(constant,4));trace=[]
    rr=field.square_roots(delta,trace)
    slopes=[field.scale(field.sub(z,linear),F(1,2)) for z in rr]
    assert all(field.add(field.add(field.mul(z,z),field.mul(linear,z)),constant)==field.zero for z in slopes)
    return dict(kind='quadratic',linear=linear,constant=constant,discriminant=delta,square_trace=trace,slopes=slopes)

def child(beta,t,g,j,field):
    d=field.d
    m=e.mat([row[:d] for row in e.rows(t)]) if beta is None else t*e.vstack(field.matrix(beta),e.eye(d))
    sat=e.saturation(m);b=e.mat(sat['basis']);p=e.mat(sat['parameter_basis'])
    action=p.inv()*field.matrix(field.w)*p
    assert e.integral(action) and e.mpow(j,2)*b==b*action and e.mpow(action,d)==-e.eye(d)
    gram=b.transpose()*g*b;e.gs(gram);bound=e.lower(gram)
    i=min(range(d),key=lambda k:(gram[k,k],k));word=[int(x) for x in e.col(b,i)]
    return dict(kind='infinity' if beta is None else 'finite',slope=beta,rational_line=e.rows(m),
                saturation=sat,basis=e.rows(b),gram=e.rows(gram),action=e.rows(action),
                bound=bound,witness_column=i,word=word,energy=e.energy(g,word))

def paired_map(first,second,j):
    b=e.mat(first['basis']);c=e.mat(second['basis']);target=j*b
    u=(c.transpose()*c).inv()*c.transpose()*target
    assert c*u==target and e.integral(u) and abs(e.frac(u.det()))==1
    assert u.transpose()*e.mat(second['gram'])*u==e.mat(first['gram'])
    return e.rows(u)
