"""Validate the saved complete coefficient Gram and isolate the shared field."""
from fractions import Fraction as F
from math import gcd,lcm
import time
import exact as e
from field import Field
from polynomials import Polynomials

def prepare(panel,prior):
    started=time.monotonic();data=panel['original_input'];assert data==prior['original_input']
    g=e.mat(data['gram']);j=e.mat(data['action']);n=32
    assert g.nrows()==g.ncols()==j.nrows()==j.ncols()==n and int(data['cap'])==8
    assert e.integral(g) and e.integral(j) and g==g.transpose();e.gs(g)
    assert e.mpow(j,n)==-e.eye(n) and j.transpose()*g*j==g
    t=e.mat(prior['chart']['matrix']);ti=e.mat(prior['chart']['inverse']);assert t*ti==e.eye(n)
    v=e.mat([[int(i==0)] for i in range(n)]);orbit=[]
    for _ in range(n):orbit.append(e.col(v,0));v=j*v
    assert t==e.columns(orbit[::2]+orbit[1::2])
    counts={};field=Field(16,counts);h=field.recover(t.transpose()*g*t)
    assert h==[[tuple(map(F,z)) for z in row] for row in prior['hermitian']]
    kernel=field.kernel(h);assert e.encode(kernel)==prior['kernel']
    acquired=prior['value_acquisition'];value=e.mat(acquired['module']['basis']);lam=e.mat(acquired['dual_basis'])
    assert value.nrows()==value.ncols()==lam.nrows()==lam.ncols()==32
    constraints=[]
    for k in range(32):
        a,b=field.coefficients(e.col(value,k));constraints+=e.rows(e.hstack(field.matrix(a),field.matrix(b)))
    assert e.integral(e.mat(constraints)*lam)
    trace=lam.transpose()*field.gram(kernel['kernel'])*lam
    assert trace==e.mat(prior['trace_gram']);e.gs(trace)
    den=lcm(*(e.frac(x).denominator for row in trace.tolist() for x in row))
    content=gcd(*(int(e.frac(x)*den) for row in trace.tolist() for x in row));assert content>0
    integer=trace*e.mat([[F(den,content) if i==k else 0 for k in range(32)] for i in range(32)])
    assert e.integral(integer)
    pol=Polynomials();roots=pol.isolate()
    incumbent=prior['incumbent'];word=[int(x) for x in incumbent['word']]
    assert all(F(x).denominator==1 for x in incumbent['word']) and any(word)
    assert e.energy(g,word)==F(incumbent['energy'])==9 and F(prior['lower'])==3
    return dict(original_input=data,chart=e.rows(t),hermitian=h,kernel=kernel,value_basis=e.rows(value),dual_basis=e.rows(lam),
                trace_gram=e.rows(trace),gram_denominator=den,gram_content=content,integer_gram=e.rows(integer),
                roots=roots,incumbent=incumbent,inherited_lower=3,energy_grid=e.grid(g),
                work=dict(field_calls=counts,polynomial_calls=pol.counts,polynomial_max_observed_numeric_bits=pol.max_observed_numeric_bits),
                internal_seconds=time.monotonic()-started)
