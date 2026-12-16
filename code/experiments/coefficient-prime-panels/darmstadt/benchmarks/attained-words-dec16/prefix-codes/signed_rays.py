"""Authenticate the signed radial packing inequalities independently by certified quadrature."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
from time import process_time
from flint import acb, acb_poly, arb, ctx, fmpq as Q, fmpq_mat, fmpq_poly as Poly

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('prefix_prices', HERE/'verify.py')
prefix = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prefix)


def integral_witness(n, k, s, even):
    x=Poly([0,1])
    weight=(x-s)*(1+x) if even else x-s
    moment=[Q(1),Q(0)]
    for i in range(2,2*k+weight.degree()+1):
        moment.append(moment[-2]*Q(i-1,n+i-2))
    def entry(j):
        return sum(b*moment[j+a] for a,b in enumerate(weight))
    hankel=fmpq_mat([[entry(i+j) for j in range(k+1)] for i in range(k+1)])
    g=Poly(list(hankel.solve(fmpq_mat([[1]]*(k+1))).entries()))
    f=weight*g*g
    mean=sum(b*moment[i] for i,b in enumerate(f))
    assert mean>0 and g(s)!=0
    return g(Poly([s,Q(1,n)]))/g(s), f(1)/mean


def integral_signs(n, s, even, polynomial, h0, h1):
    # x = sqrt((1+t)/(1-t)), u = x/x_s gives u^(n-2)(1+x_s^2 u^2) du
    # times f(t). Dividing g by g(s) and multiplying by n preserves signs.
    poly=acb_poly([acb(v) for v in polynomial])
    scale=(1+s)/(1-s)
    def integrand(u,analytic):
        sq=scale*u*u
        t=(sq-1)/(sq+1)
        v=n*(t-s)
        value=u**(n-2)*(sq+1)*v*poly(v)**2
        return (1+t)*value if even else value
    def panel(a,b):
        return acb.integral(integrand,arb(a),arb(b),abs_tol=arb(2)**-73,
                            rel_tol=arb(2)**-73,eval_limit=40000,deg_limit=128)
    ends=[0,Q(1,2),Q(7,8),Q(15,16),Q(31,32),Q(63,64),1]
    below=sum((panel(a,b) for a,b in zip(ends,ends[1:])),acb(0))
    assert below.real<0
    values=[below+panel(1,arb((1+h)/(1-h)/scale).sqrt()) for h in (h0,h1)]
    assert all(v.imag.contains(0) for v in values)
    assert values[0].real<0 and values[1].real>0
    return tuple(v.real for v in values)


def unpack(name,pin):
    raw=gzip.decompress((HERE/name).read_bytes())
    assert hashlib.sha256(raw).hexdigest()==pin
    return json.loads(raw)


def run(det_only):
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    start=process_time()
    ordinary=json.loads(gzip.decompress((HERE/'tables.json.gz').read_bytes()))
    rays=unpack('rays.json.gz','04a08ac3c38e396af56f2c003333148908f96240f401fc922e9ab5ee5299e9d6')
    prior=unpack('ray-checked.json.gz','4242f26acbb67046c14f39735cf2bba34bfe82e6cec3621ead5be17ae558ef54')
    assert prior['signed_source']=='04a08ac3c38e396af56f2c003333148908f96240f401fc922e9ab5ee5299e9d6'
    assert rays['source']==ordinary['producer_sha']
    prefix.check_prices(ordinary)
    ctx.prec=384
    price={}
    signs={}
    for n in range(112,161):
        for idx,name in enumerate(('odd','even')):
            k,s,integer_count=ordinary['codes'][str(n)][idx];s=Q(s)
            record=rays['codes'][str(n)][name]
            g,ratio=integral_witness(n,k,s,bool(idx))
            assert ratio==Q(record['ratio']) and int(ratio.floor())==integer_count
            assert record['degree']==2*k+1+idx and record['grid']==n*65536 and record['root_bracket_closed']
            h=Q(record['h']);step=Q(1,record['grid'])
            assert 0<s<h<h+step<Q(1,2) and h==s+record['ticks']*step
            signs[n,name]=integral_signs(n,s,bool(idx),g,h,h+step)
            price[n,name]=(Fraction(str(h)),Fraction(str(ratio)))
    for item in prior['integrals']:
        pair=signs[item['n'],item['family']]
        for actual,reference in zip(pair,item['integrals']):
            assert actual.overlaps(arb(reference))
    assert len(prior['integrals'])==16
    expected={}
    pi=prefix.independent_pi()
    assert len(rays['cases'])==6
    for table in ordinary['tables']:
        seed,name=table['seed'],table['order']
        item=next(v for v in rays['cases'] if v['seed']==seed and v['arm']==name)
        assert table['record']==item['record'] and len(item['table'])==49
        for raw,claims in zip(table['rows'],item['table']):
            r,det,odd,even,classic=raw
            assert r==claims['r'] and claims['canonical']==min(odd,even,classic)
            for family in ('odd','even'):
                h,ratio=price[r,family]
                floors=[prefix.ball_grade(r,int(det,16),h,ratio,a) for a in pi]
                assert floors==[claims[family]]*2
                expected[seed,name,r,family]=floors[0]
            assert claims['best']==min(claims[k] for k in ('canonical','odd','even'))
        first=next(v for v in item['table'] if v['best']<item['record'])
        whole=item['table'][-1]
        assert first==item['crossing'] and whole==item['whole']
        assert whole['best']==(378596398191,431378032295)[seed]
        if seed==1 and name=='boundary':
            assert first['r']==147 and first['best']==574503020125
            assert table['first']==148 and table['first_blichfeldt']==150
        print(f"seed {seed}, {name}: signed first rank {first['r']}, squared upper {first['best']}, all 160 rows {whole['best']}")
    assert len(expected)==588 and len(prior['bounds'])==48
    for seed,name,r,family,q in prior['bounds']:
        assert expected[seed,name,r,family]==q
    signed_cpu=process_time()-start
    if not det_only:
        prefix.check_geometry(ordinary,json.loads((HERE/'fixtures.json').read_bytes()),[None,None])
    print(f"PASS 196 signed integral endpoints, 588 signed bounds, {'supplied determinants' if det_only else 'authenticated signed original rows'}, signed arithmetic CPU {signed_cpu:.3f} s, total CPU {process_time()-start:.3f} s")


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--determinants-only',action='store_true')
    run(ap.parse_args().determinants_only)
