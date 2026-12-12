"""Frozen stable-span/negative control. Run --freeze in an empty output directory, then --run."""
import argparse
import hashlib
import json
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[1] / 'experiments'
sys.path.insert(0, str(EXPERIMENTS))
from deterministic_gram_lll import lll_basis
from exact_svp import ldl


def sha(data):
    return hashlib.sha256(data).hexdigest()


def rows(matrix):
    return [[int(x) for x in r] for r in matrix.tolist()]


def eye(n):
    return fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])


def take_columns(matrix, ids):
    return fmpz_mat([[matrix[i,j] for j in ids] for i in range(matrix.nrows())])


def active_coords(basis, action):
    coords, denominator = (basis.transpose()*basis).inv().numer_denom()
    numerator = coords*basis.transpose()*action*basis
    action_on_basis = numerator // denominator
    assert basis*action_on_basis == action*basis
    return action_on_basis


def fixture():
    n=4; size=3*n; h=2**256
    unit=eye(size)
    g0=fmpz_mat(size,size)
    action=fmpz_mat(size,size)
    for i in range(n):
        g0[i,i] = g0[n+i,n+i] = h+1
        g0[i,n+i] = g0[n+i,i] = h//2
        g0[2*n+i,2*n+i] = h**3
        for offset in (0,n,2*n):
            action[offset+(i+1)%n,offset+i] = 1 if i<n-1 else -1
    hide=eye(size);hide[size-1,0]=h*h
    inverse=eye(size);inverse[size-1,0]=-h*h
    assert inverse*hide == unit
    g=hide.transpose()*g0*hide
    j=inverse*action*hide
    assert j**n == -unit and j.transpose()*g*j == g
    return g,j,inverse,h


def prepare(g,j):
    size=g.nrows(); n=1; action=j
    while action != -eye(size):
        assert n<size
        action=action*action;n*=2
    start=time.perf_counter()
    u=fmpz_mat(lll_basis(rows(g)))
    reduced=u.transpose()*g*u
    first_time=time.perf_counter()-start
    bound=int(reduced[0,0]);threshold=2**(2*size)*bound
    kept=[i for i in range(size) if reduced[i,i] <= threshold]
    generators=[]
    part=take_columns(u,kept)
    for _ in range(n):
        generators.extend(part.transpose().tolist());part=j*part
    orbit=fmpz_mat(generators).transpose()
    hnf,transform=orbit.hnf(transform=True)
    rank=orbit.rank()
    assert abs(transform.det())==1 and hnf==transform*orbit
    assert all(hnf[i,j]==0 for i in range(rank,size) for j in range(hnf.ncols()))
    ui,d=transform.inv().numer_denom();assert d==1
    sat=take_columns(ui,range(rank))
    start=time.perf_counter();v=fmpz_mat(lll_basis(rows(sat.transpose()*g*sat)))
    w=sat*v; a=w.transpose()*g*w
    second_time=time.perf_counter()-start
    ja=active_coords(w,j)
    assert ja.transpose()*a*ja == a and ja**n == -eye(rank)
    stats=dict(first_LLL_seconds=first_time,second_LLL_seconds=second_time,
               B=bound,column_cap=threshold,kept_zero_based=kept,orbit_generators=orbit.ncols(),rank=rank,
               original_reduced_diagonal=[int(reduced[i,i]) for i in range(size)])
    return u,reduced,w,a,ja,stats


def full_ball(matrix,cutoff,node_cap=1000000):
    lower,ds=ldl(rows(matrix)); size=matrix.nrows();x=[0]*size; leaves=[]; nodes=0
    def visit(i,used):
        nonlocal nodes
        nodes+=1
        if nodes>node_cap: raise RuntimeError('enumeration node cap exceeded')
        if i<0:
            assert used.denominator==1
            leaves.append((tuple(x),int(used)));return
        center=sum((lower[j][i]*x[j] for j in range(i+1,size)),start=Fraction(0))
        den,num=center.denominator,center.numerator
        bound=(cutoff-used)*den*den/ds[i]
        radius=isqrt(bound.numerator//bound.denominator)
        for k in range(-((radius+num)//den),(radius-num)//den+1):
            x[i]=k;visit(i-1,used+ds[i]*(k+center)**2)
    visit(size-1,Fraction(0))
    return leaves,nodes


def certified_public_ball(words,basis,g):
    out={}
    for x,energy in words:
        v=basis*fmpz_mat(len(x),1,x);w=tuple(int(c) for c in v.entries())
        assert int((v.transpose()*g*v)[0,0])==energy and w not in out
        out[w]=energy
    return out


def private_ball(h,inverse,cutoff):
    assert cutoff<h**3
    radius=isqrt((2*cutoff)//h)
    pairs=[]
    for a,b in product(range(-radius,radius+1),repeat=2):
        energy=h*(a*a+a*b+b*b)+a*a+b*b
        if energy<=cutoff: pairs.append((a,b,energy))
    result={};nodes=0
    def visit(aa,bb,used):
        nonlocal nodes
        nodes+=1
        if len(aa)==4:
            v=aa+bb+[0]*4
            x=tuple(int(z) for z in (inverse*fmpz_mat(12,1,v)).entries())
            result[x]=used;return
        for a,b,energy in pairs:
            if used+energy<=cutoff: visit(aa+[a],bb+[b],used+energy)
    visit([],[],0)
    return result,dict(nodes=nodes,site_pairs_considered=(2*radius+1)**2,site_pairs_retained=len(pairs))


def measure(m):
    return max(abs(int(x)).bit_length() for x in m.entries())


def run():
    start=time.perf_counter()
    g,j,inverse,h=fixture()
    pubtime=time.perf_counter()-start
    u,r,w,a,ja,stats=prepare(g,j)
    bound=stats['B']; cut=3*bound
    t=time.perf_counter();source,nodes1=full_ball(r,cut); public=certified_public_ball(source,u,g); t1=time.perf_counter()-t
    t=time.perf_counter();active,nodes2=full_ball(a,cut); active_public=certified_public_ball(active,w,g);t2=time.perf_counter()-t
    t=time.perf_counter();private,private_work=private_ball(h,inverse,cut);t3=time.perf_counter()-t
    assert public==active_public==private
    floor=lambda x:x.numerator//x.denominator
    rounded=fmpz_mat([[floor(Fraction(32*int(a[i,j]),bound)+Fraction(1,2)) for j in range(a.nrows())] for i in range(a.nrows())])
    t=time.perf_counter();controls,nodes3=full_ball(rounded,min(int(rounded[i,i]) for i in range(a.nrows())))
    rounded_min=min(e for _,e in controls if e); wrong_grade_words=[(x,e) for x,e in controls if e==rounded_min]
    rounded_public=set()
    for x,e in wrong_grade_words:
        v=w*fmpz_mat(len(x),1,x); z=tuple(int(t) for t in v.entries());rounded_public.add(z)
        assert int((v.transpose()*g*v)[0,0])==public[z]
    t4=time.perf_counter()-t
    minimum=min(v for v in public.values() if v);original_min={x for x,q in public.items() if q==minimum}
    witness=max(original_min,key=lambda x:(max(abs(t) for t in x),x))
    def counts(d): return dict(sorted(Counter(d.values()).items()))
    return dict(ambient_dimension=12,field_degree=4,H=h,input_generation_seconds=pubtime,
                public_gram_max_bits=measure(g),public_mark_max_bits=measure(j),active_gram_max_bits=measure(a),active_mark_max_bits=measure(ja),
                preprocessing=stats,active_basis=rows(w),active_gram=rows(a),active_mark=rows(ja),
                ball=dict(cutoff=cut,including_zero=len(public),histogram=counts(public),
                          determinant_independent_physical=private_work,source_nodes=nodes1,active_nodes=nodes2,
                          source_verify_seconds=t1,active_verify_seconds=t2,private_seconds=t3,
                          public_set_sha256=sha(json.dumps(sorted(public.items())).encode())),
                minimum=minimum,minimizer_count=len(original_min),large_coordinate_minimizer=witness,
                max_original_minimizer_coordinate=max(abs(t) for t in witness),
                negative_control=dict(rounded_scaled_gram=rows(rounded),rounding_denominator=32,
                                      integral_scaled_minimum=rounded_min,shell_count=len(rounded_public),
                                      original_minima_retained=len(original_min & rounded_public),
                                      extra=len(rounded_public-original_min),lost=len(original_min-rounded_public),
                                      original_energy_histogram=counts({z:public[z] for z in rounded_public}),
                                      nodes=nodes3,seconds=t4,mark_preserved=(ja.transpose()*rounded*ja==rounded)),
                total_seconds=time.perf_counter()-start)


def main():
    parser=argparse.ArgumentParser();mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--freeze',action='store_true');mode.add_argument('--run',action='store_true');args=parser.parse_args()
    files=[HERE/'replay.py',HERE/'PROTOCOL.md']+[EXPERIMENTS/x for x in ('deterministic_gram_lll.py','exact_svp.py','scalar_schur.py','sunit_probe.py')]
    doc={'source_sha256':{p.name:sha(p.read_bytes()) for p in files},'N':12,'n':4,'H':'2^256','enumeration_node_cap_per_ball':1000000,'wall_cap_seconds':60}
    manifest=HERE/'manifest.json';result=HERE/'results.json'
    if args.freeze:
        with manifest.open('x') as out: json.dump(doc,out,indent=2);out.write('\n')
        print(sha(manifest.read_bytes()));return
    assert json.loads(manifest.read_text())==doc and not result.exists()
    import signal
    def timed_out(signum,frame):
        raise TimeoutError('60-second case cap')
    signal.signal(signal.SIGALRM,timed_out)
    signal.alarm(60)
    try: data=run()
    except Exception as exc:
        result.write_text(json.dumps({'status':'error','message':repr(exc)},indent=2)+'\n');raise
    signal.alarm(0);result.write_text(json.dumps(data,indent=2)+'\n')
    print('finished; see results.json')

if __name__=='__main__': main()
