"""Freeze and read back a bounded archived centered-cycle rank-58 proof."""
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import re
import sqlite3
import sys
from time import monotonic, process_time

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
RESEARCH = ROOT / 'research-audits'
HISTORICAL = RESEARCH / 'plan-cycle-20261215/plan-followthrough/non-dyadic-closed'
DARMSTADT = ROOT / 'hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt'
SUBMISSIONS = DARMSTADT / 'submissions'
N = 58
ORDER = 59
CAP = 3622282
LIMIT = 2_000_000_000
HNF_SHA = '4d222d140aae7ba18b4618a74a9888bd3b668fe1d05663fb6fa9b9ae8a06ea06'
BASIS_SHA = '96376561e46f00c67b61ecdce1ac816d51a8dec48014d9774364a59086116354'
ACQUISITION_SHA = 'a4ddd8e1d65cca0d14e423a3e9045e1dc420dc054913e82236f6a02c6ff1408e'
DESCRIPTOR_SHA = 'b8cfe0debe677708f02c4a1ea5f4c5f820487d5e52abde9f7da7fa3a3c8c5ddf'


def digest(data):
    return sha256(data).hexdigest()


def rows(data):
    return [list(map(int, line.split())) for line in data.splitlines()]


def phase(word):
    """Multiply by -X modulo Phi_118 in the physical coefficient chart."""
    return tuple((-1)**i*word[-1]-(word[i-1] if i else 0) for i in range(N))


def form(tri, weights):
    return fmpz_mat(tri).transpose() * fmpz_mat([[w*x for x in row] for w, row in zip(weights, tri)])


def arithmetic_guards(scale, base, weighted, bounds, tri):
    assert scale == 32768 and 0 < CAP <= 5_000_000
    assert len(base) == len(weighted) == len(bounds) == len(tri) == N
    assert all(len(t) == N and t[i] == scale and not any(t[:i]) for i, t in enumerate(tri))
    assert max(abs(x) for t in tri for x in t) < 2**31
    assert min(base + weighted) > 0 and min(bounds) >= 0
    budget = CAP * scale**2
    assert budget < 2**63
    radii = [isqrt(budget//max(x,y)) for x,y in zip(base,weighted)]
    offsets = [sum(abs(x)*b for x,b in zip(t[i+1:],bounds[i+1:])) for i,t in enumerate(tri)]
    assert max(radii) < 2**28 and max(offsets) <= 2**29
    assert max(s+r+3*scale for s,r in zip(offsets,radii)) < 2**31
    return dict(residual_budget=budget,max_coordinate_bound=max(bounds),max_scalar_radius=max(radii),
                max_triangular_offset=max(offsets),max_stored_weight=max(base+weighted))


def stage():
    started = process_time()
    wall = monotonic()
    sys.path[:0] = [str(SUBMISSIONS),str(DARMSTADT),str(HISTORICAL)]
    from verification import Basis, parse_vector, wire_bytes
    from public_forms import lower_form, pivots
    from cycle_metric import PUBLIC, centered_data, fit
    from threadpoolctl import threadpool_limits
    with sqlite3.connect(f'file:{SUBMISSIONS}/entries.sqlite3?mode=ro',uri=True) as db:
        fixture, vector = db.execute('''
          select i.fixture,e.vector_file from inputs i join entries e using(hnf_sha)
          where hnf_sha=? and e.q=? and e.vector_file=?
        ''',(HNF_SHA,str(CAP),'vectors/118-89/3622282-59119afbee02e0bf.txt')).fetchone()
    raw = wire_bytes(SUBMISSIONS/fixture)
    hnf = Basis.read(raw)
    assert hnf.sha==HNF_SHA and (hnf.rank,hnf.index,hnf.seed)==(N,118,89)
    directory = HERE.parent / 'fresh-rank58-seeds-64-95/results/58-118-89'
    basis_wire = (directory / 'svp/width-30/best-approx.basis').read_bytes()
    prior = (directory/'result.json').read_bytes()
    witness_wire = (SUBMISSIONS/vector).read_bytes()
    witness = parse_vector(witness_wire.decode('ascii'))
    witness_norm, witness_t0 = hnf.verify(witness,CAP)
    assert digest(prior)==ACQUISITION_SHA and digest(basis_wire)==BASIS_SHA
    basis_rows=rows(basis_wire)
    assert len(basis_rows)==N and all(len(r)==N for r in basis_rows)
    basis=fmpz_mat(basis_rows)
    assert abs(basis.det())==hnf.column[0] and all(hnf.verify(r) for r in basis_rows)
    with threadpool_limits(1):
        centered,V,U=centered_data(basis,ORDER,1,-1)
        scale, integer, tri = lower_form(V)
        base=[w//ORDER for w in integer]
        opt=fit(centered,ORDER,CAP)
    weighted=[max(1,int(w*y*.999)) for w,y in zip(base,opt)]
    pivots(scale**2*V-ORDER*form(tri,base))
    total=form(tri,weighted)
    unit=total
    for _ in range(1,ORDER):
        unit=U*unit*U.transpose()
        total+=unit
    pivots(ORDER*scale**2*(basis*basis.transpose())-total)
    inverse=V.inv()
    bounds=[isqrt(int(CAP*ORDER*inverse[i,i])) for i in range(N)]
    guards=arithmetic_guards(scale,base,weighted,bounds,tri)
    packet=[[scale,CAP,LIMIT],base,weighted,bounds,*tri]
    descriptor=('\n'.join(' '.join(map(str,line)) for line in packet)+'\n').encode()
    assert digest(descriptor)==DESCRIPTOR_SHA
    orbit=(PUBLIC/'orbit.cpp').read_bytes()
    key=b'constexpr int n=64;'
    assert orbit.count(key)==1
    adapted=orbit.replace(key,b'constexpr int n=58;')
    data={'original.hnf':raw,'basis.txt':basis_wire,'acquisition.json':prior,'cap-word.txt':witness_wire,
          'worker-input.txt':descriptor,'orbit-original.cpp':orbit,'orbit.cpp':adapted,
          'verification.py':(SUBMISSIONS/'verification.py').read_bytes(),
          'public_forms.py':(DARMSTADT/'public_forms.py').read_bytes(),
          'cycle_metric.py':(HISTORICAL/'cycle_metric.py').read_bytes()}
    for name,content in data.items():
        (HERE/name).write_bytes(content)
    meta=dict(fixture=[N,118,89],cap=witness_norm,previous_hnf_t0=witness_t0,limit=LIMIT,scale=scale,
              stock_free_basis=True,original_rows_verified=N,unsigned_basis_det=str(hnf.column[0]),
              form_preparation_cpu_seconds=process_time()-started,form_preparation_wall_seconds=monotonic()-wall,
              arithmetic_guards=guards,sources={k:digest(w) for k,w in data.items()},
              proof='Centered orbit-invariant base minorant and a second exact orbit-average minorant. Both coefficient inequalities and finite coordinate bounds have integer certificates.')
    (HERE/'preflight.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))


def replay():
    from verification import Basis, parse_vector, vector_text
    begin=process_time()
    meta=json.loads((HERE/'preflight.json').read_bytes())
    for name, source_sha in meta['sources'].items():
        assert digest((HERE/name).read_bytes())==source_sha
    for line in (HERE/'remote.sha256').read_text().splitlines():
        source_sha,filename=line.split(maxsplit=1)
        # The executable is recorded on Ubuntu. Other exact wire files are retrieved.
        if filename!='orbit':
            assert digest((HERE/filename).read_bytes())==source_sha
    raw=(HERE/'original.hnf').read_bytes()
    hnf=Basis.read(raw)
    assert hnf.sha==HNF_SHA and [hnf.rank,hnf.index,hnf.seed]==[58,118,89]
    basis=fmpz_mat(rows((HERE/'basis.txt').read_bytes()))
    assert abs(basis.det())==hnf.column[0]
    assert all(hnf.verify(list(map(int,row))) for row in basis.tolist())
    signed_sum=fmpz_mat(N,1,[(-1)**i for i in range(N)])
    physical=basis*basis.transpose()
    v=basis*signed_sum
    centered=ORDER*physical-v*v.transpose()
    identity=fmpz_mat([[int(i==j) for j in range(N)] for i in range(N)])
    rotation=fmpz_mat([list(phase(row)) for row in identity.tolist()])
    change=basis*rotation*basis.inv()
    u=fmpz_mat(N,N,[int(x) for x in change.entries()])
    assert rotation**ORDER==identity and u==change and u*basis==basis*rotation
    assert u*centered*u.transpose()==centered
    descriptor=(HERE/'worker-input.txt').read_bytes()
    assert digest(descriptor)==DESCRIPTOR_SHA
    header,base,weighted,bounds,*triangle=rows(descriptor)
    assert header==[32768,CAP,LIMIT]
    scale=header[0]
    assert arithmetic_guards(scale,base,weighted,bounds,triangle)==meta['arithmetic_guards']
    def exact_psd(matrix):
        assert matrix==matrix.transpose()
        coefficients=list(map(int,(-matrix).charpoly()))
        assert len(coefficients)==N+1 and min(coefficients)>0
        return digest(json.dumps(coefficients,separators=(',',':')).encode())
    f0=form(triangle,base)
    f1=form(triangle,weighted)
    base_digest=exact_psd(scale**2*centered-ORDER*f0)
    def average_gram(minorant):
        summand=minorant
        total=minorant
        for _ in range(1,ORDER):
            summand=u*summand*u.transpose()
            total+=summand
        assert u*summand*u.transpose()==minorant
        return exact_psd(ORDER*scale**2*physical-total)
    avg_digests=[average_gram(f0),average_gram(f1)]
    centered_inv=centered.inv()
    assert [isqrt(int(CAP*ORDER*centered_inv[i,i])) for i in range(N)]==bounds
    output=(HERE/'kernel.stdout').read_bytes()
    diagnostic=(HERE/'kernel.stderr').read_text().strip()
    code=int((HERE/'kernel.exit').read_text())
    if code==0:
        visits,leaves=map(int,diagnostic.split())
        assert 0<visits<=LIMIT
    elif code==2:
        visits=int(re.fullmatch(r'node limit (\d+)',diagnostic).group(1))
        assert visits==LIMIT+1
        leaves=None
    else:
        assert code in (124,137), (code,diagnostic)
        visits=leaves=None
    tuples=list(map(tuple,rows(output)))
    assert len(set(tuples))==len(tuples) and (leaves is None or leaves==len(tuples))
    if code==0:
        assert (0,)*N in tuples
    shell={}
    aa=fmpz_mat(triangle)
    for z in tuples:
        assert len(z)==N and all(abs(x)<=b for x,b in zip(z,bounds))
        assert not any(z) or next(x for x in reversed(z) if x)>0
        rz=[int(x) for x in (aa*fmpz_mat([[v] for v in z])).entries()]
        assert max(sum(w*r*r for w,r in zip(ww,rz)) for ww in (base,weighted))<=CAP*scale**2
        if not any(z):
            continue
        original=tuple(map(int,(fmpz_mat([list(z)])*basis).entries()))
        assert any(original)
        signed=original
        for _ in range(ORDER):
            q,t0=hnf.verify(list(signed))
            if q<=CAP:
                shell[signed]=(q,t0)
                shell[tuple(-x for x in signed)]=(q,-t0)
            signed=phase(signed)
        assert signed==original
    witness=tuple(parse_vector((HERE/'cap-word.txt').read_text()))
    if code==0:
        assert witness in shell and shell[witness][0]==CAP
    qmin=min((q for q,_ in shell.values()),default=None)
    shortest=sorted(w for w,(q,_) in shell.items() if q==qmin)
    result=dict(fixture=[58,118,89],original_hnf_sha256=HNF_SHA,basis_sha256=BASIS_SHA,
                acquired_cap_word_sha256=digest((HERE/'cap-word.txt').read_bytes()),
                descriptor_sha256=DESCRIPTOR_SHA,original_signed_rows=58,full_basis_determinant=str(hnf.column[0]),
                lower_form_charpoly=base_digest,averaged_minorant_charpolys=avg_digests,
                cap=CAP,visit_limit=LIMIT,visits=visits,native_exit=code,native_complete=code==0,
                coefficient_leaves=len(tuples),signed_through_cap=len(shell),
                minimum_q=qmin if code==0 else None,least_observed_q=qmin,
                signed_firsts=shortest if code==0 else [],signed_candidates=[dict(word=w,q=q,t0=t0) for w,(q,t0) in sorted(shell.items())],
                clock=(HERE/'kernel.time').read_text().strip(),compile_clock=(HERE/'compile.time').read_text().strip(),
                arithmetic_cpu=process_time()-begin)
    (HERE/'verified.json').write_text(json.dumps(result,indent=2)+'\n')
    if shortest:
        (HERE/'earliest-grade.txt').write_text(vector_text(list(shortest[0])))
    summary={k:value for k,value in result.items() if k not in ('signed_firsts','signed_candidates','full_basis_determinant')}
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    if sys.argv[1]=='stage':
        stage()
    elif sys.argv[1]=='replay':
        replay()
    else:
        raise SystemExit('use stage or replay')
