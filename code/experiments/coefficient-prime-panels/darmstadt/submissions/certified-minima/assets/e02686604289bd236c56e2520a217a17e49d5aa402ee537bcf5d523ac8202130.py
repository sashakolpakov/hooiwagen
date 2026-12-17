"""Verify the paid Hooiwagen frame and independently read the bounded native ball."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from time import monotonic, process_time
import gzip
import json

from flint import fmpz_mat
from hall_assessment import svp_limit
from public_forms import lower_form, verify_small_search_range
from verification import Basis, digest


CAP=3484727
LIMIT=10_000_000_000
FIXTURE_SHA='cd78668ad8ee359fed295a131226939eeec3526f7349fdfc6c841c8a0c85a645'
SOURCE_SHA='2f9c031791c5a934e88998b4cb42efad76cc847d311415c6282e012912135cbf'
FRAME_SHA='80043ddb4dc7dfbe59d75d20f4ac034b71f225eaf04455630261fc4dfc0735db'


def pretty(path,obj):
    path.write_text(json.dumps(obj,indent=2)+'\n')


def matrix(path):
    return [list(map(int,l.split())) for l in path.read_bytes().splitlines()]


def clock(path):
    wall,user,sys,status=path.read_text().splitlines()[-1].split()
    return dict(cpu=float(user)+float(sys),wall=float(wall),exit=int(status))


def source_check(d):
    cpu,wall=process_time(),monotonic()
    wire=(d/'original.hnf').read_bytes()
    source_wire=(d/'paid-result.json').read_bytes()
    original=Basis.read(wire)
    source=json.loads(source_wire)
    assert (original.rank,original.index,original.seed,original.sha)==(60,93,1,FIXTURE_SHA)
    assert wire==gzip.decompress((d/'input.hnf.gz').read_bytes())
    assert source['input_sha256']==FIXTURE_SHA and digest(source_wire)==SOURCE_SHA
    assert source['basis_source']=='cold HNF' and source['support']==60 and source.get('preparation_error') is None
    arm=source['halls']['svp']
    assert arm['qualifier']['q']==CAP and arm['qualifier']['t0']==-1028
    names=['initial.basis','width-30.basis','width-42.basis','basis.txt']
    frames=[(d/name).read_bytes() for name in names]
    assert [digest(x) for x in frames]==[source['initial_basis_sha256'],
                                         *[s['terminal_basis_sha256'] for s in arm['stages'][:2]],FRAME_SHA]
    for f in names:
        rows=matrix(d/f)
        assert len(rows)==60 and all(len(z)==60 for z in rows)
        assert abs(fmpz_mat(rows).det())==original.column[0]
        for row in rows:
            original.verify(row)
    assert [s['width'] for s in arm['stages']]==[30,42,52]
    for basis_wire,step in zip(frames,arm['stages']):
        width=step['width']
        payload=(' '.join(map(str,step['parameters']))+'\n').encode()+basis_wire
        assert digest(payload)==step['input_sha256']
        trace=(d/f'width-{width}.trace').read_bytes()
        assert digest(trace)==step['trace_sha256']
    retained=arm['qualifier']
    stage_trace=(d/'width-52.trace').read_text().splitlines()
    hit=[f for f in map(str.split,stage_trace) if f and f[0]=='physical'
         and [int(f[k]) for k in (1,2,5,8)]==[1,8,CAP,4]]
    assert len(hit)==1 and list(map(int,hit[0][9:]))==retained['word']==matrix(d/'basis.txt')[4]
    assert original.verify(retained['word'])==(CAP,-1028)
    assert svp_limit(60,original.column[0])==source['organizer_svp_q_max']==4374788
    frozen=dict(fixture='60-93-1',hnf_sha256=FIXTURE_SHA,cap=CAP,visit_limit=LIMIT,
          rank=60,index=93,seed=1,absdet=str(original.column[0]),source_receipt_sha256=SOURCE_SHA,
          svp_q_max=source['organizer_svp_q_max'],approx_q_max=original.cutoff,
          exact_original_rows_checked=60,frame_chain={k:digest(v) for k,v in zip(names,frames)},
          paid_hooiwagen_cpu=source['preparation_cpu']+arm['total_cpu'],
          paid_hooiwagen_wall=source['preparation_wall']+arm['total_wall'],
          cap_source=dict(width=52,tour=1,window=8,row=4,t0=-1028,trace_sha256=arm['stages'][-1]['trace_sha256']),
          preflight_cpu=process_time()-cpu,preflight_wall=monotonic()-wall,
          worker_input_scope='The native descriptor uses only this full original signed basis and the inclusive cap.')
    pretty(d/'prepared.json',frozen)


def readback(d):
    start,wall=process_time(),monotonic()
    frozen=json.loads((d/'prepared.json').read_bytes())
    original=Basis.read((d/'original.hnf').read_bytes())
    assert original.sha==FIXTURE_SHA and digest((d/'basis.txt').read_bytes())==FRAME_SHA
    B=matrix(d/'basis.txt')
    basis=fmpz_mat(B)
    assert abs(basis.det())==original.column[0]
    for row in B:
        original.verify(row)
    scales,weights,triangle=lower_form(basis*basis.transpose())
    verify_small_search_range(CAP,scales,weights,triangle)
    descriptor=[[60,scales,CAP,LIMIT],weights,*[row[i:] for i,row in enumerate(triangle)]]
    payload='\n'.join(' '.join(map(str,line)) for line in descriptor).encode()
    assert payload==(d/'worker-input.txt').read_bytes()
    ex=int((d/'terminal.exit').read_text())
    ne=int((d/'native.exit').read_text())
    clocks={k:clock(d/f'{k}-clock.txt') for k in ('native','worker')}
    assert (clocks['native']['exit'],clocks['worker']['exit'])==(ne,ex)
    raw=(d/'kernel.stdout').read_bytes(); errs=(d/'kernel.stderr').read_bytes()
    signed,extras,zeros=[],Counter(),0
    seen=set()
    for line in raw.splitlines():
        coord=list(map(int,line.split()))
        assert len(coord)==60 and tuple(coord) not in seen
        seen.add(tuple(coord))
        assert next((x for x in reversed(coord) if x),0)>=0
        assert sum(w*sum(a*x for a,x in zip(r[i:],coord[i:]))**2
                   for i,(w,r) in enumerate(zip(weights,triangle)))<=CAP*scales**2
        if not any(coord):
            zeros+=1
            continue
        word=[sum(x*row[j] for x,row in zip(coord,B)) for j in range(60)]
        q,_=original.verify(word)
        if q<=CAP:
            signed.extend((word,[-x for x in word]))
        else:
            extras[q]+=1
    signed.sort()
    assert len({tuple(w) for w in signed})==len(signed)
    grades=Counter(sum(x*x for x in w) for w in signed)
    complete=ex==ne==0
    nodes=None
    working=None
    if complete:
        working=json.loads((d/'worker.json').read_bytes())
        nodes,leaves=map(int,errs.split())
        assert nodes<=LIMIT and leaves==len(seen)==working['lower_form_leaves_including_zero']
        assert working['nodes']==nodes and working['population']==len(signed) and zeros==1
        assert working['task']=='complete_closed_ball' and working['prepare_command'] is None
        assert working['input_sha256']==FIXTURE_SHA and working['enumerator_input_sha256']==digest(payload)
        assert working['cap']==CAP and working['squared_minimum']==min(grades)
        assert {int(q):v for q,v in working['grade_counts'].items()}==dict(grades)
        assert json.loads((d/'words.json').read_bytes())==signed
        retained=json.loads((d/'paid-result.json').read_bytes())['halls']['svp']['qualifier']['word']
        assert retained in signed
    elif errs.strip()==b'node budget exhausted':
        nodes=LIMIT
    audit=dict(frozen,complete_closed_original_ball=complete,native_status=ne,wrapper_status=ex,
          native_diagnostic=errs.decode().strip(),native_completed_visits=nodes,zero_leaves=zeros,
          lower_form_leaves=len(seen),rejected_physical_grades=dict(extras),returned_grades=dict(grades),
          signed_words=signed,checked_descriptor_sha256=digest(payload),raw_native_sha256=digest(raw),
          raw_native_diagnostic_sha256=digest(errs),clocks=clocks,
          measured_readback_cpu=process_time()-start,measured_readback_wall=monotonic()-wall)
    if complete:
        minimum=min(grades)
        shell=[w for w in signed if sum(x*x for x in w)==minimum]
        assert len(shell)==working['signed_shortest']
        audit.update(squared_minimum=minimum,signed_first_shell_count=len(shell),signed_first_shell=shell)
    pretty(d/'verified.json',audit)
    print('complete',complete,'nodes',nodes,'grades',dict(grades),'native',clocks['native'],flush=True)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('source','readback'))
    p.add_argument('data',type=Path)
    args=p.parse_args()
    (source_check if args.mode=='source' else readback)(args.data)
