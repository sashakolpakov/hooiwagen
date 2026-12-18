"""Price complete original-HNF balls on already paid stock-free organizer frames."""
from hashlib import sha256
from math import exp,lgamma,log,pi
from pathlib import Path
from time import monotonic,process_time
import gzip,json,os,sys
from flint import arb,fmpz_mat,fmpz_poly
import numpy as np
D=Path(__file__).resolve().parent
R=D.parent
C=R/'rank184-376-0-callback-head-TBJ7VySv'
F=R/'rank84-258-29-native-priced-section'
O=R/'organizer-online-low-svp-alternates.voLWtY'
REG=R/'signed-block-phase-validation/submissions'
sys.path[:0]=[str(F),str(C),str(REG)]
from verification import Basis,wire_bytes,cyclotomic,parse_vector
from hall_assessment import svp_limit
from price_affine import count_upper,shape,cursor
from tariff_core import tables,SATURATION
LIMIT=3300000000
WALL=175
PRIOR={22,28,30,36,44}
PIN='a4688bbb88033199f73b1453455bf59413a1a1bed58c3303fea1fa4e7c19ec60'
WORKER=C/'closed-ball'

def sha(x):return sha256(x).hexdigest()
def save(path,obj):path.write_text(json.dumps(obj,sort_keys=True,separators=(',',':'))+'\n')
def read(p):return json.loads(p.read_bytes())
def rows(b):return [list(map(int,l.split()))for l in b.splitlines()]
def wire(r):return ''.join(' '.join(map(str,v))+'\n'for v in r).encode()

def proxy(A,cap):
    Q,R0=np.linalg.qr(np.array(A,dtype=float).T)
    piv=np.diag(R0)**2
    assert min(piv)>0
    value=1.
    ln=0.
    for h in range(1,len(piv)+1):
        ln+=log(piv[-h])
        value+=.5*exp(.5*h*log(pi*cap)-lgamma(h*.5+1)-.5*ln)
    return value

def load_one(x,home):
    approved={a['hnf_sha']:a for a in read(D/'direct-source.json')['cases']}
    direct=approved[x['sha256']]
    raw=wire_bytes(D/direct['file'])
    assert raw==wire_bytes(O/x['fixture']) and sha(raw)==x['sha256']
    B=Basis.read(raw)
    signed_queued={a['hnf_sha']:a for a in read(D/'queued.json')['roster']}[B.sha]
    n,idx,s=[x[k]for k in ('rank','index','seed')]
    assert [B.rank,B.index,B.seed]==[n,idx,s]and B.sha==x['sha256']
    record=(home/'result.json').read_bytes()
    old=json.loads(record)
    assert old['basis_source']=='cold HNF' and old['support']==n and old['input_sha256']==B.sha
    small=svp_limit(n,B.column[0])
    assert small==old['organizer_svp_q_max'] and B.cutoff==old['organizer_approx_q_max']
    frame_blobs={}
    path=home/'initial.basis'
    assert sha(path.read_bytes())==old['initial_basis_sha256']
    names=[path]
    for stage in old['shared_search']['stages']:
        p=home/'shared'/f"width-{stage['width']}"
        if stage.get('terminal_basis_sha256'):
            assert sha((p/'terminal.basis').read_bytes())==stage['terminal_basis_sha256']
        assert sha((p/'trace.log').read_bytes())==stage['trace_sha256']
        names+=sorted(p.glob('*.basis'))
    witness=None
    def offer(v,source):
        nonlocal witness
        entry=B.verify(v)
        built=dict(q=entry[0],word=v,t0=entry[1],source=source)
        if not witness or (built['q'],built['word'])<(witness['q'],witness['word']):witness=built
    assert B.verify(signed_queued['vector'],signed_queued['eligible_q'])==(signed_queued['eligible_q'],signed_queued['t0'])
    offer(signed_queued['vector'],dict(kind='canonical queued signed word',source_sha=signed_queued['source_sha']))
    for track in ('svp','approx'):
        entry=old['halls'][track].get('qualifier')
        if entry:
            B.verify(entry['word'],entry['q'])
            offer(entry['word'],dict(kind='signed original Hooiwagen observation',hall=track))
        file=home/track/'vector.txt'
        if file.is_file():offer(parse_vector(file.read_text()),dict(kind='saved vector',file=str(file.relative_to(home))))
    for p in names:
        raw=p.read_bytes()
        checksum=sha(raw)
        if checksum in frame_blobs:continue
        frame=rows(raw)
        assert len(frame)==n and abs(int(fmpz_mat(frame).det()))==B.column[0]
        for j,v in enumerate(frame):
            offer(v,dict(kind='literal paid full frame',row=j,frame=checksum))
        frame_blobs[checksum]=(p,frame)
    assert witness and witness['q']<=B.cutoff
    polar=fmpz_poly(list(cyclotomic(idx)))
    ref=witness['word'][:]
    for k in range(idx):
        w=(fmpz_poly(ref).left_shift(k)%polar)
        v=[int(w[j])for j in range(n)]
        offer(v,dict(kind='exact phase of paid original vector',phase=k,source_word=ref))
    return B,old,record,witness,frame_blobs

def run():
    assert os.getpriority(os.PRIO_PROCESS,0)==19
    start,wall=process_time(),monotonic()
    assert sha(WORKER.read_bytes())==PIN
    wanted={a['hnf_sha']:a for a in read(D/'direct-source.json')['cases']}
    known={a['hnf_sha']:a for a in read(D/'queued.json')['roster']}
    assert len(wanted)==5 and set(wanted)==set(known)
    assert read(D/'direct-source.json')['queued_sha']==sha((D/'queued.json').read_bytes())
    cases=[a for a in read(O/'manifest.json') if a['sha256'] in wanted]
    assert len(cases)==5
    skip={v['hnf']:v for v in read(D/'preexisting.json')}
    stored=[]
    excluded=[]
    for x in sorted(cases,key=lambda v:(v['rank']not in PRIOR,v['rank'])):
        if x['sha256']in skip:
            excluded.append(dict(input=x,prior=skip[x['sha256']]))
            continue
        n,idx,s=[x[k]for k in ('rank','index','seed')]
        tag=f'{n}-{idx}-{s}'
        home=O/'results'/tag
        B,old,source,attained,F0=load_one(x,home)
        value=attained['q']
        scores=sorted((proxy(v,value),sha0,p,v)for sha0,(p,v)in F0.items())
        options=[]
        for estimated,sha0,p,S in scores[:2]:
            geometry=shape(fmpz_mat(S),value)
            quantum=128
            sumv=int(tables(geometry.weights,value,64,quantum)[-1][-1])
            folded=(sumv+n+1)//2 if sumv<SATURATION else SATURATION
            h=count_upper(geometry.weights,arb(value),True)
            budget=min(folded,h)+2
            options.append((budget,p,geometry,dict(path=str(p.relative_to(O)),basis_sha=sha0,volume=estimated,
                           sublevel_tariff=folded,gaussian_tariff=h,quantum=quantum,center_bins=64)))
        budget,p,geom,best=min(options,key=lambda x:(x[0],str(x[1])))
        status=budget<=LIMIT
        rec=dict(name=tag,fixture=[n,idx,s],hnf_sha=B.sha,origin=x,cutoff=svp_limit(n,B.column[0]),approx=B.cutoff,
             known_attained=attained,rank=n,source_word_count=len(F0),source_origin=sha(source),
             direct_source=wanted[B.sha],queued_q=known[B.sha]['eligible_q'],
             acquisition_clock=dict(cpu=old['total_cpu'],wall=old['total_wall']),chosen=best,
             candidates=[o[3]for o in options],node_allowance=budget,wall_allowance=WALL,
             descriptors_present=status,primary=n in PRIOR, geometry=geom.digest())
        if status:
            dest=D/'ready'/tag
            dest.mkdir(parents=True)
            (dest/'frame.basis').write_bytes(p.read_bytes())
            (dest/'bounds.txt').write_bytes(geom.wire(budget))
            (dest/'cursor.txt').write_bytes((cursor(())+cursor(None)).encode())
            rec.update(descriptor_sha=sha((dest/'bounds.txt').read_bytes()),cursor_sha=sha((dest/'cursor.txt').read_bytes()))
        stored.append(rec)
        print(tag,value,svp_limit(n,B.column[0]),budget,round(best['volume']),status,flush=True)
    report=dict(bounded_cases=stored,already_certified=excluded,archive_manifest_sha=sha((O/'manifest.json').read_bytes()),
      worker=PIN,maximum_allowed_nodes=LIMIT,per_case_wall=WALL,max_parallel=3,
      arithmetic_cpu=process_time()-start,arithmetic_wall=monotonic()-wall,
      requirement='Complete full-rank positive definite physical integer lower form; inclusive known attained cap, exact signed original readback.')
    save(D/'plan.json',report)
    print('planned',sum(v['descriptors_present']for v in stored),len(excluded),report['arithmetic_cpu'],flush=True)
if __name__=='__main__':run()
