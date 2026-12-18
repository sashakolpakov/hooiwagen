"""Produce independent full-original certificates and cutoff comments."""
from collections import Counter
from time import monotonic,process_time
from pathlib import Path
import csv,gzip,json,os
from flint import fmpz_mat
from preflight import D,R,O,C,F,PIN,WORKER,read,save,sha,rows,shape,Basis,wire_bytes
from hall_assessment import svp_limit
from verification import vector_text
from run_affine import verify_geometry,read_cursor
from reference import ORDER

def canonical(value):
    return json.dumps(value,sort_keys=True,ensure_ascii=False,separators=(',',':'))
def signed(y):return tuple(-x for x in y)
def main():
    assert os.getpriority(os.PRIO_PROCESS,0)==19
    start,wall=process_time(),monotonic()
    plan=read(D/'plan.json')
    assert sha(WORKER.read_bytes())==PIN
    listed=[r for r in plan['bounded_cases']if r['descriptors_present']]
    queued={r['hnf_sha']:r for r in read(D/'queued.json')['roster']}
    assert len(listed)==len(queued)==5
    assert not plan['already_certified']
    mins=D/'minima-intake'; assets=mins/'assets'
    t=D/'timing-intake'; evidence=t/'evidence'
    assets.mkdir(parents=True,exist_ok=False)
    evidence.mkdir(parents=True,exist_ok=False)
    sources={}
    official=[]
    clocks=[]
    comments=[]
    hall=[]
    archive=[]
    def pin(p,compressed=False):
        raw=p.read_bytes()
        payload=gzip.compress(raw,mtime=0)if compressed else raw
        h=sha(payload)
        tail=''.join(p.suffixes) if not compressed else ''.join(p.suffixes)+'.gz'
        file='assets/'+h+(tail or '.bin')
        (mins/file).write_bytes(payload)
        sources[h]=dict(path=file,origin_path=str(p.relative_to(R)),sha256=h,
                  payload_sha256=sha(gzip.decompress(payload)if payload.startswith(b'\x1f\x8b')else payload))
        return h
    def proof(x):
        return dict(id=x,selector=[])
    common=[D/k for k in ('plan.json','preflight.py','tariff_core.py','preexisting.json','run.py','run.log','run.time',
                          'fetch-direct.py','direct-source.json','queued.json','stage.py','capacity.txt')]
    common+=[O/'manifest.json',C/'closed_ball_resumable.cpp',C/'closed-ball.sha256',C/'reference.py',
             C/'price_affine.py',C/'run_affine.py',F/'public_forms.py']
    base=list(map(pin,common))
    for item in sorted(listed,key=lambda r:r['fixture']):
        tag=item['name']; d=D/'ready'/tag; hit=D/'finished'/tag
        n,idx,s=item['fixture']
        hnf=D/item['direct_source']['file']
        raw=wire_bytes(hnf)
        assert raw==wire_bytes(O/item['origin']['fixture'])
        B=Basis.read(raw)
        assert B.sha==sha(raw)==item['hnf_sha']
        literal=rows(b'\n'.join(l.strip().strip(b'[]')for l in raw.strip().splitlines()[:n]))
        assert [B.rank,B.index,B.seed]==[n,idx,s]
        def membership(v,q=None):
            grade,t0=B.verify(v,q)
            coefficients=[t0,*v[1:]]
            assert [sum(a*b for a,b in zip(coefficients,col,strict=True))for col in zip(*literal,strict=True)]==v
            return grade,t0
        r=read(hit/'result.json')
        assert r['complete'] and r['exit']==0 and r['hnf']==B.sha
        frame=(d/'frame.basis').read_bytes()
        assert sha(frame)==item['chosen']['basis_sha']
        K=rows(frame)
        A=fmpz_mat(K)
        assert len(K)==n and abs(int(A.det()))==B.column[0]
        assert all(membership(w)for w in K)
        cap=item['known_attained']['q']
        var=membership(item['known_attained']['word'],cap)
        geom=shape(A,cap)
        bounds=(d/'bounds.txt').read_bytes()
        cursor=(d/'cursor.txt').read_bytes()
        assert sha(bounds)==item['descriptor_sha'] and sha(cursor)==item['cursor_sha']
        assert bounds==geom.wire(item['node_allowance']) and geom.digest()==item['geometry']
        verify_geometry(A,geom)
        begin,end=map(read_cursor,rows(cursor))
        assert (begin,end)==((),None)
        stdout=(hit/'stdout.txt').read_bytes()
        stderr=(hit/'stderr.txt').read_bytes()
        assert (sha(stdout),sha(stderr))==(r['stdout'],r['stderr'])
        e={k:v for k,*v in (line.split()for line in stderr.splitlines())}
        assert e[b'closed-ball-slice']==[b'1'] and e[b'status']==[b'end'] and e[b'order']==[ORDER.encode()]
        assert read_cursor(e[b'begin'])==() and read_cursor(e[b'next'])==read_cursor(e[b'requested_end'])==None
        nodes=int(e[b'nodes'][0]); nleaf=int(e[b'leaves'][0])
        assert 0<nodes==r['visited']<=item['node_allowance']
        coeffs=rows(stdout)
        assert nleaf==len(coeffs)==r['outputs']
        all_bounded={}
        prev=None
        zero=0
        for z in coeffs:
            az=tuple(z[::-1])
            key=geom.key(az)
            assert geom.key(begin)<=key<geom.key(end)and(prev is None or prev<key)
            prev=key
            if not any(z):
                zero+=1
                continue
            w=list(map(int,(fmpz_mat([z])*A).entries()))
            q,t0=membership(w)
            if q<=cap:
                inv=signed(w)
                assert tuple(w)not in all_bounded and inv not in all_bounded
                assert membership(list(inv),q)[1]==-t0
                all_bounded[tuple(w)]=q
                all_bounded[inv]=q
        assert zero==1 and all_bounded
        q=min(all_bounded.values())
        first=sorted(list(w)for w,q0 in all_bounded.items()if q0==q)
        assert q==r['minimum_q'] and len(first)==2*r['literal_half_shell_size']
        assert len(first)%2==0
        signed_pick=queued[B.sha]
        assert membership(signed_pick['vector'],signed_pick['eligible_q'])[1]==signed_pick['t0']
        if q==signed_pick['eligible_q']:
            assert signed_pick['vector'] in first
            winner=signed_pick['vector']
        else:
            assert q<signed_pick['eligible_q']
            winner=first[0]
        t0=membership(winner,q)[1]
        s_cap=svp_limit(n,B.column[0])
        imposs=q>s_cap
        assert s_cap==item['cutoff'] and q<=B.cutoff
        cpu_ns={k:int(e[k.encode()][0])for k in ('setup_cpu_ns','validation_cpu_ns','walk_cpu_ns')}
        doc=dict(format='hooiwagen.archived-closed-ball.v1',complete=True,hnf_sha=B.sha,rank=n,index=idx,
            seed=s,squared_minimum=q,signed_shortest=len(first),cap=cap,signed_count=len(all_bounded),
            words=[list(v)for v in sorted(all_bounded)],grade_counts=dict(Counter(str(k)for k in all_bounded.values())),
            archived_result=dict(input_sha256=B.sha,rank=n,cap=cap,squared_minimum=q,nodes=nodes,complete=True),
            source_attainment=item['known_attained'],verified_lower_form=geom.digest(),full_frame_sha=sha(frame),
            native_output_sha=sha(stdout),native_stderr_sha=sha(stderr),cpu=r['clock_cpu'],wall=r['clock_wall'],
            native_ns=cpu_ns,organizer_svp_cutoff=s_cap,organizer_approx_cutoff=B.cutoff,
            svp_impossible_for_this_original=imposs,witness_hnf_t0=t0,queued_eligible_q=signed_pick['eligible_q'],
            exact_queued_witness_in_shell=signed_pick['vector'] in first,direct_source=item['direct_source'])
        record=mins/(tag+'-closed-ball.json'); save(record,doc)
        rec_id=pin(record)
        orig_id=pin(hnf)
        files=[d/f for f in ('frame.basis','bounds.txt','cursor.txt')]
        files+=[hit/f for f in ('stdout.txt','stderr.txt','result.json','time.txt')]
        files+=[O/'results'/tag/'result.json']
        pins=[orig_id,rec_id,*map(pin,files),*base]
        vsha=sha(vector_text(winner).encode())
        eid=sha(bytes.fromhex(B.sha)+bytes.fromhex(vsha))
        shell=sha(canonical(first).encode())
        official.append(dict(domain='full_original_hnf',hnf_sha=B.sha,hnf_source=orig_id,index=idx,rank=n,seed=s,
            minimum_q=q,signed_shell=first,signed_shell_count=len(first),signed_shell_sha256=shell,witness=winner,
            witness_hnf_t0=t0,witness_sha=vsha,witness_entry_id=eid,proved_through_cap=cap,
            witness_provenance=f'Direct original organizer response matched the active Hall HNF byte for byte. Complete native traversal through q={cap} returned the full signed shell.',
            producer='Hooiwagen resumable closed-ball root traversal on the authenticated stock-free original frame',
            proof_kind='archived_closed_ball',proof_scope='complete_signed_first_shell',proof_sources=[proof(x)for x in dict.fromkeys(pins)]))
        clocks.append([tag,'hooiwagen-stock-free/organizer-online-alternate-svp-certified-minimum',
            'Complete full original root cursor and signed shortest shell',nleaf,r['clock_cpu'],
            'Native root-to-EOF clock rounded to centiseconds. Prior paid setup and exact verification separate.',
            r['clock_wall'],q if not imposs else '',q if imposs else '',B.sha,None,None])
        evidence_receipt=dict(fixture=item['fixture'],hnf_sha=B.sha,proof_payload_sha=rec_id,minimum=q,
            shell_size=len(first),nodes=nodes,organizer_svp_cutoff=s_cap,clock_native=r['clock_cpu'],native_ns=cpu_ns,
            clock_wall=r['clock_wall'])
        blob=(canonical(evidence_receipt)+'\n').encode()
        timed=sha(blob)
        (evidence/(timed+'.gz')).write_bytes(gzip.compress(blob,mtime=0))
        clocks[-1][-2:]=[f'../../evidence/{timed}.gz',timed]
        if imposs:
            comments.append([tag,B.sha,s_cap,q,q-s_cap,
                f'The certified squared minimum {q} exceeds this original organizer SVP cutoff {s_cap} by {q-s_cap}.',
                rec_id])
        if q<signed_pick['eligible_q']:
            g=mins/(tag+'-new-signed.json');save(g,dict(fixture=item['fixture'],hnf_sha=B.sha,q=q,t0=t0,word=first[0],
                     prior_q=signed_pick['eligible_q'],source=rec_id,svp_possible=not imposs))
            hall.append(dict(fixture=item['fixture'],hnf_sha=B.sha,q=q,t0=t0,word=first[0],prior_q=cap,source=rec_id))
        archive.append(dict(fixture=item['fixture'],hnf=B.sha,cap=cap,q=q,signed_shell=len(first),through=len(all_bounded),
                            was_queued_q=signed_pick['eligible_q'],queued_word_certified=signed_pick['vector']in first,
                            nodes=nodes,cpu=r['clock_cpu'],wall=r['clock_wall'],svp_cap=s_cap,svp_impossible=imposs,
                            source=rec_id))
    (mins/'minima.jsonl').write_text(''.join(canonical(d)+'\n'for d in official))
    save(mins/'sources.json',sources)
    with (mins/'cutoff-comments.csv').open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['fixture','hnf_sha','organizer_svp_cutoff','certified_minimum_q','excess','comment','proof_sha'])
        w.writerows(comments)
    with (t/'trials.csv').open('w',newline='')as f:csv.writer(f,lineterminator='\n').writerows(clocks)
    report=dict(new_certificates=archive,newly_shorter_hall_research=hall,
                skipped_already_certified=plan['already_certified'],proof_scope='Every listed original full HNF',
                independent_cpu=process_time()-start,independent_wall=monotonic()-wall)
    save(mins/'summary.json',report)
    for target in (mins,t):
        sums=''.join(f'{sha(x.read_bytes())}  {x.relative_to(target)}\n'for x in sorted(target.rglob('*'))if x.is_file())
        (target/'SHA256SUMS').write_text(sums)
        print(target.name,sha(sums.encode()),flush=True)
    print('certificates',len(official),'impossible originals',len(comments),'signed shortest sum',
          sum(v['signed_shell_count']for v in official),'new lower',[(v['fixture'],v['q'])for v in hall],
          report['independent_cpu'],flush=True)
if __name__=='__main__':main()
