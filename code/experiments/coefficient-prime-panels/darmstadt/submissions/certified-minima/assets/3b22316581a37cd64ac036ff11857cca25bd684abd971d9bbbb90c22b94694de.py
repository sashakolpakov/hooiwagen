"""Seal full original-HNF minima, two exact replays, and separate cold timing rows."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic, process_time
import csv
import gzip
import json
import sqlite3
import sys
from flint import fmpz_mat

R=Path(__file__).resolve().parent
WORK=next(p for p in R.parents if (p/'hooiwagen-benchmarks').is_dir())
SUB=WORK/'hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt/submissions'
sys.path.insert(0,str(SUB))
from certified_minima import export_certified_minima
from hall_assessment import svp_limit
from registry import entry_id
from verification import Basis,vector_text,wire_bytes

CASE_NAMES=('8-15-1703','12-21-1738','16-17-1734','32-51-1710')
PIN='a4688bbb88033199f73b1453455bf59413a1a1bed58c3303fea1fa4e7c19ec60'


def sha(b):
    return sha256(b).hexdigest()


def canonical(x):
    return json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=False)


def load(f):
    return json.loads(f.read_bytes())


def write(f,x):
    f.write_text(json.dumps(x,indent=2,ensure_ascii=False)+'\n')


def parse(raw):
    return [list(map(int,l.split()))for l in raw.splitlines()]


def main():
    cpu,wall=process_time(),monotonic()
    mins=R/'minima-intake'; assets=mins/'assets'; assets.mkdir(parents=True)
    times=R/'timing-intake'; evidence=times/'evidence'; evidence.mkdir(parents=True)
    sources={}
    seals=[]
    timing=[]
    summary=[]

    def pin(p,compressed=False):
        data=p.read_bytes()
        body=gzip.compress(data,mtime=0)if compressed else data
        z=sha(body)
        ext=''.join(p.suffixes)+('.gz' if compressed else '')
        name=f'assets/{z}{ext}'
        if z not in sources:
            (mins/name).write_bytes(body)
            plain=gzip.decompress(body)if body.startswith(b'\x1f\x8b')else body
            sources[z]=dict(path=name,origin_path=str(p.relative_to(R)),sha256=z,payload_sha256=sha(plain))
        return z

    names=('prove.py','replay_exact_gram.py','seal.py','remote-path.txt','acquisitions.json',
           'remote.log','proof.time','independent.log','independent.time','summary.json')
    extra=[pin(R/name) for name in names]
    extra.extend(pin(path) for path in sorted((R/'replay-sources').iterdir()))
    assert any(PIN in f.read_text()for f in (R/'replay-sources').glob('*.sha256'))
    for label in CASE_NAMES:
        D=R/label
        p=D/'result.json'
        a=load(p)
        independent=load(D/'independent-exact-gram.json')
        assert independent['literal_native_results_sha']==sha(p.read_bytes())
        assert a['complete'] and a['exit']==0 and a['worker_sha']==PIN
        assert independent['exact_signed_set_equals_native']
        official=D/'official.hnf.gz'
        raw=wire_bytes(official)
        assert raw==wire_bytes(D/'preflight.hnf.gz')
        h=Basis.read(raw)
        assert h.sha==a['hnf_sha']==load(D/'direct.json')['sha256']
        n,m,s=a['fixture']
        assert (h.rank,h.index,h.seed)==(n,m,s)
        literal=raw.strip().splitlines()[:n]
        original=[list(map(int,l.strip().strip(b'[]').split()))for l in literal]

        def membership(word,claimed=None):
            q,t0=h.verify(word,claimed)
            chart=[t0,*word[1:]]
            assert list(map(int,(fmpz_mat([chart])*fmpz_mat(original)).entries()))==word
            return q,t0

        wire=(D/'frame.basis').read_bytes()
        assert sha(wire)==a['full_frame_sha']==independent['input_basis_sha']
        b=parse(wire)
        A=fmpz_mat(b)
        assert len(b)==n and abs(A.det())==h.column[0] and all(membership(w)for w in b)
        candidate=load(D/'acquisition.json')['qualifier']
        cap=a['cap']
        assert membership(candidate['word'],cap)[1]==candidate['t0']
        assert sha((D/'acquisition.json').read_bytes())==a['archive_sha']
        assert all(sha((D/name).read_bytes())==a[tag]for name,tag in (
            ('bounds.txt','desc_sha'),('cursor.txt','cursor_sha'),('native-stdout.txt','native_stdout_sha'),('native-stderr.txt','native_stderr_sha')))
        tape=(D/'native-stderr.txt').read_bytes()
        e={tag:fields for tag,*fields in (line.split()for line in tape.splitlines()if line)}
        assert e[b'begin']==[b'0']and e[b'next']==e[b'requested_end']==[b'-1']
        assert e[b'status']==[b'end'] and int(e[b'nodes'][0])==a['native_visits']
        assert int(e[b'leaves'][0])==a['raw_leaves']
        zero=0; words={}
        for v in parse((D/'native-stdout.txt').read_bytes()):
            assert len(v)==n
            if not any(v):
                zero+=1
                continue
            lifted=list(map(int,(fmpz_mat([v])*A).entries()))
            q,t0=membership(lifted)
            if q<=cap:
                neg=[-x for x in lifted]
                assert tuple(lifted)not in words and tuple(neg)not in words
                assert membership(neg,q)[1]==-t0
                words[tuple(lifted)]=q; words[tuple(neg)]=q
        assert zero==1 and words=={tuple(x['word']):x['q']for x in a['through']}
        q=min(words.values())
        first=sorted(list(k)for k,x in words.items()if x==q)
        assert q==a['minimum_q']==independent['minimum_q']==cap
        assert first==independent['signed_firsts']==[x['word']for x in a['shell']]
        assert len(first)==len(words)==2 and candidate['word']in first
        smax=svp_limit(n,h.column[0]); assert q<=smax
        q0,t0=membership(candidate['word'],q)
        x=dict(format='hooiwagen.archived-closed-ball.v1',complete=True,hnf_sha=h.sha,rank=n,index=m,seed=s,
             cap=cap,squared_minimum=q,signed_shortest=len(first),signed_count=len(words),
             words=[list(k)for k in sorted(words)],grade_counts=dict(Counter(str(k)for k in words.values())),
             archived_result=dict(input_sha256=h.sha,rank=n,cap=cap,squared_minimum=q,nodes=a['native_visits'],complete=True),
             source_attainment=candidate,verified_lower_form=a['geometry'],full_frame_sha=a['full_frame_sha'],
             native_output_sha=a['native_stdout_sha'],native_stderr_sha=a['native_stderr_sha'],
             native_ns=a['native_cpu_ns'],native_cpu=a['native_cpu_rounded'],native_wall=a['native_wall_rounded'],
             independent_native_visits=independent['recursion_visits'],independent_cpu=independent['cpu'],
             organizer_svp_cutoff=smax,organizer_approx_cutoff=h.cutoff,witness_hnf_t0=t0,
             direct_source=load(D/'direct.json'),exact_queued_witness_in_shell=True)
        out=mins/f'{label}-closed-ball.json'; write(out,x)
        result=pin(out)
        original_id=pin(official)
        case_files=[pin(f,compressed=f.name=='native-stdout.txt') for f in sorted(D.iterdir())if f.is_file()]
        refs=[original_id,result,*extra,*case_files]
        vsha=sha(vector_text(candidate['word']).encode())
        seals.append(dict(domain='full_original_hnf',hnf_sha=h.sha,hnf_source=original_id,index=m,rank=n,seed=s,
            minimum_q=q,signed_shell=first,signed_shell_count=len(first),
            signed_shell_sha256=sha(canonical(first).encode()),witness=candidate['word'],witness_hnf_t0=t0,
            witness_sha=vsha,witness_entry_id=entry_id(h.sha,vsha),proved_through_cap=cap,
            witness_provenance='Direct organizer original checked byte for byte. Root-to-EOF lower-form proof and independent exact physical Gram replay agree on the complete signed first shell.',
            producer='Hooiwagen verified stock-free original basis and closed-ball native root traversal',
            proof_kind='archived_closed_ball',proof_scope='complete_signed_first_shell',
            proof_sources=[dict(id=z,selector=[])for z in dict.fromkeys(refs)]))
        t=dict(fixture=[n,m,s],hnf_sha=h.sha,minimum=q,cap=cap,organizer_svp=smax,prior_case_cpu=a['prior_cpu'],
               native_cpu=a['native_cpu_rounded'],native_wall=a['native_wall_rounded'],native_ns=a['native_cpu_ns'],
               native_nodes=a['native_visits'],independent_cpu=independent['cpu'],
               independent_nodes=independent['recursion_visits'],shell_size=len(first),proof_payload_sha=result)
        blob=(canonical(t)+'\n').encode()
        key=sha(blob); (evidence/(key+'.gz')).write_bytes(gzip.compress(blob,mtime=0))
        timing.append([label,'hooiwagen-stock-free/organizer-low-svp-four-exact-firsts',
            'Complete full original root cursor and signed shell; independent exact physical Gram replay matched.',
            a['raw_leaves'],a['native_cpu_rounded'],'Native rounded CPU and exact native CPU nanoseconds retained; prior acquisition and independent replay separately measured.',
            a['native_wall_rounded'],q,'',h.sha,f'../../evidence/{key}.gz',key])
        summary.append(t)
    (mins/'minima.jsonl').write_text(''.join(canonical(d)+'\n'for d in seals))
    write(mins/'sources.json',sources)
    with (times/'trials.csv').open('w',newline='')as f:
        csv.writer(f,lineterminator='\n').writerows(timing)
    with (mins/'cutoff-comments.csv').open('w',newline='')as f:
        csv.writer(f,lineterminator='\n').writerow(['fixture','hnf_sha','organizer_svp_cutoff','certified_minimum_q','excess','comment','proof_sha'])
    with TemporaryDirectory(prefix='organizer-four-minima-dry-run-')as d:
        db=Path(d)/'exact.sqlite3'
        counts=export_certified_minima(SUB,manifest_dir=mins,destination=db)
        assert counts=={'inputs':4,'certificates':4,'complete_shells':4,'shell_words':8}
        with sqlite3.connect(db)as c:
            assert c.execute('pragma integrity_check').fetchall()==[('ok',)]
            assert not c.execute('pragma foreign_key_check').fetchall()
    write(mins/'summary.json',dict(new_certificates=summary,newly_shorter_hall_research=[],
                                  counts=counts,archives_tied=4,sealing_cpu=process_time()-cpu,sealing_wall=monotonic()-wall))
    for folder in (mins,times):
        pinfile=folder/'SHA256SUMS'
        pinfile.write_text(''.join(f'{sha(p.read_bytes())}  {p.relative_to(folder)}\n'
                                  for p in sorted(folder.rglob('*'))if p.is_file()))
        print(folder.name,sha(pinfile.read_bytes()),flush=True)
    print(counts,flush=True)

if __name__=='__main__':main()
