"""Read organizer HNFs from the generator endpoint and pin active signed fixtures."""
import gzip,json,hashlib,sys,sqlite3
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path
from urllib.request import Request,urlopen
from urllib.parse import urlencode
D=Path(__file__).resolve().parent
ROOT=next(p for p in D.parents if (p/'hooiwagen-benchmarks').is_dir())
R=ROOT/'hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt/submissions'
sys.path.insert(0,str(R))
from verification import Basis,wire_bytes
URL='https://www.latticechallenge.org/ideallattice-challenge/generator.php'
sha=lambda x:hashlib.sha256(x).hexdigest()

def one(row):
    fields={'dimension':str(row['index']),'seed':str(row['seed']),'sent':'true'}
    req=Request(URL,data=urlencode(fields).encode(),headers={'User-Agent':'Mozilla/5.0'})
    with urlopen(req,timeout=20)as reply:
        raw=reply.read()
        seen=reply.headers.get_content_type()
        status=reply.status
    B=Basis.read(raw)
    assert [B.rank,B.index,B.seed,B.sha]==[row['rank'],row['index'],row['seed'],row['hnf_sha']]
    old=wire_bytes(R/'inputs'/f"{row['hnf_sha']}.hnf.gz")
    assert raw==old and status==200
    assert B.verify(row['vector'],row['eligible_q'])==(row['eligible_q'],row['t0'])
    path=D/'direct'/f'{B.sha}.hnf.gz'
    path.write_bytes(gzip.compress(raw,mtime=0))
    return dict(fixture=[B.rank,B.index,B.seed],file=str(path.relative_to(D)),method='Read organizer lattice generator for exact index and seed',
         hnf_sha=B.sha,source_url=URL,generator_fields=fields,observed=datetime.now(timezone.utc).isoformat(),
         content_type=seen,http_status=status,download_bytes=len(raw),byte_match_active_registry=True,
         source_word_q=row['eligible_q'])

def main():
    (D/'direct').mkdir()
    src=(D/'queued.json').read_bytes()
    exact=json.loads(src)
    with ThreadPoolExecutor(max_workers=3)as p:
        cases=list(p.map(one,exact['roster']))
    (D/'direct-source.json').write_text(json.dumps(dict(queued_sha=sha(src),source_program_sha=sha(Path(__file__).read_bytes()),cases=cases),indent=2)+'\n')
    print([tuple(v['fixture'])+(v['source_word_q'],)for v in cases])
if __name__=='__main__':main()
