"""Run the frozen exact scalar certificate panel; print without overwriting."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from time import perf_counter
from certificate import unsigned,signed,serialize,verify

def main():
    rows=[]
    for bits in (1,2,4,8,16,32,64):
        top=(1<<bits)-1
        for target in (F(-1,3),F(1,3),F(top,2),F(top//3)+F(1,3),F(top)+F(1,3),F(0),F(top)):
            for signed_mode in (False,True):
                started=perf_counter();result=(signed if signed_mode else unsigned)(bits,target)
                record=dict(bits=bits,target=str(target),signed=signed_mode,status=result['status'])
                if result['status']=='refuted':
                    cert=result['certificate'];record.update(verify(bits,target,cert,signed_mode))
                    artifact=serialize(cert);blob=json.dumps(artifact,sort_keys=True).encode()
                    record['certificate_sha256']=sha256(blob).hexdigest()
                    if bits<=8:record['certificate']=artifact
                else:
                    value=result['magnitude']*(-1 if result.get('sign',0) else 1)
                    assert value==target and 0<=result['magnitude']<=top
                if bits<=4:
                    values={sum((1<<i)*v for i,v in enumerate(word)) for word in product((0,1),repeat=bits)}
                    if signed_mode:values|={-v for v in values}
                    assert (target in values)==(result['status']=='feasible')
                    record['exhaustive_truth']='PASS'
                record['seconds']=perf_counter()-started;rows.append(record)
    here=Path(__file__).resolve().parent
    print(json.dumps(dict(cases=len(rows),all_checks='PASS',records=rows,
          source_sha256={name:sha256((here/name).read_bytes()).hexdigest()
                         for name in ('certificate.py','check.py','PROTOCOL.md')}),indent=2))

if __name__=='__main__': main()
