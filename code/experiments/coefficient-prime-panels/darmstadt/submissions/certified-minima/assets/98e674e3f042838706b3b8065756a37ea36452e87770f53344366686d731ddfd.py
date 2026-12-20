"""One calibrated and guarded rank48 full traversal after the neighboring receipts closed."""
import os
from pathlib import Path
from flint import fmpz_mat
from preflight import D,O,WORKER,PIN,read,save,sha,shape,rows
from price_affine import cursor
import run

def main():
    assert os.getpriority(os.PRIO_PROCESS,0)==19 and sha(WORKER.read_bytes())==PIN
    main=read(D/'plan.json')
    tight=read(D/'48-tariff.json')
    assert not tight['gate'] and len(read(D/'finished/summary.json')['cases'])==13
    done=[read(D/'finished'/i/'result.json')for i in ('44-92-0','46-47-0')]
    assert all(a['complete']for a in done)
    assert done[0]['visited']==35143564 and done[1]['visited']==71747821
    base,=(x for x in main['bounded_cases']if x['name']=='48-144-0')
    P=O/base['chosen']['path']
    frame=P.read_bytes()
    assert sha(frame)==base['chosen']['basis_sha']
    G=shape(fmpz_mat(rows(frame)),base['known_attained']['q'])
    assert G.digest()==base['geometry']
    bound=3300000000
    native=G.wire(bound)
    cur=(cursor(())+cursor(None)).encode()
    dest=D/'ready'/base['name'];dest.mkdir()
    (dest/'frame.basis').write_bytes(frame)
    (dest/'bounds.txt').write_bytes(native)
    (dest/'cursor.txt').write_bytes(cur)
    updated=dict(base)
    updated.update(descriptors_present=True,node_allowance=bound,descriptor_sha=sha(native),cursor_sha=sha(cur))
    save(D/'48-calibrated-guard.json',dict(case=updated,formal_tariff=tight['new_bound'],
         calibration=[dict(fixture=v['fixture'],nodes=v['visited'],cpu=v['clock_cpu'])for v in done],
         policy='Guards are allowances. Only native root-to-EOF completion establishes a full certificate.'))
    r=run.call(updated)
    assert r['hnf']==base['hnf_sha']
if __name__=='__main__':main()
