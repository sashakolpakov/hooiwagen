"""Separate power/readout processes with immutable rows and checkpoints."""
import json,sys,time,traceback
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
def read(p):return json.loads(p.read_text())

def main():
    started=time.monotonic();mode=sys.argv[1];panel=read(ROOT/'panel.json');panelhash=digest(ROOT/'panel.json')
    if mode=='controls':
        from controls import run
        try:record=dict(status='completed',result=run())
        except BaseException as exc:traceback.print_exc();record=dict(status='failed',error=repr(exc))
        path=RUN/'controls.json'
    else:
        from solver import acquire_powers,readout
        index=int(sys.argv[2]);data=panel['cases'][index];source=panel['source_cases'][index];count=[0]
        priorpath=ROOT/source['path'];assert digest(priorpath)==source['sha256'];prior=read(priorpath)['result']
        path=RUN/f'{mode}_case_{index}.json';authorization=None
        def checkpoint(result):
            k=count[0];count[0]+=1
            write(RUN/f'{mode}_checkpoint_{index}_{k:04d}.json',dict(input_index=index,mode=mode,
                  panel_sha256=panelhash,source_case_sha256=source['sha256'],authorization_sha256=authorization,result=result))
        def row_writer(k,result):
            target=RUN/f'power_row_{index}_{k:03d}.json'
            write(target,dict(input_index=index,row_index=k,panel_sha256=panelhash,
                              source_case_sha256=source['sha256'],result=result))
            return dict(path=target.name,sha256=digest(target))
        try:
            if mode=='power':result=acquire_powers(data,prior,row_writer,checkpoint)
            else:
                assert mode=='readout';auth=read(RUN/'readout_authorization.json');authorization=digest(RUN/'readout_authorization.json')
                assert auth['score_tests']==120 and len(auth['powers'])==2
                assert auth['panel_sha256']==panelhash and auth['controls_sha256']==digest(RUN/'controls.json')
                for entry in auth['powers']:
                    target=RUN/entry['path'];assert digest(target)==entry['sha256'];pr=read(target)
                    assert pr['status']=='completed' and pr['result']['power_phase_complete']
                    for row in pr['result']['power_rows']:assert digest(RUN/row['path'])==row['sha256']
                power_result=read(RUN/f'power_case_{index}.json')['result']
                result=readout(data,prior,power_result,checkpoint)
            record=dict(status='completed',input_index=index,mode=mode,result=result,checkpoint_count=count[0])
        except BaseException as exc:
            traceback.print_exc();record=dict(status='failed',input_index=index,mode=mode,error=repr(exc),checkpoint_count=count[0])
        record.update(source_case_sha256=source['sha256'],authorization_sha256=authorization)
    record.update(panel_sha256=panelhash,internal_seconds=time.monotonic()-started)
    write(path,record);return 0 if record['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
