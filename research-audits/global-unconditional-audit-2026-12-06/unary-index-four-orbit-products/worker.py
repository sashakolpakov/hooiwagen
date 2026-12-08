"""One startup-charged stage inside the known outer process group."""
import json,sys,time,traceback
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
def read(p):return json.loads(p.read_text())
def ref(p):return dict(path=p.name,sha256=digest(p))
def main():
    started=time.monotonic();phase=sys.argv[1];assert phase in ('prepare','controls','directions','readout')
    panel=read(ROOT/'panel.json');ph=digest(ROOT/'panel.json');inputs={};count=0
    import exact as e
    def envelope(result):return dict(panel_sha256=ph,source_sha256=panel['source']['sha256'],phase=phase,inputs=dict(inputs),
                                     max_recorded_numeric_bits=e.bits(result),result=e.encode(result))
    def publish(name,result):
        p=RUN/name;record=envelope(result);write(p,record)
        return dict(**ref(p),max_recorded_numeric_bits=record['max_recorded_numeric_bits'])
    def checkpoint(result):
        nonlocal count
        publish(f'checkpoint_{phase}_{count:04d}.json',result);count+=1
    def load(name):
        p=RUN/name;inputs[name]=digest(p);record=read(p);assert record['panel_sha256']==ph
        assert record['source_sha256']==panel['source']['sha256'];return record
    try:
        for item in panel['bindings']:assert digest(ROOT/item['path'])==item['sha256']
        assert digest(ROOT/panel['source']['path'])==panel['source']['sha256']
        if phase=='prepare':
            from prepare import prepare
            result=prepare(panel)
        elif phase=='controls':
            preparation=load('prepare.json');assert preparation['status']=='completed'
            from controls import run
            result=run(panel,preparation['result']['roots'],lambda item:publish(f"control_{item['index']}.json",item))
        elif phase=='directions':
            preparation=load('prepare.json');controls=load('controls.json')
            assert preparation['status']==controls['status']=='completed' and controls['result']['status']=='PASS'
            assert controls['result']['completed_indices']==list(range(4))
            for item in controls['result']['records']:
                assert digest(RUN/item['path'])==item['sha256'];control=load(item['path']);assert control['result']['status']=='PASS'
            from solver import directions
            result=directions(preparation['result'],lambda item:publish(f"offer_{item['index']:03d}.json",item),
                              lambda item:publish(f"row_{item['index']:03d}.json",item),checkpoint)
        else:
            authorization=read(RUN/'readout_authorization.json')
            assert authorization['panel_sha256']==ph and authorization['source_sha256']==panel['source']['sha256']
            assert authorization['all_offers']==36
            for name,sha in authorization['inputs'].items():assert digest(RUN/name)==sha
            inputs['readout_authorization.json']=digest(RUN/'readout_authorization.json')
            preparation=load('prepare.json');controls=load('controls.json');directions=load('directions.json')
            assert preparation['status']==controls['status']==directions['status']=='completed'
            assert controls['result']['status']=='PASS' and controls['result']['completed_indices']==list(range(4))
            d=directions['result'];number=d['dictionary']['retained_count']
            assert d['dictionary']['offer_count']==36 and len(d['dictionary']['offers'])==36
            assert d['completed_rows']==list(range(number)) and d['unstarted_rows']==[] and authorization['retained_count']==number
            rows=[]
            for item in d['rows']:
                assert digest(RUN/item['path'])==item['sha256'];rows.append(load(item['path'])['result'])
            assert len(rows)==number and [r['index'] for r in rows]==list(range(number))
            from solver import finish
            result=finish(preparation['result'],rows,checkpoint)
        record=dict(status='completed',**envelope(result))
    except BaseException as exc:
        traceback.print_exc();record=dict(status='failed',panel_sha256=ph,source_sha256=panel['source']['sha256'],phase=phase,
                                         inputs=dict(inputs),error=repr(exc))
    record.update(checkpoint_count=count,internal_seconds=time.monotonic()-started)
    write(RUN/(phase+'.json'),record);return 0 if record['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
