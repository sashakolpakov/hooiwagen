"""One isolated stage in the outer known process group; no retries."""
import json,sys,time,traceback
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
def read(p):return json.loads(p.read_text())
def ref(p):return dict(path=p.name,sha256=digest(p))
def main():
    started=time.monotonic();phase=sys.argv[1];assert phase in ('prepare','native','gates','readout')
    panel=read(ROOT/'panel.json');ph=digest(ROOT/'panel.json');inputs={};count=0
    import exact as e
    def envelope(result):return dict(panel_sha256=ph,source_sha256=panel['source']['sha256'],phase=phase,inputs=dict(inputs),
                                     max_recorded_numeric_bits=e.bits(result),result=e.encode(result))
    def publish(name,result):
        p=RUN/name;write(p,envelope(result));return ref(p)
    def checkpoint(result):
        nonlocal count
        publish(f'checkpoint_{phase}_{count:04d}.json',result);count+=1
    def load(name):
        p=RUN/name;inputs[name]=digest(p);record=read(p);assert record['panel_sha256']==ph
        return record
    try:
        for item in panel['bindings']:assert digest(ROOT/item['path'])==item['sha256']
        assert digest(ROOT/panel['source']['path'])==panel['source']['sha256']
        if phase=='prepare':
            from prepare import prepare
            prior=read(ROOT/panel['source']['path'])['result'];result=prepare(panel,prior)
        elif phase=='native':
            prepared=load('prepare.json');assert prepared['status']=='completed'
            from native import reduce
            result=reduce(prepared['result'],lambda item:publish('native_return.json',item))
        elif phase=='gates':
            prepared=load('prepare.json');native=load('native.json')
            assert prepared['status']==native['status']=='completed'
            raw=load('native_return.json');assert raw['result']==native['result']
            from solver import validate_native,rows
            certificate=validate_native(prepared['result'],native['result']);certref=publish('native_certificate.json',certificate)
            inputs['native_certificate.json']=certref['sha256']
            from controls import run
            controls=[]
            control_summary=run(prepared['result']['roots'],lambda item:controls.append(publish(f"control_{item['index']}.json",item)))
            control_summary['records']=controls;controlref=publish('controls.json',control_summary);inputs['controls.json']=controlref['sha256']
            result=rows(prepared['result'],certificate,lambda item:publish(f"row_{item['index']:03d}.json",item),checkpoint)
            result.update(native_certificate=certref,controls=controlref,raw_buffer_equal=certificate['raw_buffer_equal'])
        else:
            auth=read(RUN/'readout_authorization.json');assert auth['panel_sha256']==ph
            assert auth['source_sha256']==panel['source']['sha256'] and auth['all_rows']==32
            for name,sha in auth['inputs'].items():assert digest(RUN/name)==sha
            inputs['readout_authorization.json']=digest(RUN/'readout_authorization.json')
            prepared=load('prepare.json');gates=load('gates.json');controls=load('controls.json')
            assert prepared['status']==gates['status']=='completed' and controls['result']['status']=='PASS'
            assert gates['result']['completed_indices']==list(range(32)) and gates['result']['unstarted_indices']==[]
            records=[]
            for item in gates['result']['rows']:
                assert digest(RUN/item['path'])==item['sha256'];records.append(load(item['path'])['result'])
            assert len(records)==32
            from solver import finish
            result=finish(prepared['result'],records,checkpoint)
        record=dict(status='completed',**envelope(result))
    except BaseException as exc:
        traceback.print_exc();record=dict(status='failed',panel_sha256=ph,source_sha256=panel['source']['sha256'],phase=phase,inputs=dict(inputs),error=repr(exc))
    record.update(checkpoint_count=count,internal_seconds=time.monotonic()-started)
    write(RUN/(phase+'.json'),record);return 0 if record['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
