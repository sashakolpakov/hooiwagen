"""Child-free exact preparation and original-word readout stages."""
import json,os,sys,tempfile,time,traceback
from pathlib import Path
import exact as e
from record_io import digest,write
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
def text_exclusive(path,text):
    fd,name=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
    with os.fdopen(fd,'w') as f:f.write(text);f.flush();os.fsync(f.fileno())
    os.link(name,path);os.unlink(name)
def main():
    begun=time.monotonic();phase=sys.argv[1];assert phase in ('prepare','readout');panel=json.loads((ROOT/'panel.json').read_text());ph=digest(ROOT/'panel.json')
    try:
        if phase=='prepare':
            from prepare import prepare_case,parameters
            cases=[]
            for data in panel['cases']:
                case=prepare_case(data);cases.append(e.encode(case));write(RUN/f"prepare_case_{data['index']}.json",e.encode(dict(panel_sha256=ph,result=case)))
            text_exclusive(RUN/'parameters.txt',parameters(cases,panel));out=dict(status='COMPLETE',panel_sha256=ph,cases=cases,parameters_sha256=digest(RUN/'parameters.txt'),seconds=time.monotonic()-begun)
            out['max_recorded_numeric_bits']=e.bits(out);write(RUN/'preparation.json',e.encode(out))
        else:
            from readout import readout
            pp=RUN/'preparation.json';bp=RUN/'backend_result.json';out=readout(panel,json.loads(pp.read_text()),json.loads(bp.read_text()),RUN,ph,digest(pp),digest(bp));write(RUN/'readout.json',out)
        return 0
    except Exception as exc:
        write(RUN/f'{phase}_failure.json',dict(status='FAIL',phase=phase,error=repr(exc),traceback=traceback.format_exc(),seconds=time.monotonic()-begun));return 2
if __name__=='__main__':raise SystemExit(main())
