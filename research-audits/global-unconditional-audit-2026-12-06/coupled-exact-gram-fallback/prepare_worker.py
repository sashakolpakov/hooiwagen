"""Fresh exact square completion in the saved basis; deliberately no LLL."""
import json,subprocess,sys,time,traceback
from pathlib import Path
from common import *
from record_io import write

def main():
    started=time.perf_counter();out=Path(sys.argv[1]);record={'status':'PARTIAL'}
    try:
        bindings();data=load(HERE/'input.json');g,j,u,h,c=validate_input(data)
        script='h='+literal(h)+';t=qfgaussred(h);d=matsize(h)[1];print("tri=",vector(d,i,vector(d,j,Str(t[i,j]))));\n'
        (out/'prepare_generated.gp').write_text(script)
        remaining=max(0.001,5-(time.perf_counter()-started))
        gp_start=time.perf_counter();p=subprocess.run(['gp','-fq','-s','512000000'],input=script,text=True,capture_output=True,timeout=remaining)
        (out/'prepare_gp.stdout').write_text(p.stdout);(out/'prepare_gp.stderr').write_text(p.stderr)
        record['gp_process']={'returncode':p.returncode,'seconds':time.perf_counter()-gp_start}
        assert p.returncode==0 and not p.stderr.strip(),p.stderr
        vals=[json.loads(line[4:]) for line in p.stdout.splitlines() if line.startswith('tri=')]
        assert len(vals)==1;tri=vals[0];verify_completion(h,tri)
        prepared=dict(status='PASS',G=g,J=j,U=u,H=h,grid=c,tri=tri,initial_best=data['incumbent'],
            initial_word=data['witness'],lower=data['lower_bound'],input_sha256=sha(HERE/'input.json'),
            saved_basis_reused=True,lll_rerun=False,saved_lll_conditions=data['saved_lll_conditions'],
            seconds=time.perf_counter()-started)
        write(out/'prepare.json',prepared)
        record.update(status='PASS',prepare_sha256=sha(out/'prepare.json'))
    except subprocess.TimeoutExpired as exc:
        record.update(reason='preparation process time limit',exception=repr(exc))
        for name,value in [('prepare_gp.stdout',exc.stdout),('prepare_gp.stderr',exc.stderr)]:
            if value is not None:(out/name).write_bytes(value if isinstance(value,bytes) else value.encode())
    except Exception as exc:record.update(reason=repr(exc),traceback=traceback.format_exc())
    record['seconds']=time.perf_counter()-started;write(out/'prepare_record.json',record)
    return int(record['status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
