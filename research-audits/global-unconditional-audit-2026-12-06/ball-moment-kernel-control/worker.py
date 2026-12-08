import subprocess,sys,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();records=[]
    for name in ('calculate','check_independent'):
        tick=time.perf_counter();p=subprocess.run([sys.executable,'-B',str(HERE/(name+'.py'))],cwd=HERE,text=True,capture_output=True)
        record=dict(name=name,returncode=p.returncode,seconds=time.perf_counter()-tick,stdout=p.stdout,stderr=p.stderr)
        records.append(record);write(HERE/'run'/(name+'_process.json'),record)
    passed=all(x['returncode']==0 for x in records)
    write(HERE/'run/completion.json',dict(status='PASS' if passed else 'FAIL',processes=records,seconds=time.perf_counter()-started))
    return int(not passed)
if __name__=='__main__':raise SystemExit(main())
