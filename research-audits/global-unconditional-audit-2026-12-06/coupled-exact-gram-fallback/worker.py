"""Bounded exact search; original-coordinate checkpoints survive hard stops."""
import json,shlex,subprocess,sys,time,traceback
from pathlib import Path
from common import *
from record_io import write,read

def checked_checkpoint(path,g):
    checkpoint=read(path)
    if checkpoint is None:return None
    assert isinstance(checkpoint,list) and len(checkpoint)==5
    best,w,counts,digest,history=checkpoint;word(g,best,w)
    assert 34<=best<=45 and len(counts)==len(COUNTERS)
    assert all(type(x) is int and x>=0 for x in counts) and counts[0]<=1000000
    assert type(digest) is int and 0<=digest<2**61-1
    previous=46
    for event in history:
        assert len(event)==4 and 0<event[0]<=counts[0] and event[1]<previous
        word(g,event[1],event[2]);previous=event[1]
    assert len(history)==counts[7]
    if history:assert history[-1][1:3]==[best,w]
    return checkpoint

def main():
    started=time.perf_counter();out=Path(sys.argv[1]);record={'process_status':'PARTIAL','status':'UNKNOWN','lower_bound':34,'upper_bound':45}
    g=None
    try:
        bindings();data=load(HERE/'input.json');g,j,u,h,c=validate_input(data)
        prep=load(out/'prepare.json');assert prep['status']=='PASS' and prep['input_sha256']==sha(HERE/'input.json')
        assert [prep[x] for x in ('G','J','U','H','grid')]==[g,j,u,h,c]
        verify_completion(h,prep['tri']);word(g,prep['initial_best'],prep['initial_word'])
        record.update(preparation_sha256=sha(out/'prepare.json'),input_sha256=sha(HERE/'input.json'))
        initial=[prep['initial_best'],prep['initial_word'],[0]*9,1,[]]
        write(out/'search_checkpoint.json',initial)
        soft=max(0,int(1000*(30-(time.perf_counter()-started)))-250)
        assignments={'d':str(len(g)),'original':literal(g),'h':literal(h),'basis':literal(u),
            'tri':literal(prep['tri']),'grid':str(c),'best':str(prep['initial_best']),
            'winner':json.dumps(prep['initial_word'])+'~','lower':str(prep['lower']),
            'node_limit':'1000000','soft_ms':str(soft),
            'checkpoint_temp':json.dumps(str(out/'search_checkpoint.pending')),
            'checkpoint_move':json.dumps('/bin/mv -f '+shlex.quote(str(out/'search_checkpoint.pending'))+' '+shlex.quote(str(out/'search_checkpoint.json')))}
        script='\n'.join(k+'='+v+';' for k,v in assignments.items())+'\n'+(HERE/'search.gp').read_text()
        (out/'search_generated.gp').write_text(script)
        gp_started=time.perf_counter();timeout=False
        with (out/'search_gp.stdout').open('w') as stdout,(out/'search_gp.stderr').open('w') as stderr:
            try:
                process=subprocess.run(['gp','-fq','-s','512000000'],input=script,text=True,stdout=stdout,stderr=stderr,
                    timeout=max(.001,30-(time.perf_counter()-started)))
                returncode=process.returncode
            except subprocess.TimeoutExpired:timeout=True;returncode=None
        record['gp_process']={'seconds':time.perf_counter()-gp_started,'returncode':returncode,'timed_out':timeout}
        checkpoint=checked_checkpoint(out/'search_checkpoint.json',g);record['checkpoint']=checkpoint
        if checkpoint is not None:record.update(upper_bound=checkpoint[0],witness=checkpoint[1])
        if timeout:record['reason']='external GP time limit'
        else:
            output=(out/'search_gp.stdout').read_text();errors=(out/'search_gp.stderr').read_text()
            assert returncode==0 and not errors.strip(),errors
            vals=[json.loads(line[7:]) for line in output.splitlines() if line.startswith('result=')]
            assert len(vals)==1;payload=vals[0];assert len(payload)==8
            code,best,w,counts,digest,frontier,history,gp_ms=payload
            assert code in (0,1,2,3) and checkpoint==[best,w,counts,digest,history]
            word(g,best,w);assert 34<=best<=45
            assert (not frontier)==(code==0)
            if code==3:assert best==34
            exact=code in (0,3)
            record.update(process_status='PASS',status='EXACT' if exact else 'UNKNOWN',
                lower_bound=best if exact else 34,upper_bound=best,minimum=best if exact else None,witness=w,
                payload=payload,counts=dict(zip(COUNTERS,counts)),stop_code=code,
                search_complete=code==0,reason=['strict ball exhausted','node budget','soft time limit','inherited lower reached'][code],
                tree_verified=False)
    except Exception as exc:record.update(reason=repr(exc),traceback=traceback.format_exc())
    finally:
        if g is not None:
            try:
                cp=checked_checkpoint(out/'search_checkpoint.json',g)
                if cp is not None:record.update(checkpoint=cp,upper_bound=cp[0],witness=cp[1])
            except Exception as exc:record['checkpoint_error']=repr(exc)
        record['seconds']=time.perf_counter()-started;write(out/'producer.json',record)
    return int(record['process_status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
