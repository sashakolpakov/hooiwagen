"""Freeze, generate the presentation, decode in a public-only directory, then open the reference."""
import ast,gzip,hashlib,json,resource,signal,subprocess,sys,tempfile,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,d):
    with p.open('x') as out:json.dump(d,out,indent=2);out.write('\n')
def main():
    stage=sys.argv[1];files=[HERE/x for x in ('fixture.py','runner.py','select.gp','PROTOCOL.md')]+[ROOT/'experiments'/x for x in ('nonfree_class_data.json','nonfree_class.py','nonfree_indecomposable.py')]
    doc=dict(source_sha256={p.name:sha(p) for p in files},n=32,p=193,Wcap=193,H='1+193*2^256',seed=20261206,seconds_per_stage=60,nodes_all_submodules=2000000)
    man=HERE/'manifest.json'
    if stage=='freeze':save(man,doc);print(sha(man));return
    assert doc==json.loads(man.read_text())
    if stage=='generate':
        def stop(s,f):raise TimeoutError('generation deadline')
        signal.signal(signal.SIGALRM,stop);signal.alarm(60)
        from fixture import generate
        start=time.monotonic()
        try: info=generate()
        except Exception as e:save(HERE/'generation-error.json',dict(error=repr(e)));raise
        signal.alarm(0);info['seconds']=time.monotonic()-start;save(HERE/'input.json',info);print(info);return
    if stage=='select':
        raw=gzip.decompress((HERE/'public.gp.gz').read_bytes())
        assert hashlib.sha256(raw).hexdigest()==json.loads((HERE/'input.json').read_text())['public_sha256']
        code=(HERE/'select.gp').read_bytes()+raw+b'\niferr(selectall(G,J,h,193),E,print("FAILURE ",E);quit(1));quit;\n'
        def bound():resource.setrlimit(resource.RLIMIT_FSIZE,(8<<20,8<<20))
        start=time.monotonic()
        with tempfile.TemporaryDirectory() as d,(HERE/'selector.stdout').open('xb') as out,(HERE/'selector.stderr').open('xb') as err:
            try:
                p=subprocess.run(['gp','-fq','-s','512000000'],input=code,cwd=d,stdout=out,stderr=err,timeout=60,preexec_fn=bound)
                state=dict(exit=p.returncode,timeout=False)
            except subprocess.TimeoutExpired:state=dict(exit=None,timeout=True)
        state['seconds']=time.monotonic()-start;save(HERE/'timing.json',state);print(state);return
    assert stage=='audit';audit()
def audit():
    ref=json.loads((HERE/'private-check.json').read_text());state=json.loads((HERE/'timing.json').read_text())
    tags={};errors=[]
    for line in (HERE/'selector.stdout').read_text().splitlines():
        try:
            tag,value=line.split(' ',1);tags.setdefault(tag,[]).append(ast.literal_eval(value))
        except (SyntaxError,ValueError):errors.append(line)
    words=tags.get('WORD',[]);observed={tuple(v[-1]) for v in words};expected={tuple(v) for v in ref['expected_words']}
    keys={tuple(k[-1]) for k in tags.get('CLASS',[])};hits={tuple(row[2]) for row in words}
    stderr=(HERE/'selector.stderr').stat().st_size
    complete=state['exit']==0 and not state['timeout'] and bool(tags.get('DONE')) and not stderr
    out=dict(status='complete' if complete else 'incomplete',selector=state,markers={k:len(v) for k,v in tags.items()},unparsed=errors,stderr_bytes=stderr,
             baseline=tags.get('BASELINE',[]),index_matches=tags['INDEX'][0][1]==ref['index'] if tags.get('INDEX') else None,
             class_total=tags.get('CLASS_TOTAL',[]),positive_site_dimensions=[v for v in tags.get('SITE',[]) if v[2]],
             terminal_ledger=tags.get('DONE',[]),groups_started=tags.get('GROUP',[]),groups_priced=tags.get('PRICED',[]),
             nonintegral_rejections=tags.get('REJECT_NONINTEGRAL',[]),distinct_qualifying_classes=len(keys),distinct_returned_classes=len(hits),
             declared_classes_without_word=len(keys-hits) if complete else None,distinct_words=len(observed),nonreference_words=len(observed-expected),
             unrecovered_reference_words=len(expected-observed),all_returned_cyclic_orders=sorted({r[1] for r in words}),
             complete_shell_equal=observed==expected if complete else None)
    if complete:out['predictions_match']=out['index_matches'] and len(keys)==385 and len(out['groups_started'])<=3 and out['complete_shell_equal'] and out['all_returned_cyclic_orders']==[193]
    save(HERE/'results.json',out);print({k:out[k] for k in ('status','class_total','distinct_words','complete_shell_equal','index_matches')})
if __name__=='__main__':main()
