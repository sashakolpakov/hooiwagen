"""Frozen field-phase selection, validation after closing all public ledgers."""
import ast,contextlib,gzip,hashlib,json,signal,subprocess,sys,time,traceback
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from flint import fmpq_mat,fmpz_mat,nmod_mat,nmod_poly
from phase import Local,build,nonzero
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
OUT=HERE/'data'
TAG='odd-phase-pair-v1-2026-12-06'
CASES=[('historical-16-3',16,3,None),('historical-16-11',16,11,None),('historical-32-3',32,3,None)]
CASES += [(f'fresh-{n}-{seed}',n,3,seed) for n,prefix in [(16,202612061600),(32,202612063200)] for seed in range(prefix+1,prefix+4)]
CATEGORIES=('first_raw','admitted','both_raw','pair','monomial')
GP=(HERE/'fixture.gp').read_text()
BASE='check(ok,msg)=if(!ok,error(msg));\n'
def sha(data):return hashlib.sha256(data).hexdigest()
def save(path,records):
    raw=json.dumps(records,separators=(',',':')).encode()+b'\n'
    if path.suffix=='.gz':raw=gzip.compress(raw,mtime=0)
    with path.open('xb') as f:f.write(raw)
def load(path):
    raw=path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix=='.gz' else raw)
def matrix(a):return '['+';'.join(','.join(map(str,row)) for row in a)+']'
def gp(code,expr,cap):
    q=subprocess.run(['gp','-q','-f','-s','768000000'],input=code+'\niferr('+expr+',err,print("ERROR ",err);quit(1));quit;\n',text=True,capture_output=True,timeout=cap,cwd=ROOT)
    if q.returncode or q.stderr:raise RuntimeError((q.returncode,q.stdout[-1000:],q.stderr[-1000:]))
    rec={}
    for line in q.stdout.splitlines():
        if line.startswith('native_fixture '):continue
        key,raw=line.split(' ',1);rec[key]=ast.literal_eval(raw)
    return rec
@contextlib.contextmanager
def limit(seconds):
    def expired(sig,frame):raise TimeoutError(f'{seconds}s stage deadline')
    old=signal.signal(signal.SIGALRM,expired);signal.setitimer(signal.ITIMER_REAL,seconds)
    try:yield
    finally:signal.setitimer(signal.ITIMER_REAL,0);signal.signal(signal.SIGALRM,old)
def random_u(n,seed):
    rejected=[];ring=nmod_poly([1]+[0]*(n-1)+[1],3)
    for attempt in range(100000):
        coeff=[];skip=0;block=0
        while len(coeff)<n:
            raw=hashlib.sha256(f'{TAG}/u/{seed}/{attempt}/{block}'.encode()).digest();block+=1
            for b in raw:
                if b==255:skip+=1;continue
                coeff.append(b%3)
                if len(coeff)==n:break
        if ring.gcd(nmod_poly(coeff,3)).degree()==0:return coeff,rejected,skip
        rejected.append([coeff,skip])
    raise RuntimeError('unit rejection limit')
def prepare(case):
    name,n,p,seed=case
    old=(ROOT/'experiments/one_word_lll_selector.gp').read_text().split('iferr(selector(),err,')[0]
    assert 'fresh32()=' in old and 'iferr(selector(),' not in old
    if seed is None:
        expr=f'fixture({p})' if n==16 else 'fresh32()';sampler=None
    else:
        coeff,rejected,skip=random_u(n,seed)
        expr=f'freshphase({n},{coeff})'
        sampler=dict(accepted=coeff,rejected=rejected,accepted_byte_rejections=skip)
    ans=gp(old+'\n'+GP,f'emit({expr},{p})',15)
    public={key:ans[key] for key in ('G','J')}
    save(OUT/(name+'.public.json.gz'),public)
    save(OUT/(name+'.sealed.json.gz'),dict(N=ans['SEALED'],sampler=sampler))
    return public
def priced(Q,loc,label):
    p,key=label;st=time.monotonic()
    try:
        with limit(2):
            E=loc[p].eqs(key)
            out=gp(BASE+GP,f'price({matrix(Q)},{matrix(E)},{p})',2)['ROOTS']
        return dict(label=label,status='complete',signed_roots=out[0],rank=out[1],frame=bool(out[2]),signed_length_one=out[3],seconds=time.monotonic()-st)
    except Exception as e:
        return dict(label=label,status='timeout' if isinstance(e,(TimeoutError,subprocess.TimeoutExpired)) else 'error',reason=repr(e),seconds=time.monotonic()-st)
def serial(menus):
    return {name:[[p,key,num,first] for (p,key),(num,first) in tab.items()] for name,tab in menus.items()}
def select_public(pub,info):
    menus={k:{} for k in CATEGORIES};counts={str(p):Counter() for p in (3,11)}
    info.update(stage='public generation',work=counts);st=time.monotonic()
    try:
        with limit(90):
            data=gp(BASE+GP,'reducepub('+matrix(pub['G'])+','+matrix(pub['J'])+')',90)
            loc=build(data,menus,counts,lambda i:info.update(last_pair_first_column_one_based=i+1))
    finally:
        info['generation_seconds']=time.monotonic()-st
        info['sizes']={a:len(b) for a,b in menus.items()}
        info['ledger']=serial(menus)
    info['stage']='public root pricing'
    baseline=list(dict.fromkeys([*menus['admitted'],*menus['both_raw']]))
    new=[lab for lab in menus['pair'] if lab not in menus['both_raw']]
    info['distinct_pair_outside_both_raw']=len(new)
    info['selected_root_queries']={'baseline':[priced(data['Q'],loc,k) for k in baseline[:4]],'pair_only':[priced(data['Q'],loc,k) for k in new[:4]]}
    info['unpriced']={'baseline':max(len(baseline)-4,0),'pair_only':max(len(new)-4,0)}
    info['LLL_column_energies']=[v[i] for i,v in enumerate(data['Q'])]
    return data
def run_case(case):
    name=case[0];start=time.monotonic();info=dict(id=name,status='incomplete',stage='fixture preparation')
    try:
        with limit(15):pub=prepare(case)
        info['prepare_seconds']=time.monotonic()-start
        data=select_public(pub,info)
        save(OUT/(name+'.reduced.json.gz'),data)
        info.update(status='complete',stage='selection and pricing done')
    except Exception as exc:
        info.update(status='timeout' if isinstance(exc,(TimeoutError,subprocess.TimeoutExpired)) else 'error',reason=repr(exc),traceback=traceback.format_exc())
    info['seconds']=time.monotonic()-start
    save(OUT/(name+'.selection.json.gz'),info)
    return dict(id=name,status=info['status'],seconds=info['seconds'])
def evaluate(case):
    name,n,p,seed=case
    record=load(OUT/(name+'.selection.json.gz'))
    s={k:v for k,v in record.items() if k!='ledger'}
    if record['status']!='complete':return s
    st=time.monotonic()
    try:
        with limit(15):
            data=load(OUT/(name+'.reduced.json.gz'))
            sealed=load(OUT/(name+'.sealed.json.gz'))
            N,den=(fmpq_mat(fmpz_mat(data['U'])).inv()*fmpz_mat(sealed['N'])).numer_denom()
            assert den==1 and abs(N.det())==p**n
            C=Local(p,data['F'+str(p)],data['Q'],data['K'])
            target=None
            for col in N.transpose().tolist():
                P=C.project(C.P,col)
                if nonzero(P):
                    target=C.line(P,(C.zero,C.zero));break
            assert target is not None
            E=nmod_mat(C.eqs(target),p)
            assert E.rank()==n and not (E*nmod_mat(N,p))
            lab=[p,target];s['target_label']=lab;s['sampler']=sealed['sampler'];s['matches']={}
            for branch,rows in record['ledger'].items():
                hits=[(i+1,row[2],row[3]) for i,row in enumerate(rows) if row[:2]==lab]
                assert len(hits)<=1;s['matches'][branch]=hits
            s['pair_genuinely_adds_native']=bool(s['matches']['pair']) and not s['matches']['both_raw']
            s['priced_native']={k:[x for x in v if x['label']==lab] for k,v in s['selected_root_queries'].items()}
            s['status']='audited'
    except Exception as e:
        s.update(status='audit_timeout' if isinstance(e,TimeoutError) else 'audit_error',reason=repr(e),traceback=traceback.format_exc())
    s['audit_seconds']=time.monotonic()-st
    return s
def main():
    paths=[HERE/n for n in ('PROTOCOL.md','phase.py','replay.py','fixture.gp')]+[ROOT/'experiments'/n for n in ('one_word_lll_selector.gp','one_word_binary_frame.gp','exact_gram_ball.gp')]+[ROOT/'research-audits/odd-graph-lll-protocol.txt',HERE.parent/'ODD_PHASE_PAIR_SELECTOR.md']
    manifest=dict(tag=TAG,cases=CASES,seconds=dict(prepare=15,generate=90,per_root=2,audit=15),processes=2,hashes={str(p.relative_to(ROOT)):sha(p.read_bytes()) for p in paths})
    m=HERE/'manifest.json'
    if sys.argv[1]=='freeze':save(m,manifest);print(sha(m.read_bytes()));return
    assert sys.argv[1]=='run' and load(m)==json.loads(json.dumps(manifest))
    OUT.mkdir(exist_ok=False)
    with ProcessPoolExecutor(max_workers=2) as pool:
        for row in pool.map(run_case,CASES):print(row,flush=True)
    results=[evaluate(c) for c in CASES]
    save(HERE/'results.json',results)
    print([(r['id'],r['status'],r.get('pair_genuinely_adds_native')) for r in results],flush=True)
if __name__=='__main__':main()
