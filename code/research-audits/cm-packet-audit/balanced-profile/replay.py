"""Frozen three-presentation least-column proposal; separate GP subprocess sees only G and J."""
import argparse,ast,gzip,hashlib,json,sys,tempfile,time,traceback,subprocess
from pathlib import Path
from collections import Counter
from flint import fmpz_mat,fmpq_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SEEDS=(2026120601,2026120602,2026120603)
TAG='balanced-profile-cover-2026-12-06-v1'
def digest(b):return hashlib.sha256(b).hexdigest()
def save(name,data):
    with (HERE/name).open('x') as f:json.dump(data,f,indent=2);f.write('\n')
def packed(name,b):
    with (HERE/name).open('xb') as f:f.write(gzip.compress(b,mtime=0))
def mat_text(a):return '['+';'.join(','.join(map(str,r)) for r in a.tolist())+']'
def exact(a):
    z,d=a.numer_denom();assert d==1;return z
def rows(m):return [[int(t) for t in r] for r in m.tolist()]
def block(a,b,c,d):return fmpz_mat([x+y for x,y in zip(a.tolist(),b.tolist())]+[x+y for x,y in zip(c.tolist(),d.tolist())])
def eye(n):return fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)])
def call(code,limit):
    with tempfile.TemporaryDirectory() as d:
        r=subprocess.run(['gp','-fq','-s','256000000'],input=code,cwd=d,capture_output=True,timeout=limit)
    if r.returncode or r.stderr:raise RuntimeError((r.returncode,r.stdout[-800:],r.stderr[-800:]))
    ans={}
    for l in r.stdout.decode().splitlines():
        key,value=l.split(' ',1);ans[key]=ast.literal_eval(value)
    return ans,r.stdout

def choose(seed,n):
    rejected=[]
    for attempt in range(1000000):
        b=hashlib.sha256(f'{TAG}/filter/{seed}/{attempt}'.encode()).digest()
        mask=int.from_bytes(b[:4],'big')
        if mask.bit_count()%2:return mask,rejected
        rejected.append(mask)
    raise RuntimeError('seed rejection limit')

def scramble(n,seed):
    counter=0
    def draw(m):
        nonlocal counter
        s=f'{TAG}/scramble/{seed}/{counter}'.encode();counter+=1
        return int.from_bytes(hashlib.sha256(s).digest(),'big')%m
    perm=list(range(n))
    for i in reversed(range(1,n)):
        j=draw(i+1);perm[i],perm[j]=perm[j],perm[i]
    signs=[1 if draw(2) else -1 for _ in range(n)]
    cols=[[int(i==perm[j])*signs[j] for i in range(n)] for j in range(n)]
    for _ in range(3*n):
        i=draw(n);j=draw(n-1);j+=j>=i;sg=1 if draw(2) else -1
        cols[i]=[x+sg*y for x,y in zip(cols[i],cols[j])]
    s=fmpz_mat(cols).transpose();assert abs(s.det())==1;return s

def prepare(base,seed):
    q=fmpz_mat(base['Q']);j=fmpz_mat(base['J']);n=32;N=2*n;z=fmpz_mat(n,n)
    mask,rejected=choose(seed,n);m=fmpz_mat(n,n);power=eye(n)
    for i in range(n):
        if (mask>>i)&1:m+=power
        power=j*power
    assert int(m.det())%2==1 and m*j==j*m
    g=block(4*q,2*q*m,2*m.transpose()*q,m.transpose()*q*m+4*q)
    # Quotient by the saturated first copy. Its Gram is the exact Schur complement.
    complement=fmpq_mat(m.transpose()*q*m+4*q)-fmpq_mat(2*m.transpose()*q)*fmpq_mat(4*q).inv()*(2*q*m)
    assert exact(complement)==4*q and int(g.det())==16**n
    s=scramble(N,seed);sinv=exact(fmpq_mat(s).inv())
    gp=s.transpose()*g*s;jp=sinv*block(j,z,z,j)*s
    assert int(gp.det())==16**n and jp.transpose()*gp*jp==gp and jp**n==-eye(N)
    public=('G='+mat_text(gp)+';\nJ='+mat_text(jp)+';\n').encode()
    packed(str(seed)+'.public.gp.gz',public)
    # A common GP verification already sealed the shell of U. Only the audit receives s.
    ref={tuple(x+[0]*n) for x in base['ROOTS']}
    return public,s,ref,gp,dict(mask=mask,mask_weight=mask.bit_count(),generation_rejected_masks=rejected,
          gram_max_bits=max(abs(int(x)).bit_length() for x in gp.entries()),public_sha256=digest(public),
          det_G=str(int(gp.det())),exact_schur_quotient_equals_injected_gram=True)

def audit_case(seed,base):
    start=time.monotonic();r=dict(seed=seed,status='incomplete',stage='prepare')
    try:
        pub,s,ref,gp,metadata=prepare(base,seed);r.update(metadata)
        r['prepare_seconds']=round(time.monotonic()-start,6)
        r['stage']='public select'
        code=(HERE/'select.gp').read_bytes()+pub+b'\niferr(selectline(G,J),e,print("ERROR ",e);quit(1));quit;\n'
        stage=time.monotonic();ans,stdout=call(code,60-(stage-start));r['selector_seconds']=round(time.monotonic()-stage,6)
        packed(str(seed)+'.selector.stdout.gz',stdout)
        r['stage']='held-out audit'
        cols=ans['COLUMNS'];energies=ans['ENERGIES'];j,e,k=ans['SELECTED'];idx=j-1
        assert len(cols)==len(energies)==64 and j==next(i for i in range(1,65) if energies[i-1]==min(energies)) and k==32
        def native(x):return tuple(int(t) for t in (s*fmpz_mat(64,1,x)).entries())
        nativecols=[native(v) for v in cols];on=[not any(v[32:]) for v in nativecols];hit=[v in ref for v in nativecols]
        for i,(x,q) in enumerate(zip(cols,energies)):
            v=fmpz_mat(64,1,x);assert int((v.transpose()*gp*v)[0,0])==q and hit[i]==(q==12)
        orbit=[native(v) for v in ans['ORBIT']]
        assert len(orbit)==32 and fmpz_mat(orbit).rank()==32 and all((not any(v[32:]))==on[idx] for v in orbit)
        # The first track and marked orbit are each K-lines. Distinct lines have zero intersection.
        r.update(status='complete',stage='finished',columns_checked=64,minimum_energy=12,certified_shell_size=len(ref),
                 selected_column_one_based=j,selected_energy=e,selected_word_is_minimum=hit[idx],
                 selected_line_is_winning_line=on[idx],signed_minima_on_selected_line=len(ref) if on[idx] else 0,
                 columns_attaining_minimum=sum(hit),columns_missing_minimum=64-sum(hit),columns_on_winning_line=sum(on),
                 energies=energies,energy_histogram=dict(sorted(Counter(energies).items())),orbit_rows_checked=32)
    except Exception as exc:r.update(status='timeout' if isinstance(exc,(TimeoutError,subprocess.TimeoutExpired)) else 'error',reason=repr(exc),traceback=traceback.format_exc())
    r['seconds']=round(time.monotonic()-start,6)
    if r['seconds']>60:r['status']='timeout'
    return r

def main():
    files=[HERE/n for n in ('replay.py','base.gp','select.gp','PROTOCOL.md')]+[ROOT/'experiments'/n for n in ('bounded_profile_descent.gp','exact_gram_ball.gp')]
    man=dict(sources={p.name:digest(p.read_bytes()) for p in files},seeds=SEEDS,tag=TAG,seconds_common=60,seconds_case=60)
    what=sys.argv[1]
    if what=='freeze':save('manifest.json',man);print(digest((HERE/'manifest.json').read_bytes()));return
    assert what=='run' and json.loads((HERE/'manifest.json').read_text())==json.loads(json.dumps(man))
    assert not (HERE/'results.json').exists()
    try:
        start=time.monotonic();base,bytesout=call((ROOT/'experiments/exact_gram_ball.gp').read_bytes()+(HERE/'base.gp').read_bytes(),60)
        packed('base-reference.stdout.gz',bytesout)
        shared=dict(status='complete',seconds=round(time.monotonic()-start,6),exact_shell_count=len(base['ROOTS']),reference_sha256=digest(bytesout))
    except Exception as exc:
        save('results.json',dict(shared=dict(status='error',reason=repr(exc)),cases=[{'seed':s,'status':'unavailable-common-input'} for s in SEEDS]));return
    data=[]
    for seed in SEEDS:
        import signal
        def deadline(signum,frame):raise TimeoutError('60-second total case deadline')
        signal.signal(signal.SIGALRM,deadline);signal.alarm(60)
        try:r=audit_case(seed,base)
        finally:signal.alarm(0)
        save(str(seed)+'.json',r);data.append(r);print(seed,r['status'],r.get('selected_energy'),r['seconds'],flush=True)
    save('results.json',dict(shared=shared,cases=data))
if __name__=='__main__':main()
