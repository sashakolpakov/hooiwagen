"""One prospective high-dimensional graph, with a strict 120 second public Gram-LLL cap."""
import ast,contextlib,gzip,hashlib,json,math,signal,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
from flint import nmod_poly,fmpz_mat
HERE=Path(__file__).resolve().parent
N=512;D=1024;P=3;SEED=2026120651201;TAG='odd-phase-pair-v1-2026-12-06'
def sha(b):return hashlib.sha256(b).hexdigest()
def save(name,raw,compressed=False):
    if not isinstance(raw,bytes):raw=json.dumps(raw,separators=(',',':')).encode()+b'\n'
    if compressed:raw=gzip.compress(raw,mtime=0)
    with (HERE/name).open('xb') as f:f.write(raw)
@contextlib.contextmanager
def limit(s):
    def alarm(sig,frame):raise TimeoutError(f'{s}s stage')
    old=signal.signal(signal.SIGALRM,alarm);signal.setitimer(signal.ITIMER_REAL,s)
    try:yield
    finally:signal.setitimer(signal.ITIMER_REAL,0);signal.signal(signal.SIGALRM,old)
def prepare():
    ring=nmod_poly([1]+[0]*(N-1)+[1],P);attempt=0;draws=[]
    while True:
        coeff=[];block=skip=0
        while len(coeff)<N:
            bits=hashlib.sha256(f'{TAG}/u/{SEED}/{attempt}/{block}'.encode()).digest();block+=1
            for b in bits:
                if b==255:skip+=1;continue
                coeff.append(b%3)
                if len(coeff)==N:break
        draws.append(dict(attempt=attempt,coefficient_bytes_rejected=skip,coeff=coeff))
        u=nmod_poly(coeff,3)
        if u.gcd(ring).degree()==0:break
        attempt+=1
    def conj(f):
        return nmod_poly([int(f[0])]+[-int(f[N-j]) for j in range(1,N)],3)
    den=conj(u);g,inv,_=den.xgcd(ring);assert g==1 and (inv*den)%ring==1
    odd=(nmod_poly([1]+[0]*(N//2-1)+[1],3)*u*inv)%ring
    assert odd*conj(odd)%ring==nmod_poly([2],3)
    binary={k*(N//16) for k in (0,1,2,3,4,6,9)}
    coeff=np.array([next(b for b in range(6) if b%2==int(i in binary) and b%3==int(odd[i])) for i in range(N)],dtype=np.int64)
    idx=np.arange(N);delta=idx[:,None]-idx[None,:]
    F=coeff[delta%N]*np.where(delta>=0,1,-1)
    # F entries are at most five; inner products are exact in int64.
    A=np.eye(N,dtype=np.int64)+F.T@F
    assert not np.any(A%6)
    G=np.block([[A//6,F.T],[F,6*np.eye(N,dtype=np.int64)]])
    shears=[]
    for t in range(1,4):
        for i in range(1,D+1):
            j=1+(7*i+11*t)%D
            if j==i:continue
            a,b=i-1,j-1;sg=(-1)**(i+t)
            assert max(abs(G[:,a]).max(),abs(G[:,b]).max())<2**59
            G[:,a]+=sg*G[:,b];G[a,:]+=sg*G[b,:];shears.append([a,b,sg])
    assert np.array_equal(G,G.T) and not np.any(np.diag(G)%2)
    lines=[f'G=matrix({D},{D});']
    for i,row in enumerate(G):
        lines.append(f'G[{i+1},]=['+','.join(map(str,row.tolist()))+'];')
    gp_input=('\n'.join(lines)+'\n').encode()
    save('public.gp.gz',gp_input,True);save('sealed.json.gz',dict(unit_draws=draws,shears=shears),True)
    return G,gp_input,dict(shears=len(shears),max_entry=int(abs(G).max()),public_sha256=sha(gp_input),
        gp_bytes=len(gp_input),unit_attempts=len(draws),byte_rejections=sum(d['coefficient_bytes_rejected'] for d in draws))
def run_lll(payload):
    code=b'print("PUBLIC_GRAM_LOADED");\nU=qflllgram(G);\nprint("LLL_DONE");\nfor(j=1,matsize(U)[2],print("C ",Vec(U[,j])));\nquit;\n'
    cmd=['gp','-q','-f','-s','768000000']
    st=time.monotonic()
    try:
        r=subprocess.run(cmd,input=payload+code,capture_output=True,timeout=120)
        ret,out,err=r.returncode,r.stdout,r.stderr
    except subprocess.TimeoutExpired as exc:ret,out,err='timeout',exc.stdout or b'',exc.stderr or b''
    elapsed=time.monotonic()-st
    save('lll.stdout.gz',out,True);save('lll.stderr.gz',err,True)
    rows=out.splitlines()
    result=dict(command=cmd,seconds=elapsed,returncode=ret,loaded=b'PUBLIC_GRAM_LOADED' in rows,
                returned=b'LLL_DONE' in rows,columns_output=sum(l.startswith(b'C ') for l in rows),
                stderr=err[-2000:].decode(errors='replace'))
    if ret!=0 or err or not result['returned'] or result['columns_output']!=D:
        return result,None
    return result,[ast.literal_eval(l[2:].decode()) for l in rows if l.startswith(b'C ')]
def audit(G,columns):
    assert len(columns)==D and all(len(v)==D for v in columns)
    # Complete column list was closed before opening the native scramble.
    sealed=json.loads(gzip.decompress((HERE/'sealed.json.gz').read_bytes()))
    U=[[v[i] for v in columns] for i in range(D)]
    residues=np.array([[v%3 for v in row] for row in U],dtype=np.int8)
    for i,j,sg in reversed(sealed['shears']):residues[j,:]=(residues[j,:]+sg*residues[i,:])%3
    hits=[i+1 for i in range(D) if not np.any(residues[:N,i])]
    h=max(abs(v) for col in columns for v in col)
    if D*D*int(abs(G).max())*h*h<2**62:
        arr=np.array(U,dtype=np.int64);energies=[int(v) for v in np.sum(arr*(G@arr),axis=0)]
    else:
        arr=fmpz_mat(U);T=fmpz_mat(G.tolist())*arr
        energies=[sum(int(arr[i,j]*T[i,j]) for i in range(D)) for j in range(D)]
    assert all(v>0 and v%2==0 for v in energies)
    return dict(checked=D,hits=hits,hit_energies=[energies[i-1] for i in hits],
                minimum_column_energy=min(energies),energies=energies)
def main():
    mf=dict(tag=TAG,seed=SEED,n=N,public_inputs=['G'],prep_seconds=60,lll_seconds=120,audit_seconds=60,
            hashes={n:sha((HERE/n).read_bytes()) for n in ['replay.py','PROTOCOL.md']})
    if sys.argv[1]=='freeze':
        save('manifest.json',mf);print(sha((HERE/'manifest.json').read_bytes()));return
    assert sys.argv[1]=='run' and json.loads((HERE/'manifest.json').read_bytes())==mf
    assert not (HERE/'results.json').exists()
    q=sum(math.comb(D,j)*2**j for j in range(1,37));den=3**(N//2)-1
    assert (q<<147)<den
    r=dict(union_bound_numerator=str(q),union_bound_denominator=str(den),bound_strictly_less_than_2_pow_minus_147=True,
           status='incomplete',stage='prepare')
    st=time.monotonic()
    try:
        with limit(60):G,payload,meta=prepare()
        r['prepare']=dict(seconds=time.monotonic()-st,**meta)
        r['stage']='public Gram-LLL'
        r['lll'],columns=run_lll(payload)
        if columns is None:
            r['status']='timeout' if r['lll']['returncode']=='timeout' else 'error'
            r['native_membership']='untested: no complete sealed public column list'
        else:
            r['stage']='native evaluation';a=time.monotonic()
            with limit(60):r['comparison']=audit(G,columns)
            r['audit_seconds']=time.monotonic()-a;r['status']='complete'
    except Exception as e:
        r.update(status='timeout' if isinstance(e,TimeoutError) else 'error',reason=repr(e),traceback=traceback.format_exc())
    r['total_seconds']=time.monotonic()-st;save('results.json',r)
    print(r['status'],r['stage'],r.get('lll',{}),r['total_seconds'],flush=True)
if __name__=='__main__':main()
