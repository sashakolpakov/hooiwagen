"""Same graph in three independent, prospectively seeded basis presentations."""
import concurrent.futures,contextlib,gzip,hashlib,io,json,math,signal,sys,time,traceback
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from flint import fmpz_mat,nmod_mat

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'odd-graph-512-lll'
SEEDS=(20261206512401,20261206512402,20261206512403)
TAG='shuffle-round-gs-v1-2026-12-06'
N=512;D=2*N;M=2**36
PUBLIC='5ef8545b25bd92d095bccb8d8dfc7eadd2de4b8d940ebdc0620ac7ed20ee8a69'
OUT=HERE/'data'
def sha(b):return hashlib.sha256(b).hexdigest()
def put(p,b):
    if not isinstance(b,bytes):b=(json.dumps(b,separators=(',',':'))+'\n').encode()
    if p.suffix=='.gz':b=gzip.compress(b,mtime=0)
    with p.open('xb') as f:f.write(b)
def array_bytes(A):
    f=io.BytesIO();np.save(f,A,allow_pickle=False);return f.getvalue()
def load(p):
    b=p.read_bytes()
    if p.suffix=='.gz':b=gzip.decompress(b)
    return np.load(io.BytesIO(b),allow_pickle=False) if '.npy' in p.name else json.loads(b)
@contextlib.contextmanager
def limit(s):
    def alarm(sig,frame):raise TimeoutError(f'{s}s stage deadline')
    old=signal.signal(signal.SIGALRM,alarm);signal.setitimer(signal.ITIMER_REAL,s)
    try:yield
    finally:signal.setitimer(signal.ITIMER_REAL,0);signal.signal(signal.SIGALRM,old)
def apply_shear(G,i,j,sg):
    assert max(abs(G[:,i]).max(),abs(G[:,j]).max())<2**59
    G[:,i]+=sg*G[:,j];G[i,:]+=sg*G[j,:]
def prepare(seed):
    pub=gzip.decompress((OLD/'public.gp.gz').read_bytes());assert sha(pub)==PUBLIC
    G=np.vstack([np.fromstring(l.split(b'=[')[1][:-2],sep=',',dtype=np.int64) for l in pub.splitlines()[1:]])
    sealed=load(OLD/'sealed.json.gz')
    for i,j,sg in reversed(sealed['shears']):apply_shear(G,i,j,-sg)
    F=G[N:,:N];I=np.eye(N,dtype=np.int64)
    assert np.array_equal(G[N:,N:],6*I) and np.array_equal(G[:N,N:],F.T)
    assert abs(F).max()<=5 and np.array_equal(6*G[:N,:N],I+F.T@F)
    canonical_hash=sha(array_bytes(G))
    counter=0;rejected=0
    def draw(m):
        nonlocal counter,rejected
        fence=2**256-(2**256%m)
        while True:
            b=hashlib.sha256(f'{TAG}/{seed}/{counter}'.encode()).digest();counter+=1
            word=int.from_bytes(b,'big')
            if word<fence:return word%m
            rejected+=1
    steps=[]
    for _ in range(4):
        perm=list(range(D))
        for i in reversed(range(1,D)):
            j=draw(i+1);perm[i],perm[j]=perm[j],perm[i]
        for i in perm:
            j=draw(D-1);j+=j>=i
            sg=1 if draw(2) else -1
            apply_shear(G,i,j,sg);steps.append([i,j,sg])
    assert len(steps)==4*D and np.array_equal(G,G.T) and not np.any(np.diag(G)%2)
    public=array_bytes(G);put(OUT/f'{seed}.public.npy.gz',public);put(OUT/f'{seed}.sealed.json.gz',steps)
    return G,dict(public_sha256=sha(public),underlying_gram_sha256=canonical_hash,sha_blocks=counter,
                  generation_rejected_blocks=rejected,shears=len(steps),max_abs_entry=int(abs(G).max()))
def half_even(T):
    q,r=np.divmod(T,M)
    return q+((2*r>M)|((2*r==M)&(q%2==1)))
def select(G,seed):
    # Only G reaches numerical proposal construction; seed is used only in filenames.
    L=np.linalg.cholesky(G);trial=solve_triangular(L.T,np.diag(np.diag(L)),lower=False,check_finite=True)
    assert np.all(np.isfinite(trial)) and np.max(np.abs(trial))*M<2**62
    T=np.rint(trial*M).astype(np.int64)
    assert np.all(np.diag(T)==M) and not np.any(np.tril(T,-1))
    V=half_even(T);assert np.all(np.diag(V)==1) and not np.any(np.tril(V,-1))
    A=fmpz_mat(G.tolist());Z=fmpz_mat(T.tolist());AZ=A*Z
    nums=[int(sum((Z[i,j]*AZ[i,j] for i in range(j+1)),0)) for j in range(D)]
    assert all(v>0 for v in nums)
    num=math.prod(nums);den=M**(2*D);assert den<=num<2*den
    B=fmpz_mat(V.tolist());AB=A*B
    ens=[int(sum((B[i,j]*AB[i,j] for i in range(j+1)),0)) for j in range(D)]
    assert all(v>0 and v%2==0 for v in ens)
    put(OUT/f'{seed}.triangular.npy.gz',array_bytes(T));put(OUT/f'{seed}.rounded.npy.gz',array_bytes(V))
    data={'raw':np.diag(G).tolist(),'rounded':ens}
    put(OUT/f'{seed}.energies.json.gz',data)
    return dict(columns_each=D,max_abs_rounded=int(abs(V).max()),pivot_product_excess_estimate=(num-den)/den,
        exact_pivot_product_between_1_and_2=True,energies_sha256=sha((OUT/f'{seed}.energies.json.gz').read_bytes()))
def run_public(seed):
    st=time.monotonic();r=dict(seed=seed,status='incomplete',stage='prepare')
    try:
        with limit(60):G,r['preparation']=prepare(seed)
        r['prepare_seconds']=time.monotonic()-st
        r['stage']='public selection';ts=time.monotonic()
        with limit(90):r['selection']=select(G,seed)
        r['selection_seconds']=time.monotonic()-ts;r['status']='public complete'
    except Exception as e:r.update(status='timeout' if isinstance(e,TimeoutError) else 'error',reason=repr(e),traceback=traceback.format_exc())
    r['public_seconds']=time.monotonic()-st
    put(OUT/f'{seed}.public-ledger.json',r);print(seed,r['status'],r['public_seconds'],flush=True)
    return r
def evaluate_all(seed,steps,V,E):
    # Independent integer first tracks, together with canonical F3 equations for this presentation's target.
    forms=np.zeros((N,D),dtype=np.int8);forms[:,:N]=np.eye(N,dtype=np.int8)
    for i,j,sg in steps:forms[:,i]=(forms[:,i]+sg*forms[:,j])%3
    modular=nmod_mat(forms.tolist(),3);echelon,rank=modular.rref();assert rank==N
    reduced=np.array(echelon.tolist(),dtype=np.uint8);put(OUT/f'{seed}.target-rref.npy.gz',array_bytes(reduced))
    result=dict(target_rowspace_sha256=sha(array_bytes(reduced)),categories={})
    for name,C in [('raw',np.eye(D,dtype=np.int64)),('rounded',V)]:
        raw=C.copy()
        for i,j,sg in reversed(steps):
            assert max(abs(raw[j,:]).max(),abs(raw[i,:]).max())<2**60
            raw[j,:]+=sg*raw[i,:]
        x=raw[:N,:];inside=~np.any(x%3,axis=0);pure=~np.any(x,axis=0)
        test=np.array((modular*nmod_mat((C%3).tolist(),3)).tolist(),dtype=np.uint8)
        assert np.array_equal(test,x%3)
        ev=E[name];idx=np.nonzero(inside)[0].tolist();best=min(ev);ties=[j for j in range(D) if ev[j]==best]
        wins=[j+1 for j in ties if inside[j]]
        result['categories'][name]=dict(proposals=D,native_columns=[j+1 for j in idx],hit_energies=[ev[j] for j in idx],
          native_count=len(idx),exactly_zero_first_track=int(pure.sum()),nonzero_first_track_native=int((inside&~pure).sum()),
          cheapest=best,cheapest_columns=[j+1 for j in ties],native_cheapest_columns=wins,first_cheapest_native=bool(inside[ties[0]]),
          least_native_energy=min((ev[j] for j in idx),default=None),num_pure_second_energy_six=sum(pure[j] and ev[j]==6 for j in idx).__int__())
    return result
def audit(seed):
    r=load(OUT/f'{seed}.public-ledger.json')
    if r['status']!='public complete':return r
    st=time.monotonic()
    try:
        with limit(60):
            r['audit']=evaluate_all(seed,load(OUT/f'{seed}.sealed.json.gz'),load(OUT/f'{seed}.rounded.npy.gz'),load(OUT/f'{seed}.energies.json.gz'))
        r['status']='audited'
    except Exception as e:r.update(status='audit timeout' if isinstance(e,TimeoutError) else 'audit error',reason=repr(e),traceback=traceback.format_exc())
    r['audit_seconds']=time.monotonic()-st;return r
def main():
    manifest={'tag':TAG,'seeds':SEEDS,'n':N,'D':D,'initial_public_sha256':PUBLIC,'old_sealed_sha256':sha((OLD/'sealed.json.gz').read_bytes()),
        'stage_seconds':[60,90,60],'workers':2,'hashes':{n:sha((HERE/n).read_bytes()) for n in ['PROTOCOL.md','replay.py']}}
    if sys.argv[1]=='freeze':
        put(HERE/'manifest.json',manifest);print(sha((HERE/'manifest.json').read_bytes()));return
    assert sys.argv[1]=='run' and load(HERE/'manifest.json')==json.loads(json.dumps(manifest));OUT.mkdir(exist_ok=False)
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as p:list(p.map(run_public,SEEDS))
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as p:r=list(p.map(audit,SEEDS))
    complete=[c for c in r if c['status']=='audited']
    # Exact pair comparisons of canonical row-reduced modular equations, in their independent written coordinates.
    distinct=[]
    for i,a in enumerate(complete):
        for b in complete[i+1:]:
            same=np.array_equal(load(OUT/f'{a["seed"]}.target-rref.npy.gz'),load(OUT/f'{b["seed"]}.target-rref.npy.gz'))
            distinct.append([a['seed'],b['seed'],bool(same)])
    put(HERE/'results.json',dict(cases=r,pairwise_equal_written_native_subspaces=distinct))
    print([(c['seed'],c['status']) for c in r],flush=True)
if __name__=='__main__':main()
