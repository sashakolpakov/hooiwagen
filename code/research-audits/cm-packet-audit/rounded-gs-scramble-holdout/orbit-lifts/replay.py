"""Post hoc public lifting of the two previously selected words. No native data enter lift()."""
import gzip,hashlib,io,json,subprocess,sys,tempfile,time
from pathlib import Path
import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix
HERE=Path(__file__).resolve().parent;DATA=HERE.parent/'data'
sys.path.insert(0,str(HERE.parent.parent/'klein-basis-overhead'))
from public_orbit_check import make_mark
SEEDS=(20261206512402,20261206512403)
D=1024;N=512
def sha(b):return hashlib.sha256(b).hexdigest()
def read(path):
    b=gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_bytes()
    return np.load(io.BytesIO(b),allow_pickle=False) if '.npy' in path.name else json.loads(b)
def write(path,value):
    if '.npy' in path.name:
        f=io.BytesIO();np.save(f,value,allow_pickle=False);b=f.getvalue()
    else:b=(json.dumps(value,separators=(',',':'))+'\n').encode()
    with path.open('xb') as out:out.write(gzip.compress(b,mtime=0) if path.suffix=='.gz' else b)
    return sha(b)
def mod(A):return nmod_mat((A%3).tolist(),3)
def asnp(A):return np.array(A.tolist(),dtype=np.uint8)
def tag(seed,s):return HERE/f'{seed}.{s}'
def make_public(seed):
    st=time.monotonic();G=read(DATA/f'{seed}.public.npy.gz')
    # Fixture owner supplies the original integral marking in the frozen written coordinates.
    steps=read(DATA/f'{seed}.sealed.json.gz');J=make_mark(steps,G)
    jj=write(tag(seed,'public-J-mod3.npy.gz'),(J%3).astype(np.uint8))
    e=read(DATA/f'{seed}.energies.json.gz')['rounded'];idx=[i for i,x in enumerate(e) if x==min(e)]
    assert len(idx)==1;j=idx[0];V=read(DATA/f'{seed}.rounded.npy.gz');v=V[:,j]
    assert np.gcd.reduce(abs(v))==1 and int(v@G@v)==e[j]
    zz=write(tag(seed,'public-word.npy.gz'),v)
    return dict(J_sha256=jj,word_sha256=zz,column_one_based=j+1,energy=e[j],seconds=time.monotonic()-st)
def opposite_component(J,G,v,W):
    """Use reciprocal degree-256 factors X^256 ± X^128 − 1 over F3."""
    K=mod(J);K128=K**128;K256=K128*K128;I=mod(np.eye(D,dtype=np.uint8));z=mod(v[:,None])
    A=K256+K128-I;B=K256-K128-I
    az=not(A*z);bz=not(B*z);assert az!=bz
    opposite=B if az else A
    # Independent orbit basis and the annihilator inside the opposite primary component.
    rr,rank=W.transpose().rref();assert rank==256
    small=mod(asnp(rr)[:rank,:].T)
    cons=mod(np.vstack((asnp(opposite),asnp(small.transpose()*G))))
    kernel,nullity=cons.nullspace();assert nullity==256
    return mod(np.hstack((asnp(small),asnp(kernel)[:,:nullity])))
def lift(seed):
    st=time.monotonic();G=read(DATA/f'{seed}.public.npy.gz');J=read(tag(seed,'public-J-mod3.npy.gz'))
    v=read(tag(seed,'public-word.npy.gz'))
    # Reconfirm the public marking mod3 against the public Gram.
    G3=mod(G);K=mod(J);assert K.transpose()*(G3*K)==G3
    sp=csr_matrix(J.astype(np.int64));w=v%3;O=np.zeros((D,N),dtype=np.uint8)
    for j in range(N):O[:,j]=w;w=(sp@w)%3
    assert np.array_equal(w,(-v)%3)
    raw=mod(O);rank=raw.rank()
    if rank==N:W=raw
    elif rank==N//2:W=opposite_component(J,G3,v,raw)
    else:raise ValueError(f'unexpected orbit rank {rank}')
    rr,m=W.transpose().rref();assert m==N
    C=asnp(rr)[:N,:].T.copy()
    piv=np.array([int(np.flatnonzero(col)[0]) for col in C.T])
    assert len(set(piv))==N and np.array_equal(C[piv,:],np.eye(N,dtype=np.uint8))
    comp=np.array([i for i in range(D) if i not in set(piv)])
    # Width D integer preimage basis. After row reordering the diagonal blocks are I and 3I.
    B=np.zeros((D,D),dtype=np.uint8);B[:,:N]=C;B[comp,N+np.arange(N)]=3
    assert np.array_equal(B[piv,N:],np.zeros((N,N),dtype=np.uint8)) and np.array_equal(B[comp,N:],3*np.eye(N,dtype=np.uint8))
    V=mod(C);iso=not (V.transpose()*(G3*V));JV=K*V
    assert iso and mod(np.hstack((C,asnp(JV)))).rank()==N
    assert mod(B).rank()==N
    h=write(tag(seed,'integer-preimage-basis.npy.gz'),B)
    return dict(orbit_rank=rank,used_opposite_annihilator=rank!=N,candidate_dimension=N,stability_verified=True,
                totally_isotropic=True,square_integral_basis=True,index_decimal=str(3**N),pivot_count=len(piv),
                basis_sha256=h,seconds=time.monotonic()-st)
def native(seed):
    st=time.monotonic();B=read(tag(seed,'integer-preimage-basis.npy.gz'));A=mod(read(DATA/f'{seed}.target-rref.npy.gz'))
    V=mod(B);assert A.rank()==N and V.rank()==N and not A*V
    return dict(native_rank=N,all_columns_inside_native=True,equal_index=True,exact_native_equality=True,
                seconds=time.monotonic()-st)
def stage(which,seed):
    act={'mark':make_public,'lift':lift,'compare':native}[which]
    print(json.dumps(act(seed)),flush=True)
def run():
    records={s:{} for s in SEEDS}
    # Complete both public acquisitions before checking either private target row space.
    for which in ('mark','lift','compare'):
        for s in SEEDS:
            if any(x['status']!='complete' for x in records[s].values()):continue
            st=time.monotonic()
            try:
                out=subprocess.run([sys.executable,'-B',__file__,which,str(s)],capture_output=True,text=True,timeout=60)
                if out.returncode:raise RuntimeError(out.stderr)
                r={'status':'complete',**json.loads(out.stdout)}
            except Exception as exc:r=dict(status='timeout' if isinstance(exc,subprocess.TimeoutExpired) else 'error',reason=repr(exc))
            r['process_seconds']=time.monotonic()-st;records[s][which]=r
            print(s,which,r['status'],r.get('orbit_rank'),r.get('reason'),flush=True)
    write(HERE/'results.json',dict(records=records,source_sha256=sha(Path(__file__).read_bytes()),per_stage_cap_seconds=60))
if __name__=='__main__':
    if len(sys.argv)==1:run()
    else:stage(sys.argv[1],int(sys.argv[2]))
