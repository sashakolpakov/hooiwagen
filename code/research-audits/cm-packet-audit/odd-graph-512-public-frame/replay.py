"""Direct projected search using only a written integral Gram, its marking and the supplied q6 word."""
import contextlib,gzip,hashlib,io,json,signal,sys,time,traceback
from collections import Counter
from pathlib import Path
import numpy as np
from flint import fmpz_mat
from scipy.sparse import csr_matrix
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
GP=BASE/'odd-graph-512-lll/public.gp.gz'
JP=BASE/'klein-basis-overhead/original-public-action.npy.gz'
TP=BASE/'klein-basis-overhead/written-degree-512.triangular.npy.gz'
ZP=HERE/'supplied-word.npy.gz'
D=1024;N=512
def sha(b):return hashlib.sha256(b).hexdigest()
def raw(path):return gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_bytes()
def array(path):return np.load(io.BytesIO(raw(path)),allow_pickle=False)
def write(path,obj):
    if isinstance(obj,np.ndarray):
        f=io.BytesIO();np.save(f,obj,allow_pickle=False);b=f.getvalue()
    else:b=(json.dumps(obj,separators=(',',':'))+'\n').encode()
    with path.open('xb') as f:f.write(gzip.compress(b,mtime=0) if path.suffix=='.gz' else b)
    return sha(b)
@contextlib.contextmanager
def cap(s):
    def expired(sig,frame):raise TimeoutError(f'{s}s budget')
    old=signal.signal(signal.SIGALRM,expired);signal.setitimer(signal.ITIMER_REAL,s)
    try:yield
    finally:signal.setitimer(signal.ITIMER_REAL,0);signal.signal(signal.SIGALRM,old)
def fromZ(A):
    # Reject any value outside the range before it enters bounded integer operations.
    rows=[[int(v) for v in row] for row in A.tolist()]
    assert max(abs(v) for row in rows for v in row)<2**62
    return np.array(rows,dtype=np.int64)
def orbit(J,v,scale):
    U=np.empty((len(v),N),dtype=np.int64);cur=v.copy()
    for j in range(N):
        U[:,j]=cur
        assert scale*int(abs(cur).max())<2**62
        cur=J@cur
    assert np.array_equal(cur,-v)
    return U
def build():
    G=np.vstack([np.fromstring(l.split(b'=[')[1][:-2],sep=',',dtype=np.int64) for l in raw(GP).splitlines()[1:]])
    J=array(JP);v=array(ZP);sp=csr_matrix(J);scale=int(abs(J).sum(axis=1).max())
    A=fmpz_mat(G.tolist());Z=orbit(sp,v,scale);M=fmpz_mat(Z.tolist());H=A*M
    I=fmpz_mat(np.eye(N,dtype=np.int64).tolist())
    assert M.transpose()*H==6*I
    P=fromZ(6*A-H*H.transpose())
    assert np.array_equal(P,P.T) and np.all(P.diagonal()>=0)
    return A,sp,scale,Z,M,H,I,P
def certify(a,b,ctx):
    A,sp,scale,Z,M,H,I,P=ctx
    w=np.zeros(D,dtype=np.int64);w[a]=1
    if b is not None:w[b]=-1
    W=fmpz_mat(D,1,w.tolist());U=6*W-M*(H.transpose()*W);u=fromZ(U).ravel()
    assert (U.transpose()*A*U)[0,0]==6 and not (M.transpose()*A*U)
    Y=orbit(sp,u,scale);B=fmpz_mat(Y.tolist());AY=A*B
    if B.transpose()*AY!=6*I or M.transpose()*AY!=fmpz_mat(N,N):return None
    F=np.column_stack((Z,Y));full=fmpz_mat(F.tolist())
    assert full.transpose()*(A*full)==6*fmpz_mat(np.eye(D,dtype=np.int64).tolist())
    # Positive determinant of this verified congruence proves full rank without determinant enumeration.
    return dict(new_word_sha256=write(HERE/'new-word.npy.gz',u),frame_sha256=write(HERE/'full-frame.npy.gz',F),
                rank=D,exact_frame_gram='6I_1024',word_l1=int(abs(u).sum()),word_max_abs=int(abs(u).max()),
                source_max_abs=int(abs(w).max()),orthogonal_to_seed=True,orbit_closes_at_minus=True)
def search(kind,ctx,state):
    P=ctx[-1];d=P.diagonal()
    state.update(menu=kind,attempts=0,projected_one=0,frame_rejections=0,cost_histogram=Counter())
    st=time.monotonic()
    try:
        with cap(60):
            for a in range(D):
                partners=(None,) if kind=='columns' else range(a+1,D)
                for b in partners:
                    cost=int(d[a]) if b is None else int(d[a])+int(d[b])-2*int(P[a,b])
                    assert cost>=0
                    state['attempts']+=1;state['cost_histogram'][cost]+=1
                    if cost!=1:continue
                    state['projected_one']+=1
                    result=certify(a,b,ctx)
                    if result is None:
                        state['frame_rejections']+=1;continue
                    return dict(w_column_one_based=a+1,subtract_column_one_based=None if b is None else b+1,**result)
    finally:state['seconds']=time.monotonic()-st
    return None
def main():
    if sys.argv[1]=='freeze':
        t=array(TP)[:,614];m=2**36;q,r=np.divmod(t,m);v=q+((2*r>m)|((2*r==m)&(q%2==1)));write(ZP,v)
    manifest=dict(ring_degree=N,dimension=D,supplied_column_one_based=615,menu_seconds=60,setup_seconds=60,
                  hashes={p.name:sha(raw(p)) for p in [GP,JP,TP,ZP,HERE/'replay.py',HERE/'PROTOCOL.md']})
    mp=HERE/'manifest.json'
    if sys.argv[1]=='freeze':
        write(mp,manifest);print(sha(mp.read_bytes()));return
    assert sys.argv[1]=='run' and json.loads(mp.read_bytes())==manifest
    res=dict(status='incomplete',stage='setup',menus=[]);st=time.monotonic()
    try:
        with cap(60):C=build()
        res['setup_seconds']=time.monotonic()-st;res['seed_gram']='6I_512'
        for kind in ('columns','differences'):
            state={};res['menus'].append(state);res['stage']=kind
            ans=search(kind,C,state)
            if ans is not None:res['status']='full frame';res['found']=ans;break
        else:res['status']='menus exhausted'
    except Exception as e:res.update(status='timeout' if isinstance(e,TimeoutError) else 'error',reason=repr(e),traceback=traceback.format_exc())
    res['total_seconds']=time.monotonic()-st
    write(HERE/'results.json',res)
    print(res['status'],res.get('found'),[(m.get('menu'),m.get('attempts')) for m in res['menus']],res.get('reason'))
if __name__=='__main__':main()
