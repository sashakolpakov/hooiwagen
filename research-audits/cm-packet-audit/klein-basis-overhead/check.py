"""Rigorous pivot and theta-product enclosures using dyadic triangular certificates."""
import gzip,hashlib,io,json,math,subprocess,sys,time
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar
from flint import arb,ctx,fmpq,fmpz_mat
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
SCALE=1<<36;DEPTH=12;ctx.prec=240
def sha(data):return hashlib.sha256(data).hexdigest()
def put(path,data):
    with path.open('xb') as f:f.write(data)
def paths():
    return [BASE/'odd-graph-512-lll/public.gp.gz',*sorted((BASE/'phase-pair-selector/data').glob('*.reduced.json.gz'))]
def gram(path):
    raw=gzip.decompress(path.read_bytes())
    if path.name.endswith('.gp.gz'):
        G=np.vstack([np.fromstring(line.split(b'=[')[-1][:-2],dtype=np.int64,sep=',') for line in raw.splitlines()[1:]])
    else:G=np.array(json.loads(raw)['Q'],dtype=np.int64)
    return G,sha(raw)
def theta_log(d,s,tail):
    a=s/d
    correction=arb(0)
    if a<1:
        correction=-a.log()/2;a=1/a
    q=(-arb.pi()*a).exp()
    assert q<1
    v=2*sum((q**(k*k) for k in range(1,DEPTH+1)),arb(0))
    if tail:v+=2*q**((DEPTH+1)**2)/(1-q**(2*DEPTH+3))
    return correction+v.log1p()
def bounds(ls,us,s):
    return sum((theta_log(d,s,False) for d in ls),arb(0)),sum((theta_log(d,s,True) for d in us),arb(0))
def optimize(ls,us):
    D=len(ls);b=6;dv=np.array([float(x.mid()) for x in us])
    def fn(logs):
        s=np.exp(logs);z=s/dv
        corr=-.5*np.minimum(0,np.log(z));q=np.exp(-np.pi*np.maximum(z,1/z))
        return np.log(D+1)+np.pi*b*s+sum(corr+np.log1p(2*sum(q**(i*i) for i in range(1,7))))
    res=minimize_scalar(fn,method='bounded',bounds=(-10.,10.),options={'xatol':1e-11})
    k=round(np.exp(res.x)*10**7)
    def cost(j):
        s=arb(fmpq(j,10**7));w=arb(D+1).log()+arb.pi()*b*s
        a,bound=bounds(ls,us,s)
        return (w+a)/arb(2).log(),(w+bound)/arb(2).log()
    cen_lo,cen_hi=cost(k)
    h=max(100,math.ceil(k/10000))
    for attempt in range(8):
        assert h<k
        le_l,le_h=cost(k-h);ri_l,ri_h=cost(k+h)
        if le_l>cen_hi and ri_l>cen_hi:break
        h*=2
    else:raise ValueError('could not trap optimal cost')
    # Convex log cost; when both endpoints exceed f(center), the minimizer is inside.
    lower=2*cen_lo-max(le_h,ri_h)
    return dict(trial_S=f'{k}/10000000',optimum_S_bracket=[(k-h)/1e7,(k+h)/1e7],
                optimized_log2_node_lower=str(lower.lower()),optimized_log2_node_upper=str(cen_hi.upper()),bracket_attempts=attempt+1)
def verify(path,mode):
    start=time.monotonic();G,iphash=gram(path);D=len(G);S=200*(16*(D+1)*7-1).bit_length()
    case='written-degree-512' if path.name=='public.gp.gz' else path.name.split('.')[0]
    wpath=HERE/(case+'.triangular.npy.gz')
    if mode=='acquire':
        L=np.linalg.cholesky(G)
        trial=solve_triangular(L.T,np.diag(np.diag(L)),lower=False,check_finite=True)
        assert np.all(np.isfinite(trial)) and np.max(np.abs(trial))*SCALE<2**62
        T=np.rint(trial*SCALE).astype(np.int64)
        stream=io.BytesIO();np.save(stream,T,allow_pickle=False)
        put(wpath,gzip.compress(stream.getvalue(),mtime=0))
    T=np.load(io.BytesIO(gzip.decompress(wpath.read_bytes())),allow_pickle=False)
    assert T.shape==G.shape and np.array_equal(G,G.T) and np.all(np.diag(T)==SCALE) and not np.any(np.tril(T,-1))
    Z=fmpz_mat(T.tolist());A=fmpz_mat(G.tolist());prod=A*Z
    upper=[sum((Z[i,j]*prod[i,j] for i in range(j+1)),0) for j in range(D)]
    assert all(v>0 for v in upper)
    num=math.prod(map(int,upper));den=SCALE**(2*D)
    assert den<=num<2*den
    P=arb(fmpq(num,den));us=[arb(fmpq(v,SCALE**2)) for v in upper];ls=[v/P for v in us]
    lt,ht=bounds(ls,us,S)
    log2_low=(lt/arb(2).log()).lower();log2_high=(ht/arb(2).log()).upper()
    extra_low=lt.expm1().lower();extra_high=ht.expm1().upper()
    assert extra_low>0 and log2_low>0
    return dict(id=case,dimension=D,b=6,S=S,denominator=SCALE,depth=DEPTH,arb_bits=ctx.prec,gram_sha256=iphash,
        witness_sha256=sha(wpath.read_bytes()),pivot_product_upper_minus_one=str(arb(fmpq(num-den,den))),
        min_pivot_low=str(min(ls).lower()),max_pivot_low=str(max(ls).lower()),max_pivot_high=str(max(us).upper()),
        log2_R_lower=str(log2_low),log2_R_upper=str(log2_high),R_minus_1_lower=str(extra_low),R_minus_1_upper=str(extra_high),
        point_R_lower=str(lt.exp().lower()),point_R_upper=str(ht.exp().upper()),reciprocal_R_lower=str((-ht).exp().lower()),
        optimized_node_cost=optimize(ls,us),seconds=time.monotonic()-start,status='complete')
def main():
    if len(sys.argv)==3:
        row=verify(Path(sys.argv[2]),sys.argv[1]);print(json.dumps(row));return
    mode=sys.argv[1];assert mode in ('acquire','verify');records=[]
    for path in paths():
        t=time.monotonic()
        try:
            out=subprocess.run([sys.executable,'-B',__file__,mode,str(path)],capture_output=True,text=True,timeout=120)
            if out.returncode:raise RuntimeError(out.stderr)
            r=json.loads(out.stdout)
        except Exception as e:
            r=dict(id=path.name,status='timeout' if isinstance(e,subprocess.TimeoutExpired) else 'error',reason=repr(e))
        r['process_seconds']=time.monotonic()-t;records.append(r)
        print(r['id'],r['status'],r.get('log2_R_upper'),r.get('reason',''),r['process_seconds'],flush=True)
    put(HERE/(mode+'.json'),(json.dumps(records,indent=2)+'\n').encode())
if __name__=='__main__':main()
