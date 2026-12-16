"""Independent all-sign verification of the whole mixed quotient plus direct full-dimensional affine rechecks."""
from pathlib import Path
import sys,gzip,json,subprocess,time,resource,hashlib
import numpy as np
from math import isqrt
E=Path(__file__).resolve().parent;sys.path.insert(0,str(E.parent))
from verify import matrix_source,DATA,D,Mat,pd,signed_run
def canonical(a,m,inv,p):
    return min((a*pow(inv,j,p)%p, ((m<<(j%4))|(m>>(4-j%4)))&15)for j in range(512))
def run():
    start=time.process_time();wall=time.monotonic();B=601161490;P,r,x,y,X,p,rho=matrix_source();d=2*p;inv=pow(rho,-1,p);Q=Mat(DATA['Q']);pos=DATA['positions'];terms=DATA['terms']
    det=int(abs(X.det()));assert det%P==0 and det//P%16==8 and (det//P)%(8*p)==0
    hnf=[pow(r,j,P)for j in range(256)]
    # Every dyadic binary generator lifts to an integral physical I word.
    for m in [3,6,12]:
        b=[(m>>(j%4))&1 for j in range(256)]
        integral=(Mat([b])*X).tolist()[0]
        assert all(z%2==0 for z in integral)and sum(int(v)//2*a for v,a in zip(integral,hnf))%P==0
    assert {j%4 for j in pos}==set(range(4))
    mL=Mat(json.loads(gzip.decompress((E/'basis.json.gz').read_bytes())));assert abs(mL.det())*(8*p)==d**48
    def readclass(b):
        a=int(b[0])*pow(rho,-pos[0],p)%p
        parity=[int(b[next(i for i,j in enumerate(pos)if j%4==j0)])%2 for j0 in range(4)];m=sum(v<<j for j,v in enumerate(parity))
        assert sum(parity)%2==0 and all((int(v)-a*pow(rho,j,p))%p==0 and int(v)%2==parity[j%4]for j,v in zip(pos,b))
        return canonical(a,m,inv,p)
    for v in mL.tolist():readclass(v)
    G=mL*Q*mL.transpose();nn,ls=signed_run('mixed-projection',G,d*d,B,256)
    numerator=(Mat(ls)*mL);weights=numerator*Q;labels=set();kept=0
    for v,w in zip(numerator.tolist(),weights.tolist()):
        if 256*sum(a*b for a,b in zip(v,w))<=B*d*d:
            labels.add(readclass(v));kept+=1
    assert (0,0) in labels;labels.remove((0,0))
    floors={};openlabels={};zero=0
    for a,m in sorted(labels):
        b=[(a*pow(rho,j,p)%p)for j in range(256)];b=[q+p*((((m>>(j%4))&1)-q)%2)for j,q in enumerate(b)]
        minimal=0
        for w,g,unused in terms:
            for j in range(256):
                c=sum(z*b[(j-jj)%256]*(-1 if jj>j else 1)for jj,z in g)%d;minimal+=w*min(c,d-c)**2
        floors[a,m]=(minimal+d*d-1)//(d*d)
        if floors[a,m]<=B:openlabels[a,m]=b
    print('exact-price',nn,len(ls),kept,len(labels),len(openlabels),flush=True)
    old=json.loads((E/'result.json').read_bytes());assert old['status']==0 and sorted((a,m,f)for (a,m),f in floors.items())==sorted(map(tuple,old['orbits']))
    # Permute all multiplier coordinates before obtaining the independent physical triangular bound.
    order=[(17*j+3)%256 for j in range(256)]
    xrows=X.tolist();A=Mat([xrows[i]for i in order]);G=A*A.transpose();scale=256
    T=np.rint(np.linalg.cholesky(np.asarray(G.tolist(),float))*(scale*.994)).astype(np.int64);Tm=Mat(T.tolist());pd(scale**2*G-Tm*Tm.transpose())
    offbound=isqrt(B*scale**2)+9;R=offbound**2
    inp='\n'.join(' '.join(str(int(c))for c in T[i,:i+1])for i in range(256));tests=[]
    openlabels[0,0]=[0]*256
    for (a,m),res in openlabels.items():
        v=[(res[j]+p)%d-p for j in order];target=[int((-2*cc+d)//(2*d))for cc in (Mat([v])*Tm).tolist()[0]]
        payload=f'256 {R} 180000000\n'+inp+'\n'+' '.join(map(str,target))+'\n'
        rr=subprocess.run([str(E/'affine')],input=payload,text=True,capture_output=True,timeout=180,check=True)
        z=[list(map(int,li.split()))for li in rr.stdout.splitlines()]
        found=[]
        for coeff in z:
            num=(Mat([[d*c+b for c,b in zip(coeff,v)]])*A).tolist()[0];assert all(t%d==0 for t in num);w=[int(t//d)for t in num]
            if sum(t*t for t in w)<=B:found.append(w)
        if a or m:assert not found
        else:
            sh=[list(map(int,rr))for rr in xrows];assert sorted(found)==sorted([[0]*256]+sh+[[-c for c in rr]for rr in sh])
        tests.append(dict(a=a,m=m,nodes=int(rr.stderr),emitted=len(z),physical=len(found)))
        print(a,m,int(rr.stderr),len(z),len(found),flush=True)
    children=resource.getrusage(resource.RUSAGE_CHILDREN);out=dict(B=B,quotient=8*p,ambient_index_bits=(det//(P*p*8)).bit_length(),node_count=nn,traversal_leaves=len(ls),true_leaves_including_zero=kept,nonzero_orbits=len(labels),sparse_eliminated=len(labels)-len(openlabels)+1,physical_affine_controls=tests,signed_firsts=512,verifier_cpu=time.process_time()-start,compiled_cpu=children.ru_utime+children.ru_stime,wall=time.monotonic()-wall)
    (E/'verified.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print(out,flush=True)
if __name__=='__main__':run()
