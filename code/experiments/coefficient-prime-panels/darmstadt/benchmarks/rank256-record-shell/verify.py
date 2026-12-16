"""Offline verification of the record-467 principal lattice and its full small-prime enlargement."""
from pathlib import Path
import numpy as np
import gzip,hashlib,json,subprocess,time,resource
from flint import fmpz,fmpz_mat as Mat,fmpz_poly as Poly,arb,acb,ctx
E=Path(__file__).resolve().parent
def both(T,radius,limit):
    n=len(T);tri='\n'.join(' '.join(map(str,row[:j+1]))for j,row in enumerate(T))
    tick=time.monotonic();c0=resource.getrusage(resource.RUSAGE_CHILDREN)
    pr=subprocess.run([str(E/'replay')],input=f'{n} {radius} {limit}\n'+tri+'\n',text=True,capture_output=True,check=True,timeout=45)
    c1=resource.getrusage(resource.RUSAGE_CHILDREN);return int(pr.stderr),[list(map(int,line.split()))for line in pr.stdout.splitlines()],c1.ru_utime+c1.ru_stime-c0.ru_utime-c0.ru_stime
def positive(A):
    C,_,perm,rank=A._fflu();assert rank==A.nrows()and perm==list(range(rank))and min(C[i,i]for i in range(rank))>0
def run():
    st=time.process_time();data=json.loads(gzip.decompress((E/'data.json.gz').read_bytes()));P,r,p,rho,x=[data[k]for k in('P','r','p','rho','x')];n=256;ctx.prec=192;B=sum(c*c for c in x)
    assert B==467271775 and fmpz(p).is_prime() and pow(rho,n,p)==p-1
    pw=[pow(r,j,P)for j in range(n)]
    def fmt(v):return ('['+' '.join(map(str,v))+']\n').encode()
    rows=[[P if j==0 else -pw[j]%P]+[int(j==i)for i in range(1,n)] for j in range(n)]
    raw=b'['+b''.join(map(fmt,rows))+b']\n256 512 0\n'+fmt([1]+[0]*255+[1])
    assert hashlib.sha256(raw).hexdigest()=='c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71'
    assert pow(r,256,P)==P-1 and sum(c*z for c,z in zip(x,pw))%P==0
    rot=[[-v for v in x[-j:]]+x[:-j]if j else x for j in range(n)];X=Mat(rot)
    norm=abs(int(Poly(x).resultant(Poly([1]+[0]*255+[1]))));assert abs(X.det())==norm and norm%P==0 and (norm//P)%p==0 and (norm//P)%p**2
    a=Mat([[pow(rho,j,p) for j in range(n)]]);yy=(a*X).tolist()[0];assert all(t%p==0 for t in yy);y=[int(t//p)for t in yy]
    Y=Mat([y]+rot[1:]);assert abs(Y.det())*p==norm and all(sum(int(c)*v for c,v in zip(row,pw))%P==0 for row in Y.tolist())
    S=data['pos'];Q=Mat(data['Q']);L=Mat(data['L']);assert len(set(S))==48 and Q==Q.transpose();positive(Q)
    assert abs(L.det())==p**47
    for z in L.tolist():
        s=int(z[0])*pow(rho,-S[0],p)%p;assert all((int(t)-s*pow(rho,j,p))%p==0 for t,j in zip(z,S))
    vals=Q.tolist();lack=[];spec=[]
    for k in range(1,n,2):
        omega=[acb(arb((k*j)%512)/256).exp_pi_i()for j in range(n)]
        H=abs(sum(c*z for c,z in zip(x,omega)))**2;spec.append(int(H.lower().floor().unique_fmpz()))
        v=[omega[j]for j in S];window=sum(z.conjugate()*sum(w*t for w,t in zip(row,v))for z,row in zip(v,vals));assert window.imag.contains(0);sl=H-window.real;assert sl>0;lack.append(int(sl.lower().floor().unique_fmpz()))
    G=L*Q*L.transpose();scale=8192;T=np.rint(.998*scale*np.linalg.cholesky(np.asarray(G.tolist(),float)/p**2)).astype(np.int64);tm=Mat(T.tolist());positive(scale**2*G-p**2*tm*tm.transpose())
    nodes,zs,tc=both(T,scale**2*B//n,100000000);rawhits=len(zs);labels=set()
    for z in zs:
        bp=Mat([z])*L
        if int((bp*Q*bp.transpose())[0,0])*n<=p**2*B:labels.add(int(bp[0,0])*pow(rho,-S[0],p)%p)
    assert labels=={0}
    order=[(31*j+17)%n for j in range(n)];A=Mat([rot[j]for j in order]);phys=A*A.transpose();S0=512;T=np.rint(.995*S0*np.linalg.cholesky(np.asarray(phys.tolist(),float))).astype(np.int64);mT=Mat(T.tolist())
    diff=995**2*S0**2*phys-1000**2*mT*mT.transpose();err=max(sum(abs(int(c))for c in row)for row in diff.tolist());assert err<(1000**2-995**2)*S0**2*min(spec)
    n2,zz,t2=both(T,S0**2*B,150000000);emitted=Mat(zz)*A;hits=[]
    for row in emitted.tolist():
        w=list(map(int,row));q=sum(c*c for c in w)
        if 0<q<=B:
            assert sum(c*b for c,b in zip(w,pw))%P==0 and q==B
            hits.append(w)
    assert sorted(hits)==sorted(rot+[[-c for c in v]for v in rot]) and len(set(map(tuple,hits)))==512
    sig=hashlib.sha256(json.dumps(sorted(hits),separators=(',',':')).encode()).hexdigest()
    doc=dict(q=B,p=p,index_in_ambient_bits=(norm//(P*p)).bit_length(),fourier_slack=min(lack),projected_visits=nodes,projected_lower_leaves=rawhits,nonprincipal_orbits=0,projected_cpu=tc,principal_nodes=n2,principal_lower_leaves=len(zz),principal_cpu=t2,signed_firsts=len(hits),shell_sha256=sig,processing_cpu=time.process_time()-st)
    (E/'verified.json').write_text(json.dumps(doc,separators=(',',':'))+'\n');print(doc,flush=True)
if __name__=='__main__':run()
