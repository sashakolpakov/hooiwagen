"""Independent signed tree, original HNF, exact congruence lattice, Fourier and original-word checks."""
from pathlib import Path
import gzip,hashlib,json,math,re,subprocess,time,resource,sys
import numpy as np
from flint import fmpz_mat as Mat, fmpz_poly as Poly, fmpz, acb, arb,ctx
D=Path(__file__).resolve().parent
DATA=json.loads(gzip.decompress((D/'proof-data.json.gz').read_bytes()))
read=lambda p:json.loads(p.read_bytes())
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,d):p.write_text(json.dumps(d,separators=(',',':'))+'\n')
def pd(C):
    # Sylvester via no-exchange fraction-free elimination and leading minors.
    U,_,order,rank=C._fflu(); assert rank==C.nrows() and order==list(range(rank))and min(U[i,i]for i in range(rank))>0
def signed_run(name,gram,den_sq,cap,div,spectral_floor=None):
    n=gram.nrows();scale=8192 if n==48 else 256
    ch=np.linalg.cholesky(np.asarray(gram.tolist(),float)/den_sq)
    T=np.rint(ch*(scale*(.998 if n==48 else .99))).astype(np.int64)
    assert all(T[i,j]==0 for i in range(n)for j in range(i+1,n))
    tm=Mat(T.tolist());tt=tm*tm.transpose()
    if spectral_floor is None:
        pd(scale**2*gram-den_sq*tt)
    else:
        assert n==256 and den_sq==1
        error=99**2*scale**2*gram-100**2*tt
        norm_bound=max(sum(abs(int(v)) for v in row)for row in error.tolist())
        assert norm_bound<(100**2-99**2)*scale**2*spectral_floor
    radius=cap*scale**2//div
    inp=f'{n} {radius} 900000000\n'+'\n'.join(' '.join(map(str,T[i,:i+1])) for i in range(n))
    t=time.monotonic();res=subprocess.run([str(D/'replay')],input=inp,text=True,capture_output=True,check=True,timeout=450)
    nodes=int(res.stderr);leaves=[list(map(int,line.split()))for line in res.stdout.splitlines()]
    assert all(len(z)==n for z in leaves)
    print(name,nodes,len(leaves),round(time.monotonic()-t,3),flush=True)
    return nodes,leaves
def matrix_source():
    P=DATA['P'];r=DATA['r'];x,y=DATA['xy'];powr=[pow(r,i,P) for i in range(256)]
    rows=[[P if i==0 else -powr[i]%P]+[int(i==j)for j in range(1,256)]for i in range(256)]
    fmt=lambda v:('['+' '.join(map(str,v))+']\n').encode()
    official=b'['+b''.join(map(fmt,rows))+b']\n256 512 0\n'+fmt([1]+[0]*255+[1])
    assert hashlib.sha256(official).hexdigest()=='c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71'
    assert pow(r,256,P)==P-1 and all(sum(z*b for z,b in zip(w,powr))%P==0 for w in (x,y))
    assert all(len(w)==256 for w in (x,y)) and [sum(z*z for z in w)for w in (x,y)]==[601161490,655135883]
    X=Mat([[-a for a in x[-i:]]+x[:-i] if i else x for i in range(256)])
    assert abs(X.det())==abs(Poly(x).resultant(Poly([1]+[0]*255+[1])))
    ratios=Mat([y])*X.inv();num,den=ratios.numer_denom();p=23525401537537
    assert fmpz(p).is_prime()and den%p==0 and (abs(X.det())//P)%p==0 and (abs(X.det())//P)%p**2!=0
    assert num*X==den*Mat([y]) and math.gcd(int(den),*(int(a)for a in num.tolist()[0]))==1
    rho=int(num[0,1])*pow(int(num[0,0]),-1,p)%p
    assert pow(rho,256,p)==p-1 and all(int(num[0,j])%p==int(num[0,0])*pow(rho,j,p)%p for j in range(256))
    return P,r,x,y,X,p,rho
def verify():
    t0=time.process_time();wall=time.monotonic();ctx.prec=192
    P,r,x,y,X,p,rho=matrix_source();cap=601161490
    positions=DATA['positions'];Q=Mat(DATA['Q']);L=Mat(DATA['L'])
    assert len(set(positions))==48 and all(0<=j<256 for j in positions)and Q==Q.transpose()
    pd(Q);assert abs(L.det())==p**47
    for b in L.tolist():
        s=int(b[0])*pow(rho,-positions[0],p)%p
        assert all((int(c)-s*pow(rho,k,p))%p==0 for c,k in zip(b,positions))
    terms=DATA['terms']
    # Direct root evaluation of each sparse filter and of the independent complex window symbol.
    pairs=[[int(Q[i,j]) for j in range(48)] for i in range(48)]
    window_slack=[];filter_slack=[];original_spectrum=[]
    for k in range(1,256,2):
        ome=[acb(arb((k*j)%512)/256).exp_pi_i() for j in range(256)]
        H=abs(sum(a*z for a,z in zip(x,ome)))**2
        original_spectrum.append(int(H.lower().floor().unique_fmpz()))
        v=[ome[j]for j in positions]
        vv=sum(a.conjugate()*sum(c*b for c,b in zip(row,v))for a,row in zip(v,pairs))
        assert vv.imag.contains(0)
        one=H-vv.real
        two=H-sum(w*abs(sum(c*ome[j] for j,c in g))**2 for w,g,b in terms)
        assert one>0 and two>0
        window_slack.append(int(one.lower().floor().unique_fmpz()));filter_slack.append(int(two.lower().floor().unique_fmpz()))
    # Original nonzero fractional positive control at its attained physical squared grade.
    w=DATA['positive_word'];qw=sum(z*z for z in w);assert len(w)==256 and sum(z*pow(r,j,P) for j,z in enumerate(w))%P==0
    bn,bd=(Mat([w])*X.inv()).numer_denom();assert int(bd)==p and bn*X==p*Mat([w])
    b=list(map(int,bn.tolist()[0]));s=b[0]%p;assert s and all((c-s*pow(rho,j,p))%p==0 for j,c in enumerate(b))
    local=[]
    for j in range(256):
        cc=Mat([[b[i]for i in positions]]);local.append(int((cc*Q*cc.transpose())[0,0]))
        b=[-b[-1]]+b[:-1]
    torus=sum(weight*sum(((s*bf*pow(rho,j,p)+p//2)%p-p//2)**2 for j in range(256))for weight,g,bf in terms)
    assert 256*min(local)<=sum(local)<=qw*p*p and torus<=qw*p*p
    physical_numerators=list(map(int,bn.tolist()[0]))
    direct_torus=0
    for weight,g,bf in terms:
        for i in range(256):
            num=sum(sign*physical_numerators[(i-j)%256]*(1 if i>=j else -1)for j,sign in g)
            direct_torus+=weight*((num+p//2)%p-p//2)**2
    assert direct_torus==torus
    positive_scalar=s
    positive_orbit=min(s*pow(rho,j,p)%p for j in range(512))
    G=L*Q*L.transpose();nodes,leaves=signed_run('fractional',G,p*p,cap,256);good=set();counts={}
    for z in leaves:
        b=Mat([z])*L;grade=int((b*Q*b.transpose())[0,0]);s=int(b[0,0])*pow(rho,-positions[0],p)%p
        if grade*256<=cap*p*p and s:
            good.add(min(s*pow(rho,j,p)%p for j in range(512)))
    assert sorted(good)==DATA['orbits']
    for s in sorted(good):
        floor=0
        for w,g,b in terms:
            assert w>0 and b==sum(c*pow(rho,-j,p)for j,c in g)%p
            floor+=w*sum(((s*b*pow(rho,j,p)+p//2)%p-p//2)**2 for j in range(256))
        assert floor>cap*p*p
        counts[s]=floor//(p*p)
    ni,zs=signed_run('principal',X*X.transpose(),1,cap,1,min(original_spectrum))
    shell=[]
    for row in (Mat(zs)*X).tolist():
        w=list(map(int,row));q=sum(v*v for v in w)
        if 0<q<=cap:shell.append(w)
    rotations=X.tolist();rotations=[list(map(int,row)) for row in rotations]
    assert sorted(shell)==sorted(rotations+[[-a for a in row]for row in rotations])and len(shell)==len(set(map(tuple,shell)))==512
    original_powers=[pow(r,j,P) for j in range(256)]
    assert all(sum(a*b for a,b in zip(w,original_powers))%P==0 and sum(a*a for a in w)==cap for w in shell)
    ch=resource.getrusage(resource.RUSAGE_CHILDREN);receipt=dict(cap=cap,index_bits=int(abs(X.det())//(P*p)).bit_length(),p=p,rho=rho,
        fraction_nodes=nodes,fraction_leaves=len(leaves),orbits=counts,min_orbit_floor=min(counts.values()),principal_nodes=ni,principal_leaves=len(zs),
        positive_q=qw,positive_scalar=positive_scalar,positive_orbit=positive_orbit,positive_window_upper=(256*min(local)+p*p-1)//(p*p),positive_sparse_floor=torus//(p*p),signed_shell=512,canonical_shell_sha256=hashlib.sha256(json.dumps(sorted(shell),separators=(',',':')).encode()).hexdigest(),window_slack=min(window_slack),
        sparse_slack=min(filter_slack),original_hnf_sha256='c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71',verifier_cpu=time.process_time()-t0,
        child_cpu=ch.ru_utime+ch.ru_stime,elapsed=time.monotonic()-wall)
    write(D/'verified.json',receipt);print(receipt,flush=True)
if __name__=='__main__':verify()
