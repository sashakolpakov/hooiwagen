"""Standalone exact affine gate, on fixed words and on the entire finite quotient."""
from pathlib import Path
from fractions import Fraction
import hashlib, json, gzip, math, time
from flint import fmpz_poly, fmpq_poly, fmpz, arb, acb, ctx
HERE=Path(__file__).resolve().parent
def write_hnf(index,root,n):
    rows=[[index if i==0 else -pow(root,i,index)%index]+[int(i==j)for j in range(1,n)]for i in range(n)]
    def emit(row):return ('['+' '.join(map(str,row))+']\n').encode()
    return b'['+b''.join(map(emit,rows))+b']\n256 512 0\n'+emit([1]+[0]*255+[1])
def multiply(a,b):
    out=[Fraction(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):out[i+j]+=v*w
    return out
def low_tail(w,cap,m,r,coeff):
    n=256;t=Fraction(cap,n*w)
    c=[t]+[-Fraction(49*4**j,968*j*j*math.comb(2*j,j))for j in range(1,m+1)]
    moments=[Fraction(1)];prod=[Fraction(1)]
    for _ in range(r):
        prod=multiply(prod,c)
        moments.append(sum(v*Fraction(math.comb(2*i,i),4**i)for i,v in enumerate(prod)))
    u=[Fraction(1)]+[Fraction(0)]*r
    for _ in range(n):
        u=[sum(math.comb(i,j)*u[i-j]*moments[j]for j in range(i+1))for i in range(r+1)]
    h=list(map(Fraction,coeff));assert h[0]==1 and min(h)>=0 and 2*(len(h)-1)==r and r*m<=16
    return sum(v*u[i]/n**i for i,v in enumerate(multiply(h,h)))
def run():
    tick=time.process_time();data=json.loads(gzip.decompress((HERE/'data.json.gz').read_bytes()))
    n=256;P=data['P'];r=data['r'];p=23525401537537;d=2*p;ctx.prec=176
    hnf=write_hnf(P,r,n);assert hashlib.sha256(hnf).hexdigest()=='c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71'
    roots=[pow(r,j,P)for j in range(n)]; x,y=data['xy'];W=data['words']
    assert all(len(w)==n and sum(c*a for c,a in zip(w,roots))%P==0 for w in [x,y]+W)
    assert [sum(c*c for c in w)for w in [x,y]+W]==[601161490,655135883,546724354,551050234,467271775]
    phi=fmpz_poly([1]+[0]*(n-1)+[1]);phiQ=fmpq_poly(phi);one,ix,_=fmpq_poly(x).xgcd(phiQ);assert one==1 and fmpq_poly(x)*ix%phiQ==1
    det=abs(int(fmpz_poly(x).resultant(phi)));assert fmpz(p).is_prime()and det%P==0 and det//P%16==8 and (det//P)%(8*p)==0 and det//P%p**2
    G=det//(P*8*p);uy=fmpq_poly(y)*ix%phiQ;M=int(uy.denom());a=[int(M*uy[i]) for i in range(n)]
    assert M%p==0;rho=a[1]*pow(a[0],-1,p)%p;assert pow(rho,n,p)==p-1 and all((c-a[0]*pow(rho,i,p))%p==0 for i,c in enumerate(a))
    for mask in (3,6,12):
        pp=fmpz_poly([(mask>>(i%4))&1 for i in range(n)])*fmpz_poly(x)%phi
        assert all(int(pp[i])%2==0 for i in range(n)) and sum(int(pp[i])//2*roots[i]for i in range(n))%P==0
    # One fixed integer frequency shape; its convolution kills both primary components.
    g=[0]*n;weight=data['weight']
    for j,c in data['g']:g[j]=c
    assert sum(c*pow(rho,-j,p)for j,c in data['g'])%p==0 and len({sum(g[j::4])%2 for j in range(4)})==1
    spec=[]
    for k in range(1,n,2):
        v=[acb(arb(k*j)/n).exp_pi_i()for j in range(n)]
        residual=abs(sum(c*z for c,z in zip(x,v)))**2-weight*abs(sum(c*v[i] for i,c in data['g']))**2
        assert residual>0;spec.append(int(residual.lower().floor().unique_fmpz()))
    gi=fmpq_poly(g)*ix%phiQ
    assert (gi*fmpq_poly(y)%phiQ).denom()==G and G>16**256
    report=[];ids={(0,1)}
    for w in W:
        z=fmpq_poly(w)*ix%phiQ;M=int(z.denom());a=[int(M*z[i]) for i in range(n)]
        signs={(sgn*d*c%M//math.gcd(d*c,M),M//math.gcd(d*c,M)) for c in a for sgn in (1,-1)}
        assert len(signs)==512 and not signs.intersection(ids);ids|=signs
        v=fmpq_poly(w)*gi%phiQ;M=int(v.denom());nums=[int(M*v[j])for j in range(n)]
        value=(weight*sum(((c+M//2)%M-M//2)**2 for c in nums)+M*M-1)//(M*M)
        assert value>31197725;report.append(value)
    fractions=[]
    for row in data['majorants']:
        val=low_tail(weight,row['B'],row['degree'],row['moment_order'],row['square_majorant'])
        assert val==Fraction(*row['pass_upper_fraction'])
        fractions.append(dict(cap=row['B'],passing_rational=[val.numerator,val.denominator],pass_float=float(val),whole_groups_covered_at_least=G-G*val.numerator//val.denominator))
    result=dict(whole_group_index=G,full_affine_floors=report,nonoverlapping_affine_cosets=len(ids)-1,distinct_original_xR_classes=(len(ids)-1)*8*p,frequency_slack=min(spec),uniform_bounds=fractions,cpu=time.process_time()-tick)
    (HERE/'verified.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(report,[v['pass_float']for v in fractions],round(result['cpu'],3))
if __name__=='__main__':run()
