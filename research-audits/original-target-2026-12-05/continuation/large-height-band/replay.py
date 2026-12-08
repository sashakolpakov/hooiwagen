"""A public-polynomial decoder, an independent private verifier, and two frozen fixtures."""
from fractions import Fraction
from functools import reduce
from hashlib import sha256
from itertools import combinations
import json,math,sys,time
from pathlib import Path
from flint import fmpz_mat,fmpq_mat,fmpq_poly,fmpz_poly
P=Path(__file__).resolve().parent
def write(f,obj):f.write_text(json.dumps(obj,indent=2)+'\n')
def read(f):return json.loads(f.read_bytes())
def digest(p):return sha256(p.read_bytes()).hexdigest()
def bits(m):return max(abs(int(x)).bit_length() for x in m.entries())
def mh(m):
    h=sha256()
    for x in m.entries():
        x=int(x);v=abs(x).to_bytes((abs(x).bit_length()+7)//8,'big')
        h.update(bytes([x<0])+len(v).to_bytes(8,'big')+v)
    return h.hexdigest()
def negmul(a,b):
    n=len(a);s=[0]*n
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                r=i+j;s[r%n]+=(1 if r<n else -1)*x*y
    return s
def shift(a):return [-a[-1],*a[:-1]]
def conj(a):return [a[0],*[-x for x in reversed(a[1:])]]
def multmat(a):
    n=len(a);v=list(a);cols=[]
    for j in range(n):cols.append(v);v=shift(v)
    return fmpz_mat(cols).transpose()
def eyes(n):return fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)])
def freeze():
    if (P/'manifest.json').exists():raise RuntimeError('already frozen')
    n=64;pub=[];priv=[]
    for b in (64,256):
        a=(1<<b)+1;h=[5*a+1,2*a]+[0]*(n-3)+[-2*a];u=[1,1,1]+[0]*(n-3)
        H=negmul(h,negmul(u,conj(u)));pub.append({'id':f'height{b}','public':H})
        priv.append({'id':f'height{b}','a':a,'hidden_profile':h,'hidden_chart':u})
    write(P/'public.json',pub);write(P/'verification-only.json',priv)
    write(P/'manifest.json',{f:digest(P/f) for f in ('public.json','verification-only.json','replay.py','protocol.json')})
    print(digest(P/'manifest.json'))
def inverse_in_field(a):
    n=len(a);F=fmpq_poly([1]+[0]*(n-1)+[1]);g,s,_=fmpq_poly(a).xgcd(F)
    assert g==1
    s=s%F
    assert (s*fmpq_poly(a))%F==1
    return s
def as_int(m):
    numer,den=m.numer_denom();assert den==1;return numer
def rank3mat(rows):
    return fmpz_mat([[v[i,j] for j in range(3)] for v,i in rows])
def decode(public):
    # The function receives neither the hidden chart nor its coefficients/height.
    started=time.perf_counter();n=len(public)
    W=multmat(public);assert W==W.transpose()
    inv=inverse_in_field(public);iv=[inv[i] for i in range(n)]
    Hcols=[]
    for j in range(3):Hcols.append(iv);iv=shift(iv)
    seed=fmpq_mat(Hcols).transpose()
    E=fmpz_mat([[int(i==j) for j in range(3)] for i in range(n)])
    assert W*seed==E
    ri,C=seed.numer_denom(); C=int(C); Id=eyes(3)
    constraints=rank3mat([(C*Id,i) for i in range(3)]+[(ri,i) for i in range(n)])
    clock=time.perf_counter()
    rh=constraints.hnf()
    D=rank3mat([(rh,i) for i in range(3)])
    assert D.det()!=0 and not any(rh[i,j] for i in range(3,n+3) for j in range(3))
    B=as_int(C*D.inv()); block=as_int(seed*B)
    assert W*block==E*B and D*B==C*Id
    # Check equality of the constraint row lattice with D using exact minors.
    V=as_int(constraints*D.inv())
    assert V*D==constraints
    g=0;minor_count=0
    for i,j,k in combinations(range(n+3),3):
        d=rank3mat([(V,z) for z in (i,j,k)]).det()
        g=math.gcd(g,abs(int(d)));minor_count+=1
        if g==1:break
    assert g==1
    hnf_s=time.perf_counter()-clock
    clock=time.perf_counter()
    red,U=B.transpose().lll(transform=True,rep='zbasis',gram='exact',delta=0.99,eta=0.51)
    assert abs(U.det())==1 and U*B.transpose()==red
    gram=red*red.transpose()
    q=int(gram[0,0]);minor2=int(gram[0,0]*gram[1,1]-gram[0,1]**2);minor3=int(gram.det())
    good=(minor2>q*q and minor3>q*minor2)
    assert good,'3D Gram-Schmidt gap does not certify a unique short pair; report this case.'
    p=[int(red[0,i]) for i in range(3)]
    if p[1]<0:p=[-a for a in p]
    stripped=p[1:]+[0]*(n-3)+[-p[0]]
    assert stripped==conj(stripped) and stripped[0]-2*abs(stripped[1])>0
    assert 5*(stripped[0]-2*abs(stripped[1]))>=stripped[0]
    lll_s=time.perf_counter()-clock
    clock=time.perf_counter()
    F=fmpq_poly([1]+[0]*(n-1)+[1]);qr=(fmpq_poly(public)*inverse_in_field(stripped))%F
    assert qr.denom()==1
    adjusted=(fmpq_poly([0,0,1])*qr)%F
    assert adjusted.denom()==1
    rt=adjusted.numer().sqrt()
    assert rt*rt==adjusted.numer()
    u=[int(rt[i]) for i in range(n)]
    if next(x for x in u if x)<0:u=[-x for x in u]
    qi=[int(qr[i]) for i in range(n)]
    assert negmul(u,conj(u))==qi and negmul(stripped,qi)==public
    invu=inverse_in_field(u);assert invu.denom()==1
    ue=[int(invu[i]) for i in range(n)];G=multmat(stripped);M=multmat(u)
    assert M*multmat(ue)==eyes(n) and M.transpose()*G*M==W
    chart_s=time.perf_counter()-clock
    return {'n':n,'public_profile_bits':bits(W),'public_gram_content':reduce(math.gcd,public,0),
            'inverse_denominator_bits':C.bit_length(),'intersection_basis_column_bits':bits(B),
            'intersection_basis_sha256':mh(B),'intersection_determinant_bits':abs(int(B.det())).bit_length(),
            'verified_dual_minors_until_gcd_one':minor_count,'preimage_coeff_bits':bits(block),'lll_basis_bits':bits(red),
            'lll_basis_sha256':mh(red),'lll_transform_unimodular':True,'shortest_squared_bits':q.bit_length(),
            'second_GS_over_shortest_floor_log2_lower':minor2.bit_length()-(q*q).bit_length()-1,
            'third_GS_over_shortest_floor_log2_lower':minor3.bit_length()-(q*minor2).bit_length()-1,
            'complete_shortest_signed_count':2,'short_row_positive_center':p,'recovered_profile':stripped,
            'recovered_public_to_band_unit':u,'recovered_band_generator_in_public_basis':ue,
            'public_inverse_setup_seconds':time.perf_counter()-started-hnf_s-lll_s-chart_s,
            'hnf_basis_check_seconds':hnf_s,'lll_and_certificate_seconds':lll_s,
            'chart_recovery_seconds':chart_s,'total_seconds':time.perf_counter()-started}
def run():
    m=read(P/'manifest.json');assert all(digest(P/f)==h for f,h in m.items())
    out=[]
    # Only verification-only.json is read after decoding *both* public inputs.
    for row in read(P/'public.json'):
        try:res=decode(row['public'])
        except Exception as ex:res={'error':repr(ex)}
        out.append({'id':row['id'],**res});print(row['id'],res.get('error','decoded'),flush=True)
    for res,pr in zip(out,read(P/'verification-only.json'),strict=True):
        assert res['id']==pr['id']
        if 'error' in res:continue
        h=pr['hidden_profile'];u=pr['hidden_chart'];n=len(h)
        assert res['short_row_positive_center']==shift(h)[:3] and res['recovered_profile']==h
        assert res['recovered_public_to_band_unit']==u
        res['private_verification']={'band_profile_exact':True,'chart_up_to_sign':True,
                                     'raw_content':reduce(math.gcd,h,0),'kappa_bound':5}
    write(P/'results.json',{'manifest_sha256':digest(P/'manifest.json'),'cases':out})
if __name__=='__main__':
    if sys.argv[1:] == ['freeze']:freeze()
    else:run()
