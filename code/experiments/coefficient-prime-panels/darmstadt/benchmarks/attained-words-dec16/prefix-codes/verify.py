"""Verify the finite sphere certificates and optionally their signed physical provenance."""
import argparse
import gzip
import hashlib
import json
import struct
from fractions import Fraction
from math import factorial
from pathlib import Path
from time import process_time
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mat, fmpz_mat, fmpz, nmod_mat

HERE = Path(__file__).resolve().parent
OFFICIAL = (
    '3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf',
    '19d52d8f7dfd33519108f26020af59fdb73d4430901798b3f018216c4881ff6d',
)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def harmonics(n, length):
    powers = [Q(1)]
    for j in range(length):
        powers.append(powers[-1]*(Q(n-2,2)+j))
    bank = []
    for j in range(length+1):
        terms = [Q(0)]*(j+1)
        for a in range(j//2+1):
            terms[j-2*a] = ((-1)**a * powers[j-a] * 2**(j-2*a)
                            / (factorial(a)*factorial(j-2*a)))
        poly = Poly(terms)
        assert poly(1) > 0
        bank.append(poly / poly(1))
    return bank

def dl(n, k, s, even):
    assert 0 < s < Q(1,2)
    x = Poly([0,1])
    w = (x-s)*(x+1) if even else x-s
    degree = 2*k+w.degree()
    moments = [Q(1),Q(0)]
    for j in range(2,degree+1):
        moments.append(moments[j-2]*Q(j-1,n+j-2))
    def wm(i):
        return sum(w[j]*moments[i+j] for j in range(w.degree()+1))
    rhs = fmpq_mat([[1]]*(k+1))
    system = fmpq_mat([[wm(i+j) for j in range(k+1)] for i in range(k+1)])
    g = Poly(list(system.solve(rhs).entries()))
    assert g.degree()==k and all(sum(c*wm(i+j) for j,c in enumerate(g))==1 for i in range(k+1))
    f = w*g*g
    assert f.degree()==degree
    bank = harmonics(n,degree)
    residual = f
    coefficients = [Q(0)]*(degree+1)
    for j in range(degree,-1,-1):
        coefficient = residual[j]/bank[j][j]
        assert coefficient >= 0
        coefficients[j] = coefficient
        residual -= coefficient*bank[j]
    constant = coefficients[0]
    assert residual == 0 and constant > 0
    assert constant == sum(c*moments[j] for j,c in enumerate(f))
    assert sum(coefficients) == f(1)
    return int((f(1)/constant).floor()), min(coefficients)>0

def atan_bounds(q):
    pieces = [Fraction((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(25)]
    return sum(pieces[:-1]),sum(pieces)
def independent_pi():
    a,b=atan_bounds(5)
    c,d=atan_bounds(239)
    # tan(4 atan(1/5)-atan(1/239)) = 1 in the first quadrant.
    lo,hi=16*a-4*d,16*b-4*c
    assert Fraction(314159,100000)<lo<hi<Fraction(22,7)
    scale=10**25
    return [Fraction((lo*scale).__floor__(),scale),Fraction((hi*scale).__ceil__(),scale)]

def ball_grade(r,det,s,count,pi):
    # (radius of packing sphere)^2 = squared minimum / 4.
    gamma=Fraction(1)
    for i in range(r%2+2,r+1,2):
        gamma*=Fraction(i,2)
    if r%2:gamma/=2 # Gamma(3/2)/sqrt(pi)=1/2
    x=det*(count*gamma)**2*(2*(1-s))**r/pi**(r-(r%2))
    return int(fmpz(x.numerator//x.denominator).root(r))

def bl_grade(r,det):
    # Gamma(2+r/2) tested independently by the double-factorial recurrence.
    factor=Fraction(1,2) if r%2 else Fraction(1)
    for j in range(r%2+2,r+3,2):
        factor*=Fraction(j,2)
    x=det*2**r*factor**2/Fraction(314159,100000)**(r-(r%2))
    return int(fmpz(x.numerator//x.denominator).root(r))


def check_prices(data):
    prices={}
    for r in range(112,161):
        prices[r]=[]
        for i,(degree,cosine,count) in enumerate(data['codes'][str(r)]):
            s=Fraction(cosine)
            rebuilt,strict=dl(r,degree,Q(s.numerator,s.denominator),bool(i))
            if rebuilt!=count or not strict:
                raise ValueError(f'invalid harmonic certificate at rank {r}')
            prices[r].append((s,rebuilt))
    pi=independent_pi()
    expected={(s,name) for s in range(2) for name in ('unchanged','ascending','boundary')}
    assert {(case['seed'],case['order']) for case in data['tables']}==expected and len(data['tables'])==len(expected)
    for case in data['tables']:
        bound=case['record']
        assert len(case['rows'])==49
        for r,row in zip(range(112,161),case['rows']):
            nr,det_hex,qodd,qeven,qb=row
            det=int(det_hex,16)
            assert nr==r and det>0 and bl_grade(r,det)==qb
            for q,(s,count) in zip((qodd,qeven),prices[r]):
                assert all(ball_grade(r,det,s,count,v)==q for v in pi)
        first=next(row for row in case['rows'] if min(row[2:])<bound)
        assert first[0]==case['first'] and next(row[0] for row in case['rows'] if row[-1]<bound)==case['first_blichfeldt']
        print(f"seed {case['seed']}, {case['order']}: rank {first[0]}, squared bound {min(first[2:])}, record {bound}")

def official_wire(P,r,seed):
    n=512
    assert 0<r<P and pow(r,n,P)==P-1
    state=hashlib.sha256()
    first=[P]+[(-pow(r,j,P))%P for j in range(1,n)]
    state.update(b'[')
    for i in range(n):
        row=[str(first[i])]+[str(int(i==j)) for j in range(1,n)]
        state.update(('['+' '.join(row)+']\n').encode('ascii'))
    state.update(f']\n512 1024 {seed}\n'.encode('ascii'))
    state.update(('['+' '.join(['1']+['0']*511+['1'])+']\n').encode('ascii'))
    return state.hexdigest()

def check_geometry(data,files,basis_paths):
    assert len(files)==2 and [f['seed'] for f in files]==[0,1]
    for fixture in files:
        seed=fixture['seed'];P=int(fixture['modulus'],16);r=int(fixture['root'],16)
        powers=[pow(r,i,P) for i in range(512)]
        assert official_wire(P,r,seed)==fixture['hnf_sha']==OFFICIAL[seed]
        def member(w):
            return len(w)==512 and sum(a*b for a,b in zip(w,powers))%P==0
        raw=gzip.decompress((HERE/fixture['physical_file']).read_bytes())
        assert digest(raw)==fixture['physical_raw_sha'] and len(raw)==160*512*4+2*160*160*2
        base=fmpz_mat(160,512,struct.unpack_from('<81920i',raw));A=base.tolist()
        assert all(member(row) for row in A)
        if basis_paths[seed]:
            import numpy as np
            name=Path(basis_paths[seed])
            assert digest(name.read_bytes())==fixture['historical_full_npy']
            original=np.load(name,allow_pickle=False)
            assert original.shape==(512,512) and original[:160].tolist()==A
        incumbent=fixture['signed_incumbent']
        assert member(incumbent) and sum(a*a for a in incumbent)==fixture['incumbent']
        assert nmod_mat(A,65537).rank()==160 and nmod_mat(A+[incumbent],65537).rank()==161
        assert [v['order'] for v in fixture['arms']]==['unchanged','ascending','boundary']
        for arm_idx,arm in enumerate(fixture['arms']):
            if arm_idx:
                off=160*512*4+(arm_idx-1)*160*160*2
                change=fmpz_mat(160,160,struct.unpack_from('<25600h',raw,off))
                assert abs(change.det())==1
                mat=change*base
            else:
                mat=base
            ordinary=fmpz_mat([arm['coeff_original160']])*base
            local=fmpz_mat([arm['coeff112']+[0]*48])*mat
            assert ordinary==local
            word=[int(a) for a in ordinary.entries()]
            assert member(word) and sum(v*v for v in word)==arm['attained']
            assert digest(struct.pack('<512q',*word))==arm['signed_word_sha']
            table=next(x for x in data['tables'] if x['seed']==seed and x['order']==arm['order'])
            assert fixture['incumbent']==table['record']
            ff,last,perm,nr=(mat*mat.transpose())._fflu()
            assert nr==160 and perm==list(range(160))
            for row in table['rows']:
                k,h=row[:2]
                assert ff[k-1,k-1]==int(h,16)
            for k in (table['first']-1,table['first']):
                head=fmpz_mat(mat.tolist()[:k])
                assert (head*head.transpose()).det()==ff[k-1,k-1]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--determinants-only',action='store_true',help='assume the supplied positive Gram determinants')
    parser.add_argument('--basis0',help='optionally authenticate base ancestry against the full seed-zero .npy')
    parser.add_argument('--basis1',help='optionally authenticate base ancestry against the full seed-one .npy')
    args=parser.parse_args()
    assert not (args.determinants_only and (args.basis0 or args.basis1))
    tick=process_time()
    data=json.loads(gzip.decompress((HERE/'tables.json.gz').read_bytes()))
    check_prices(data)
    if not args.determinants_only:
        check_geometry(data,json.loads((HERE/'fixtures.json').read_bytes()),[args.basis0,args.basis1])
    print(f"PASS ({'supplied determinants' if args.determinants_only else 'signed original rows'}), CPU {process_time()-tick:.3f} s")

if __name__=='__main__':
    main()
