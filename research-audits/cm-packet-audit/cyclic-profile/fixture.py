"""Construct the fixed presentation and seal independent expected words."""
import gzip,hashlib,json
from pathlib import Path
from flint import fmpq_mat,fmpz_mat
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
def eye(n):return fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)])
def exact(a):
    z,d=a.numer_denom();assert d==1;return z
def block(a,b,c,d):return fmpq_mat([x+y for x,y in zip(a.tolist(),b.tolist())]+[x+y for x,y in zip(c.tolist(),d.tolist())])
def gp(a):return '['+';'.join(','.join(map(str,r)) for r in a.tolist())+']'
def scramble(n):
    counter=0
    def draw(m):
        nonlocal counter
        token=f'cyclic-profile-v1/20261206/{counter}'.encode();counter+=1
        return int.from_bytes(hashlib.sha256(token).digest(),'big')%m
    perm=list(range(n))
    for i in reversed(range(1,n)):
        j=draw(i+1);perm[i],perm[j]=perm[j],perm[i]
    signs=[1 if draw(2) else -1 for _ in range(n)]
    cols=[[int(i==perm[j])*signs[j] for i in range(n)] for j in range(n)]
    for _ in range(3*n):
        i=draw(n);j=draw(n-1);j+=j>=i;sg=1 if draw(2) else -1
        cols[i]=[a+sg*b for a,b in zip(cols[i],cols[j])]
    u=fmpz_mat(cols).transpose();assert abs(u.det())==1;return u
def generate():
    data=json.loads((ROOT/'experiments/nonfree_class_data.json').read_text())
    n,p,root=data['field_degree'],data['prime'],data['root'];assert (n,p,root)==(32,193,94)
    H=1+p*2**256;h=p*p*H;N=2*n;e=eye(n);z=fmpz_mat(n,n)
    shift=fmpz_mat([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
    numerator=p*e
    for i in range(n):numerator[i,0]=(pow(root,-i,p)+p//2)%p-p//2
    a=fmpq_mat(numerator)/p
    assert p*a.det()==1 and exact(a.inv()*shift*a)**n==-e
    u=fmpq_mat(data['coefficient_basis_numerator'])/int(data['basis_denominator'])
    assert (u.transpose()*u).det()==1
    basis=block(a,z,p*a,u)*scramble(N);inverse=basis.inv()
    g=exact(basis.transpose()*block(h*e,z,z,p**4*(H+1)*e)*basis)
    j=exact(inverse*block(shift,z,z,shift)*basis)
    assert j.transpose()*g*j==g and j**n==-eye(N)
    raw=('G='+gp(g)+';\nJ='+gp(j)+';\nh='+str(h)+';\n').encode()
    with (HERE/'public.gp.gz').open('xb') as out:out.write(gzip.compress(raw,mtime=0))
    expected=[]
    for i in range(n):
        word=exact(inverse*fmpz_mat(N,1,[int(k==i) for k in range(N)]));assert (word.transpose()*g*word)[0,0]==h
        v=list(map(int,word.entries()));expected.extend([v,[-k for k in v]])
    with (HERE/'private-check.json').open('x') as out:json.dump(dict(expected_words=expected,index=p*p*H**n,H=H),out)
    return dict(public_sha256=hashlib.sha256(raw).hexdigest(),public_bytes=len(raw),max_gram_bits=max(abs(int(x)).bit_length() for x in g.entries()),max_action_bits=max(abs(int(x)).bit_length() for x in j.entries()))
