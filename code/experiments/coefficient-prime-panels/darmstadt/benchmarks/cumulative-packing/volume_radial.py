"""Verify the bounded ball-volume radial packing rule on the five organizer inputs."""
import math
from pathlib import Path
from flint import arb,ctx,fmpq as Q
import verify

D=Path(__file__).resolve().parent
def angular(n,p,l,H,s,boxes,m=128,k=24):
    A=arb((1+s)/(1-s));h=arb(H);a=2*arb(l)*((1-h)/2)**p
    zeros=[arb(Q(b[0])).union(arb(Q(b[1]))) for b in boxes];assert all(h>z for z in zeros)
    alpha=[A*(1-z)/(h-z) for z in zeros];beta=[(1+z)/(h-z) for z in zeros]
    half=((1+h)/(A*(1-h))).sqrt()/(2*m);r=4*half;acc=arb(0);err=arb(0)
    nodes=[arb.legendre_p_root(k,i,weight=True) for i in range(k)]
    for i in range(m):
        x=(2*i+1)*half;x2=x*x;e=r*(2*x+r);b=1+A*x2;dl=b-A*e;assert dl>0
        upper=(x+r)**(n-2)*dl**(1-len(zeros))*(a*((1+A)**p-2*b**p+(b+A*e)**p)).exp()
        for ai,bi in zip(alpha,beta):upper*=abs(ai*x2-bi)+ai*e
        err+=4*half*upper*arb(Q(4,3))*arb(4)**(-2*k)
        for q,w in nodes:
            y=x+q*half;t=y*y;b=1+A*t
            val=y**(n-2)*b**(1-len(zeros))*(a*((1+A)**p-b**p)).exp()
            for ai,bi in zip(alpha,beta):val*=ai*t-bi
            acc+=w*half*val
    return (acc-err).union(acc+err)

def check(n,row):
    ctx.prec=320
    source=D/f'certificate-{n}.json'
    assert verify.sha(source)==row['angular_source']
    doc=verify.read(source);s,old,H=Q(doc['s']),Q(doc['H']),Q(row['H']);p=n//4;l=Q(4,3)
    assert old<H<Q(1,2) and (2*(1-H))**p>=2 and 2*l*p<=n
    g,b,f=verify.polynomial(n,doc,list(map(Q,doc['weights'])))
    critical=verify.signs(n,g,b,f,old,doc)
    assert len(doc['root_boxes'])==f.degree() and len(critical)==f.degree()+1
    assert f(old)>0 and all(Q(z[1])<old for z in doc['root_boxes'])
    for panels,order in [(128,24),(256,32),(512,40),(1024,48)]:
        interval=angular(n,p,l,H,s,doc['root_boxes'],panels,order)
        if interval<0:break
    else:raise ArithmeticError('Endpoint sign remained unresolved')
    def moment(t):
        z=arb(t);return 2*(z.exp()-1-z)/z**2
    ratio=moment(2*l)/moment(l)**2
    result=[]
    for case in doc['cases']:
        det=verify.official_digest(n,case['seed'],case)
        v=2*(1-arb(H))*(arb(math.factorial(n//2)*det)*arb(Q(doc['harmonic_ratio']))*ratio).root(n//2)/arb.pi()
        q=v.floor().unique_fmpz()
        assert q is not None and q<v<q+1
        result.append(int(q))
    assert result==row['ceilings']
    print(n,result,panels,order,flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with Python assertions enabled.')
    for n,row in verify.read(D/'volume_radial.json').items():check(int(n),row)
