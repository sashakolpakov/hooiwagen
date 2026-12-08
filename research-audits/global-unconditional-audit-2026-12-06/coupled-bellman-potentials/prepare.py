"""Input-only sparse incumbent and coupled recurrence acquisition; no old solver."""
import itertools,math,time
from fractions import Fraction
from flint import fmpz_mat as Mat
def eye(n):return Mat([[int(i==j) for j in range(n)] for i in range(n)])
def block(a,b,c,d):return Mat([list(x)+list(y) for x,y in zip(a.tolist(),b.tolist())]+[list(x)+list(y) for x,y in zip(c.tolist(),d.tolist())])
def rows(a):return [[int(x) for x in row] for row in a.tolist()]
def positive(a):
    a=[[Fraction(x) for x in row] for row in rows(a)]
    for k in range(len(a)):
        assert a[k][k]>0
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):a[j][i]=a[i][j]=a[i][j]-a[i][k]*a[k][j]/a[k][k]
def prepare(data,checkpoint):
    started=time.perf_counter();inp=data['input'];n=inp['n'];d=2*n
    g,j,u=(Mat([[int(x) for x in row] for row in a]) for a in (inp['G'],inp['J'],data['U']))
    assert g.nrows()==g.ncols()==j.nrows()==j.ncols()==u.nrows()==u.ncols()==d
    assert g==g.transpose() and j.transpose()*g*j==g and j**n==-eye(d) and abs(u.det())==1
    positive(g);rg=rows(u.transpose()*g*u);ur=rows(u);gr=rows(g)
    col=min(range(d),key=lambda k:(rg[k][k],k));best=rg[col][col];word=[ur[i][col] for i in range(d)]
    result=dict(status='UNKNOWN',incumbent=best,witness=word,input_id=inp['id'],n=n,proposal_count=0,
                proposal_histogram={},improvements=[],source=data['source'],basis_unimodular=True)
    checkpoint(result)
    hist={}
    for weight in (1,2,3):
        for support in itertools.combinations(range(d),weight):
            for tail in itertools.product((-1,1),repeat=weight-1):
                signs=(1,)+tail
                energy=sum(signs[a]*signs[b]*rg[support[a]][support[b]] for a in range(weight) for b in range(weight))
                assert energy>0;result['proposal_count']+=1;hist[str(energy)]=hist.get(str(energy),0)+1
                if energy<best:
                    w=[sum(sign*ur[i][k] for sign,k in zip(signs,support)) for i in range(d)]
                    assert sum(w[i]*gr[i][k]*w[k] for i in range(d) for k in range(d))==energy
                    best=energy;result.update(incumbent=best,witness=w)
                    result['improvements'].append(dict(proposal=result['proposal_count'],support=list(support),signs=list(signs),energy=energy))
                    checkpoint(result)
    result['proposal_histogram']=hist
    grid=math.gcd(*(gr[i][k]*(1 if i==k else 2) for i in range(d) for k in range(i,d)))
    cap=(best-1)//grid*grid;result.update(energy_grid=grid,cap=cap)
    def stop(reason):
        result.update(reason=reason,seconds=time.perf_counter()-started);checkpoint(result);return result
    if cap==0:result['status']='EXACT';result['minimum']=best;return stop('smallest positive energy grid')
    ident,zero=eye(n),Mat(n,n)
    shift=Mat([[int(i==k+1)-int(i==0 and k==n-1) for k in range(n)] for i in range(n)])
    if j!=block(shift,zero,zero,shift):return stop('unsupported marked chart')
    if gr[n][n]%2:return stop('unsupported lower Gram block')
    q=math.isqrt(gr[n][n]//2)
    if q!=8 or any(gr[n+i][n+k]!=2*q*q*int(i==k) for i in range(n) for k in range(n)):return stop('unsupported modulus or lower Gram block')
    h=[]
    for i in range(n):
        row=[]
        for k in range(n):
            value=gr[n+i][k]
            if value%q or (value//q-int(i==k))%2:return stop('unsupported graph block')
            row.append((value//q-int(i==k))//2)
        h.append(row)
    hm=Mat(h);chart=block(ident,zero,hm,q*ident)
    ambient=block(3*ident+shift+shift.transpose(),ident,ident,2*ident)
    if hm*shift!=shift*hm or chart.transpose()*ambient*chart!=g:return stop('unsupported coupled metric')
    factors=Mat([list(row)+[0]*n for row in (ident+shift).tolist()]+[list(row)+list(row) for row in ident.tolist()]+[[0]*n+list(row) for row in ident.tolist()])
    assert factors.transpose()*factors==ambient and j*chart==chart*j
    scans=[]
    for length in range(1,n,2):
        um,power=Mat(n,n),ident
        for _ in range(length):um+=power;power=shift*power
        det=int(um.det());vm=um*hm;v_integer=[int(vm[i,0]) for i in range(n)];v=[x%q for x in v_integer]
        rebuilt,power=Mat(n,n),ident
        for coefficient in v:rebuilt+=coefficient*power;power=shift*power
        assert all(int(x)%q==0 for row in (vm-rebuilt).tolist() for x in row)
        trial=dict(length=length,determinant=det,V=v,V_integer=v_integer,degree=max((i for i,x in enumerate(v) if x),default=-1))
        trial['memory']=max(length-1,trial['degree']);trial['eligible']=abs(det)==1
        scans.append(trial)
    eligible=[t for t in scans if t['eligible']]
    result.update(Q=q,H=[h[i][0] for i in range(n)],recurrence_trials=scans)
    if not eligible:return stop('no unit recurrence')
    chosen=min(eligible,key=lambda t:(t['memory'],t['length']));D=chosen['memory'];X=math.isqrt(2*cap);P=2*X+1
    result.update(selected=chosen,D=D,X=X,P=P,M=q**D,U_coeff=[1]*chosen['length']+[0]*(D+1-chosen['length']),V_coeff=chosen['V'][:D+1])
    if n!=16 or D<1 or D>6 or cap>47 or cap>=2*q*q or P<3 or q**D*P>4980736:return stop('fixed transfer size/threshold guard')
    edge=(2*X)**2+(X*X+q*q)//2;maxvalue=4*n*edge
    if maxvalue>65535:return stop('uint16 height guard')
    result.update(ready=True,edge_bound=edge,maximum_potential_bound=maxvalue,seconds=time.perf_counter()-started)
    checkpoint(result);return result
