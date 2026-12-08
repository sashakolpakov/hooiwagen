"""Independent exact artifact replay; imports no producer or optimizer."""
import copy,hashlib,itertools,json,random,sys,time
from fractions import Fraction as F
from math import comb,gcd,isqrt,lcm
from pathlib import Path
from flint import fmpq,fmpq_mat,fmpz,fmpz_mat

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent

def Q(x):
    if isinstance(x,(int,str,F)):return F(x)
    if isinstance(x,fmpz):return F(int(x))
    return F(int(x.numerator),int(x.denominator))
def mat(rows):return fmpq_mat([[fmpq(Q(x).numerator,Q(x).denominator) for x in r] for r in rows])
def eye(n):return mat([[int(i==j) for j in range(n)] for i in range(n)])
def rows(a):return [[Q(x) for x in r] for r in a.tolist()]
def ints(a):
    assert all(x.denominator==1 for r in a.tolist() for x in r)
    return fmpz_mat([[int(x) for x in r] for r in a.tolist()])
def col(a,j):return [Q(a[i,j]) for i in range(a.nrows())]
def hs(a,b):return mat([x+y for x,y in zip(rows(a),rows(b))])
def vs(a,b):return mat(rows(a)+rows(b))
def bd(a,b):return mat([r+[0]*b.ncols() for r in rows(a)]+[[0]*a.ncols()+r for r in rows(b)])
def mpow(a,k):
    out=eye(a.nrows())
    while k:
        if k%2:out=out*a
        a=a*a;k//=2
    return out
def energy(g,v):
    assert len(v)==g.nrows()
    return sum(Q(g[i,j])*v[i]*v[j] for i in range(len(v)) for j in range(len(v)))
def content(g):return gcd(*(int(g[i,j])*(1 if i==j else 2) for i in range(g.nrows()) for j in range(i,g.nrows())))
def ldl(g):
    n=g.nrows();a=rows(g);l=[[F(i==j) for j in range(n)] for i in range(n)];d=[]
    for i in range(n):
        for j in range(i):l[i][j]=(a[i][j]-sum(l[i][k]*l[j][k]*d[k] for k in range(j)))/d[j]
        d.append(a[i][i]-sum(l[i][k]**2*d[k] for k in range(i)));assert d[-1]>0
    return l,d
def hnf(a):
    out=ints(a).transpose().hnf()
    rr=[r for r in out.tolist() if any(r)]
    assert len(rr)==a.nrows()
    return mat(rr).transpose()
def vector(v):return mat([[Q(x)] for x in v])
def field(a):return tuple(Q(x) for x in a)
def conj(a):return (a[0],)+tuple(-a[len(a)-j] for j in range(1,len(a)))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def scale(a,t):return tuple(x*t for x in a)
def multmat(a):
    n=len(a)
    return mat([[a[(i-j)%n]*(1 if i>=j else -1) for j in range(n)] for i in range(n)])
def mul(a,b):return tuple(col(multmat(a)*vector(b),0))
def inv(a):return tuple(col(multmat(a).inv(),0))
def div(a,b):return mul(a,inv(b))
def realnorm(a):
    assert a==conj(a)
    det=Q(multmat(a).det());assert det>0
    p=isqrt(det.numerator);q=isqrt(det.denominator)
    assert p*p==det.numerator and q*q==det.denominator
    return F(p,q)
def eta(hi,a,b):
    out=(F(0),)*len(a[0])
    for i in range(2):
        for j in range(2):out=add(out,mul(mul(a[i],hi[j][i]),conj(b[j])))
    return out
def normform(a):
    z=(F(0),)*len(a[0]);p=next(x for x in a if x!=z)
    return tuple(div(x,p) for x in a)
def complexq(x):return tuple(Q(t) for t in x)
def ca(a,b):return a[0]+b[0],a[1]+b[1]
def cn(a):return -a[0],-a[1]
def cm(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cabs(a):return a[0]*a[0]+a[1]*a[1]
CZ=(F(0),F(0));CO=(F(1),F(0))

def check_image(rec,ci,n):
    m=n//2;form=tuple(field(x) for x in rec['form']);gens=[]
    for j in range(2*n):
        gens.append(add(mul(form[0],tuple(Q(ci[i,j]) for i in range(n))),
                        mul(form[1],tuple(Q(ci[n+i,j]) for i in range(n)))))
    assert [list(x) for x in gens]==[[Q(v) for v in x] for x in rec['generators']]
    den=lcm(*(v.denominator for g in gens for v in g));assert rec['denominator']==den
    a=[[(den*gens[j][i],den*gens[j][i+m]) for j in range(2*n)] for i in range(m)]
    assert a==[[complexq(x) for x in r] for r in rec['gaussian_generators']]
    divisions=0
    for op in rec['operations']:
        i,j=op['left'],op['right'];assert 0<=i<2*n and 0<=j<2*n and i!=j
        if op['kind']=='swap':
            for row in a:row[i],row[j]=row[j],row[i]
            continue
        assert op['kind']=='combine';rr=op['row'];left,right=a[rr][i],a[rr][j]
        old,cur=left,right
        for step in op['euclidean_steps']:
            x,y,q,r=(complexq(step[k]) for k in ('a','b','quotient','remainder'))
            assert x==old and y==cur and y!=CZ
            assert all(t.denominator==1 for t in q)
            assert ca(cm(q,y),r)==x and 2*cabs(r)<=cabs(y)
            old,cur=cur,r;divisions+=1
        assert cur==CZ and old!=CZ
        u,v,s,t=(complexq(x) for x in op['coefficients'])
        assert all(z.denominator==1 for x in (u,v,s,t) for z in x)
        assert ca(cm(u,left),cm(v,right))==old
        assert ca(cm(s,left),cm(t,right))==CZ
        assert ca(cm(u,t),cn(cm(v,s)))==CO
        for row in a:
            x,y=row[i],row[j];row[i]=ca(cm(u,x),cm(v,y));row[j]=ca(cm(s,x),cm(t,y))
    assert all(a[i][j]==CZ for i in range(m) for j in range(m,2*n))
    basis=[r[:m] for r in a]
    assert basis==[[complexq(x) for x in r] for r in rec['gaussian_basis']]
    assert all(basis[i][j]==CZ for i in range(m) for j in range(i+1,m))
    diag=CO
    for i in range(m):diag=cm(diag,basis[i][i])
    divisor=tuple(x/den**m for x in diag)
    assert divisor==complexq(rec['divisor'])
    real=mat([[basis[i][j][0] for j in range(m)]+[-basis[i][j][1] for j in range(m)] for i in range(m)]+
             [[basis[i][j][1] for j in range(m)]+[basis[i][j][0] for j in range(m)] for i in range(m)])
    values=mat([[den*gens[j][i] for j in range(2*n)] for i in range(n)])
    assert real==mat(rec['real_basis']) and values==mat(rec['value_matrix'])
    inclusion=ints(real.inv()*values);assert inclusion.tolist()==rec['inclusion']
    smith=ints(values).snf();index=1
    for i in range(n):index*=abs(int(smith[i,i]))
    assert index==abs(Q(real.det()))==rec['index']
    assert cabs(divisor)==F(index,den**n)==Q(rec['divisor_norm_squared'])
    return form,cabs(divisor),divisions

def verify_unary(g,rec):
    v=[Q(x) for x in rec['witness']];assert any(v) and all(x.denominator==1 for x in v)
    assert energy(g,v)==rec['incumbent']
    vals=rec.get('preparation',{})
    if not rec['preparation_verified']:
        assert rec['status']=='incomplete' and rec['minimum'] is None
        return 0
    u=mat(vals['basis']);ints(u);assert abs(u.det())==1
    h=u.transpose()*g*u;n=g.nrows();t=[[Q(x) for x in row] for row in vals['tri']]
    assert len(t)==n and all(len(row)==n for row in t)
    d=[t[i][i] for i in range(n)];assert all(x>0 for x in d)
    upper=mat([[0 if j<i else 1 if i==j else t[i][j] for j in range(n)] for i in range(n)])
    diagonal=mat([[d[i] if i==j else 0 for j in range(n)] for i in range(n)])
    assert upper.transpose()*diagonal*upper==h
    initial,iv=vals['initial'];assert energy(g,iv)==initial and any(iv)
    assert initial==min(Q(h[i,i]) for i in range(n))
    if rec.get('reason')=='external time limit':
        assert rec['status']=='incomplete' and rec['minimum'] is None
        assert rec['incumbent']==initial and rec['witness']==iv
        return 0
    if 'result' not in vals:
        assert rec['status']=='incomplete' and rec['minimum'] is None
        return 0
    status,best,winner,nodes=vals['result']
    assert status==rec['status'] and best==rec['incumbent'] and winner==rec['witness']
    assert nodes==rec['enumeration_nodes']
    state={'best':F(initial),'winner':list(iv),'nodes':0,'stopped':False};z=[0]*n
    def visit(level,used):
        state['nodes']+=1
        if state['nodes']>25000:state['stopped']=True;return
        if level<0:
            if 0<used<state['best']:
                state['best']=used;state['winner']=[int(x) for x in col(u*vector(z),0)]
            return
        slack=state['best']-1-used
        if slack<0:return
        off=sum(t[level][j]*z[j] for j in range(level+1,n))
        den=off.denominator;num=off.numerator;radius=slack*den*den/d[level]
        rad=isqrt(radius.numerator//radius.denominator)
        lo=-((rad+num)//den);hi=(rad-num)//den
        for a in range(lo,hi+1):
            z[level]=a;visit(level-1,used+d[level]*(a+off)**2)
            if state['stopped']:return
    visit(n-1,F(0))
    assert state['nodes']==nodes and state['best']==best and state['winner']==winner
    assert state['stopped']==(status=='incomplete')
    assert rec['minimum']==(best if status=='complete' else None)
    return nodes

def check_child(rec,form,c,g,j,cap):
    n=len(form[0]);zero=(F(0),)*n
    assert tuple(field(x) for x in rec['form'])==form
    if form[1]!=zero:local=vs(eye(n),multmat(neg(div(form[0],form[1]))))
    else:local=vs(mat([[0]*n for _ in range(n)]),eye(n))
    w=c*local;assert w==mat(rec['W'])
    den=lcm(*(x.denominator for row in rows(w) for x in row));assert den==rec['denominator']
    dual=hnf(w.transpose()*den);param=dual.inv().transpose()*den
    assert param==mat(rec['parameter_basis'])
    b=w*param;smith=ints(b).snf();assert b==mat(rec['basis'])
    assert all(abs(int(smith[i,i]))==1 for i in range(n))
    gram=b.transpose()*g*b;ints(gram);assert gram==mat(rec['gram'])
    action=mat(rec['action']);ints(action);assert j*b==b*action
    assert mpow(action,n)==-eye(n) and action.transpose()*gram*action==gram
    grid=content(gram);det=Q(gram.det());assert det==Q(rec['determinant']) and grid==rec['energy_content']
    root=rec['determinant_root_ceiling'];assert (root-1)**n<det<=root**n
    lower=((root+grid-1)//grid)*grid;assert lower==rec['lower_bound']
    v=rec['witness'];assert any(v) and energy(g,v)==rec['incumbent']
    coeff=(b.transpose()*b).inv()*b.transpose()*vector(v)
    ints(coeff);assert b*coeff==vector(v)
    replay=0
    if 'unary' in rec:
        assert lower<=cap and lower!=min(Q(gram[i,i]) for i in range(n))
        replay=verify_unary(gram,rec['unary'])
        assert b*vector(rec['unary']['witness'])==vector(v)
        assert rec['unary']['incumbent']==rec['incumbent']
    if rec['status']=='excluded_through_cap':assert lower>cap
    elif rec['status']=='exact':
        assert rec['minimum']==rec['incumbent']
        if 'unary' in rec:assert rec['unary']['status']=='complete'
        else:assert lower==rec['minimum']
    else:assert rec['status']=='unresolved' and rec['unary']['status']=='incomplete'
    return replay

def check_result(data,r,index):
    n=int(data['n']);d=2*n;original=mat(data['G']);j=mat(data['J']);ints(j)
    assert original==original.transpose() and mpow(j,n)==-eye(d)
    assert j.transpose()*original*j==original
    den=lcm(*(x.denominator for row in rows(original) for x in row));g=original*den;ints(g);ldl(g)
    assert r['n']==n and r['metric_denominator']==den and r['energy_content']==content(g)
    assert r['status'] in ('UNKNOWN','EXACT')
    witness=r['witness'];assert len(witness)==d and any(witness) and all(isinstance(x,int) for x in witness)
    assert energy(g,witness)==r['incumbent']
    assert Q(r['incumbent_original_metric'])==F(r['incumbent'],den)
    if r['status']=='EXACT':assert Q(r['minimum_original_metric'])==F(r['minimum'],den)
    assert r['work']['total_charged']==sum(r['work']['counts'].values())
    assert all(isinstance(v,int) and v>=0 for v in r['work']['counts'].values())
    details={'id':data['id'],'status':r['status'],'incumbent':r['incumbent'],'images':0,'attempts':0,'children':0,'unary_replayed_nodes':0}
    if 'preparation' not in r:
        assert r['status']=='UNKNOWN' and not r['attempts'] and not r['images'] and not r['children']
        return details
    prep=r['preparation'];u=mat(prep['U']);ints(u);assert abs(u.det())==1 and prep['unimodular_verified']
    h=u.transpose()*g*u;action=u.inv()*j*u;ints(action)
    assert h==mat(prep['gram']) and action==mat(prep['action'])
    lm,piv=ldl(h);assert piv==list(map(Q,prep['gs_pivots']))
    reduced=all(abs(lm[i][k])<=F(1,2) for i in range(d) for k in range(i)) and all(piv[i]>=(F(3,4)-lm[i][i-1]**2)*piv[i-1] for i in range(1,d))
    assert reduced==prep['lll_conditions']
    if prep['lll_complete']:assert reduced and not prep['timed_out'] and prep['error'] is None
    assert energy(g,prep['witness'])==prep['witness_energy']==min(Q(h[i,i]) for i in range(d))
    initial=min(min(Q(g[i,i]) for i in range(d)),prep['witness_energy'])
    cap=initial-content(g);assert r['cap']==cap and r['incumbent']<=initial
    if 'chart' not in r:
        if r['status']=='EXACT':assert cap<content(g) and r['minimum']==initial
        return details
    chart=r['chart'];c=mat(chart['C']);ci=mat(chart['C_inverse']);assert c*ci==eye(d)
    zero=(F(0),)*n;one=(F(1),)+(F(0),)*(n-1);zeta=tuple(F(i==1) for i in range(n));imag=tuple(F(i==n//2) for i in range(n))
    shift=multmat(zeta);assert j*c==c*bd(shift,shift)
    assert chart['first_seed']==0
    first=[];v=col(u,0)
    for _ in range(n):first.append(v);v=col(j*vector(v),0)
    firstmat=mat(list(zip(*first)))
    seed=next(k for k in range(d) if hs(firstmat,u*vector([int(i==k) for i in range(d)])).rank()>n)
    assert seed==chart['second_seed'];second=[];v=col(u,seed)
    for _ in range(n):second.append(v);v=col(j*vector(v),0)
    assert c==hs(firstmat,mat(list(zip(*second))))
    hchart=c.transpose()*g*c;assert hchart==mat(chart['gram'])
    hh=[[field(x) for x in row] for row in chart['H']];hi=[[field(x) for x in row] for row in chart['H_inverse']]
    blocks=[[multmat(hh[a][b]).transpose() for b in range(2)] for a in range(2)]
    assert hchart==vs(hs(*blocks[0]),hs(*blocks[1]))
    assert all(hh[a][b]==conj(hh[b][a]) for a in range(2) for b in range(2))
    for a in range(2):
        for b in range(2):assert add(mul(hh[a][0],hi[0][b]),mul(hh[a][1],hi[1][b]))==(one if a==b else zero)
    images=[check_image(x,ci,n) for x in r['images']];details['images']=len(images)
    assert r['work']['counts'].get('gaussian_euclidean_divisions',0)>=sum(x[2] for x in images)
    raw=[(one,zero),(zero,one)]+[(one,neg(v)) for v in (one,neg(one),imag,neg(imag),zeta,neg(zeta))]
    dictionary=[];duplicates=[]
    for k,a in enumerate(raw):
        b=normform(a)
        if b in dictionary:duplicates.append({'raw_index':k,'dictionary_index':dictionary.index(b)})
        else:dictionary.append(b)
    if 'dictionary' in r:assert dictionary==[tuple(field(x) for x in a) for a in r['dictionary']] and duplicates==r['projective_duplicates']
    schedule=[]
    for p in range(2):
        a=[zero,zero];b=[zero,zero];a[p]=one;b[1-p]=one;b[p]=neg(div(hi[p][1-p],hi[p][p]));schedule.append(('orthogonal',tuple(a),tuple(b)))
    choices=list(itertools.combinations(range(len(dictionary)),2));rng=random.Random(2026120709+index)
    schedule += [('sampled',dictionary[a],dictionary[b]) for a,b in rng.sample(choices,min(8,len(choices)))]
    if 'pair_schedule' in r:
        assert [(x['kind'],*(tuple(field(v) for v in a) for a in x['forms'])) for x in r['pair_schedule']]==schedule
    for pos,a in enumerate(r['attempts']):
        forms=[images[ii][0] for ii in a['images']];divisor=F(1)
        for ii in a['images']:divisor*=images[ii][1]
        if pos<len(dictionary):
            assert a['kind']=='single' and forms==[dictionary[pos]]
            kap=realnorm(eta(hi,forms[0],forms[0]))/divisor;score=kap*cap**(n//2)
        else:
            kind,fa,fb=schedule[pos-len(dictionary)];assert a['kind']==kind and forms==[fa,fb]
            aa=eta(hi,fa,fa);bb=eta(hi,fb,fb);ab=eta(hi,fa,fb)
            assert [aa,bb]==[field(x) for x in a['eta_diagonals']] and ab==field(a['eta_cross'])
            product=mul(aa,bb);cross=mul(ab,conj(ab));ss=[None] if cross==zero else [F(1,4),F(1,2),F(1),F(2),F(4)]
            assert len(a['bounds'])==len(ss);kaps=[]
            for bound,s in zip(a['bounds'],ss):
                assert bound['s']==(None if s is None else str(s))
                local=scale(product,F(1,4)) if s is None else scale(add(scale(product,1+s),scale(cross,1+1/s)),F(1,4))
                assert local==field(bound['local']);kk=realnorm(local)/divisor;kaps.append(kk)
                assert kk==Q(bound['kappa']) and kk*cap**n==Q(bound['score'])
            kap=min(kaps);score=kap*cap**n
            if cross==zero:
                assert [x['r'] for x in a['fock_powers']]==[1,2,4]
                for x in a['fock_powers']:
                    t=x['r'];value=kap**t*F(4**t,comb(2*t,t))**(n//2)
                    assert value==Q(x['kappa']) and value*cap**(n*t)==Q(x['score'])
                    assert (kap*2**(n//2)*cap**n)**t==Q(x['inherited_power_score'])
        assert kap==Q(a['kappa']) and score==Q(a['score']) and a['passes']==(score<1)
        if a['passes']:assert pos==len(r['attempts'])-1
    details['attempts']=len(r['attempts'])
    if 'cover' in r:
        idx=r['cover']['attempt_index'];assert idx==len(r['attempts'])-1 and r['attempts'][idx]['passes']
        forms=[images[ii][0] for ii in r['attempts'][idx]['images']]
        assert forms==[tuple(field(x) for x in a) for a in r['cover']['forms']]
        assert len(r['children'])<=len(forms)
        for cc,ff in zip(r['children'],forms):details['unary_replayed_nodes']+=check_child(cc,ff,c,g,j,cap)
        details['children']=len(r['children'])
        if r['status']=='EXACT':
            assert len(r['children'])==len(forms) and all(x['status']!='unresolved' for x in r['children'])
            assert r['minimum']==r['incumbent']==min([initial]+[x['incumbent'] for x in r['children']])
    else:
        assert not r['children'] and r['status']=='UNKNOWN'
        if r.get('reason')=='fixed hypothesis schedule exhausted':
            assert len(r['attempts'])==len(dictionary)+len(schedule)
    return details

def check_panel(panel):
    root=HERE.parent
    assert len(panel['cases'])==8
    for path,digest in panel['source_hashes'].items():
        assert hashlib.sha256((root/path).read_bytes()).hexdigest()==digest
    def shift(n):return mat([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
    def coupled(n):
        s=shift(n);i=eye(n)
        return vs(hs(3*i+s+s.transpose(),i),hs(i,2*i))
    expected=[]
    old=json.loads((root/'mixed-tensor-ransac-acquisition/panel.json').read_text())['cases'][2]['original_input']
    expected.append(('regression-n4-q4',4,mat(old['gram']),mat(old['action'])))
    expected.append(('coupled-free-n8',8,coupled(8),bd(shift(8),shift(8))))
    for n,q,coeff,ambient,name in [
        (8,4,[2,1,-1,0,1,2,0,-1],eye(16),'dense-graph-n8-q4'),
        (16,8,[((5*j+3)%7)-3 for j in range(16)],coupled(16),'coupled-graph-n16-q8')]:
        b=vs(hs(eye(n),mat([[0]*n for _ in range(n)])),hs(multmat(tuple(map(F,coeff))),q*eye(n)))
        action=bd(shift(n),shift(n));expected.append((name,n,b.transpose()*ambient*b,b.inv()*action*b))
    for n,p,r,ambient,name in [(8,17,3,coupled(8),'finite-index-n8-p17'),
                              (16,97,28,bd(eye(16),4*eye(16)),'finite-index-n16-p97')]:
        assert pow(r,n,p)==p-1
        b=eye(n);b[0,0]=p
        for j in range(1,n):
            x=pow(r,j,p);b[0,j]=-(x-p if x>p//2 else x)
        b=bd(b,eye(n));action=bd(shift(n),shift(n))
        expected.append((name,n,b.transpose()*ambient*b,b.inv()*action*b))
    fixture=json.loads((root/'generic-unitary-theta/main_fixtures.json').read_text())['fixtures'][0]
    b=mat(fixture['basis_numerator'])*fmpq(1,int(fixture['basis_denominator']))
    gu=b.transpose()*b;ju=b.inv()*shift(32)*b;ints(gu);ints(ju);assert gu.det()==1
    expected.extend([('nonfree-U193-plus-scaled-R',32,bd(gu,8*eye(32)),bd(ju,shift(32))),
                     ('nonfree-U193-plus-U193',32,bd(gu,gu),bd(ju,ju))])
    for data,(name,n,g,j) in zip(panel['cases'],expected):
        assert set(data)=={'id','n','G','J'}
        assert data['id']==name and data['n']==n and mat(data['G'])==g and mat(data['J'])==j
    return {'cases_bound_to_public_constructions':8,'unitary_fixture_gram_determinant':1}

def main():
    started=time.perf_counter();out=Path(sys.argv[1]);panelpath=HERE/'panel.json'
    panel=json.loads(panelpath.read_text());binding=check_panel(panel)
    panelhash=hashlib.sha256(panelpath.read_bytes()).hexdigest()
    report=json.loads((out/'results.json').read_text());assert len(report['cases'])==len(panel['cases'])
    checks=[];complete=[];partial=False
    for i,(entry,data) in enumerate(zip(report['cases'],panel['cases'])):
        assert entry['id']==data['id'];record=entry.get('record')
        good=record and not record.get('malformed') and record.get('process_status')=='PASS'
        if good:
            assert record['id']==data['id'] and record['input_sha256']==panelhash
            details=check_result(data,record['result'],i);details['source']='final_record';checks.append(details)
            complete.append((i,data,record['result']))
            if entry['process']['returncode']!=0 or entry['process']['timed_out']:partial=True
        else:
            partial=True;checkpoint=entry.get('checkpoint')
            if checkpoint and not checkpoint.get('malformed'):
                assert checkpoint['id']==data['id'] and checkpoint['input_sha256']==panelhash
                details=check_result(data,checkpoint['result'],i);details['source']='partial_checkpoint';checks.append(details)
            else:checks.append({'id':data['id'],'source':'no_valid_checkpoint','status':'unverified_failure'})
    controls=report.get('controls')
    if controls and not controls.get('malformed'):
        assert controls['status']=='PASS' and controls['invalid_action_rejected'] is True
        zero=controls['zero_budget'];check_result(panel['cases'][0],zero,0)
        assert zero['status']=='UNKNOWN' and zero['phase']=='budget'
        invalid=mat(panel['cases'][0]['J']);invalid[0,0]+=1
        original=mat(panel['cases'][0]['G']);n=panel['cases'][0]['n']
        assert mpow(invalid,n)!=-eye(2*n) or invalid.transpose()*original*invalid!=original
    else:partial=True
    corruptions=[]
    for kind in ('image_divisor','attempt_score','child_witness'):
        eligible=[x for x in complete if x[2]['images'] and x[2]['attempts'] and (kind!='child_witness' or x[2]['children'])]
        if not eligible:
            corruptions.append({'kind':kind,'status':'not_exercised'});continue
        i,data,result=eligible[0];bad=copy.deepcopy(result)
        if kind=='image_divisor':bad['images'][0]['divisor_norm_squared']=str(Q(bad['images'][0]['divisor_norm_squared'])+1)
        elif kind=='attempt_score':bad['attempts'][0]['score']=str(Q(bad['attempts'][0]['score'])+1)
        else:bad['children'][0]['witness']=[0]*len(bad['children'][0]['witness'])
        try:check_result(data,bad,i)
        except AssertionError:corruptions.append({'kind':kind,'status':'rejected'})
        else:raise AssertionError('accepted artifact corruption '+kind)
    hashes=json.loads((HERE/'freeze.json').read_text())['hashes']
    assert all(hashlib.sha256((HERE/path).read_bytes()).hexdigest()==digest for path,digest in hashes.items())
    result={'status':'PARTIAL' if partial else 'PASS','binding':binding,'cases':checks,
            'corruptions':corruptions,'source_hashes_unchanged':True,
            'counter_scope':'Exact low-level producer operation counters are instrumentation; their sum and recorded Gaussian-division lower bound are verified.',
            'seconds':time.perf_counter()-started}
    with (out/'independent_results.json').open('x') as f:json.dump(result,f,indent=2)
    return int(partial)

if __name__=='__main__':raise SystemExit(main())
