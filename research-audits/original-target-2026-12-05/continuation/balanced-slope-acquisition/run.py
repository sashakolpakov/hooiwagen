"""Frozen Gauss menu on exact scalar radix-evaluation fibers."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
from math import gcd,isqrt
from pathlib import Path
import argparse,json,platform,subprocess,sys,time
from flint import fmpz_mat
import flint
P=Path(__file__).resolve().parent; ROOT=P.parents[3]
sys.path.insert(0,str(ROOT/'experiments'))
TAG='balanced-cycle-decimated-gauss-2026-12-05-v1'
C=8; BUDGET=5_000_000; SECONDS=90
def read(p):return json.loads(p.read_bytes())
def save(p,obj):
    p.parent.mkdir(exist_ok=True)
    tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(obj,separators=(',',':'))+'\n');tmp.replace(p)
def digest(p):return sha256(p.read_bytes()).hexdigest()
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm(a):return dot(a,a)
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def center(a,m):return (a+m//2)%m-m//2
def rotate(a,k):
    n=len(a);k%=2*n
    return tuple(((-1)**((i+k)//n))*a[i] for i in [(j-k)%n for j in range(n)])
def ev(v,t):return sum(x*t**i for i,x in enumerate(v))
def gauss(q,h):
    a=(q,0);b=(-center(h,q),1);steps=0
    while True:
        if norm(b)<norm(a):a,b=b,a
        s=dot(a,b);m=norm(a)
        if abs(2*s)<=m:break
        k=(2*s+m)//(2*m);b=tuple(y-k*x for x,y in zip(a,b));steps+=1
    a=tuple(-x for x in a) if next(x for x in a if x)<0 else a
    b=tuple(-x for x in b) if next(x for x in b if x)<0 else b
    assert abs(det(a,b))==q and norm(a)<=norm(b) and 2*abs(dot(a,b))<=norm(a)
    assert all((v[0]+h*v[1])%q==0 for v in (a,b))
    return a,b,steps

def freeze():
    if (P/'manifest.json').exists():raise RuntimeError('already frozen')
    rows=[];screen=[];chosen={}
    for n in [4,8,16]:
        for t in [17,41]:
            q=t**n+1
            for slot in (0,1):
                obs=[];id=f'n{n}-t{t}-slot{slot}'
                for draw in range(2048):
                    h=int(sha256(f'{TAG}/{n}/{t}/{slot}/{draw}'.encode()).hexdigest(),16)%q
                    if h in chosen.setdefault((n,t),set()) or gcd(h,q)!=1:
                        obs.append([draw,h,'repeat_or_nonunit']);continue
                    gs=[gauss(q,h*pow(t,j,q)) for j in range(n)]
                    m=min(norm(a) for a,b,k in gs)
                    primitive=any(norm(a)==m and gcd(abs(a[0]),abs(a[1]))==1 for a,b,k in gs)
                    if 16*m<q or m>q or not primitive:
                        obs.append([draw,h,'balance_or_primitive',m,primitive]);continue
                    obs.append([draw,h,'accepted',m,True]);chosen[n,t].add(h)
                    rows.append({'id':id,'n':n,'t':t,'q':q,'h':h,'draw':draw,'Mstar':m,'planar_gauss_bases':gs});break
                screen.append({'id':id,'attempts':obs,'exhausted':obs[-1][2]!='accepted'})
    save(P/'inputs.json',rows);save(P/'screening.json',screen)
    deps=[P/'run.py',P/'protocol.json',P/'inputs.json',P/'screening.json',ROOT/'experiments/acquisition_corpus.py']
    save(P/'manifest.json',{'sha256':{str(p.relative_to(ROOT)):digest(p) for p in deps},
                            'python':platform.python_version(),'flint':flint.__version__})
    print(digest(P/'manifest.json'),len(rows),[len(s['attempts']) for s in screen],flush=True)
def verify():
    for f,h in read(P/'manifest.json')['sha256'].items():assert digest(ROOT/f)==h

def radix(value,n,t,cap,work):
    states={value:(0,())};work['calls']+=1
    for pos in range(n):
        new={};work['visited_states']+=len(states)
        for r,(e,v) in states.items():
            if pos==n-1:choices=(r,)
            else:
                u=isqrt(cap-e);lo=-((u+r)//t);hi=(u-r)//t
                choices=(r+t*k for k in range(lo,hi+1))
            for d in choices:
                work['digit_trials']+=1;cost=e+d*d
                if cost>cap:continue
                assert (r-d)%t==0
                q=(r-d)//t;item=(cost,v+(d,))
                if q not in new or item<new[q]:new[q]=item
        work['peak_quotient_states']=max(work['peak_quotient_states'],len(new));states=new
        if not states:break
    ans=states.get(0)
    if ans:assert ev(ans[1],t)==value and norm(ans[1])==ans[0]
    return ans

def select(c):
    n,t,q,h=[c[k] for k in ('n','t','q','h')];cap=t*t+1
    start=time.perf_counter();work=Counter();cache={};priors=set()
    def price(v):
        a=abs(v)
        if a not in cache:cache[a]=radix(a,n,t,cap,work)
        else:work['cache_hits']+=1
        r=cache[a]
        if r is None or v>=0:return r
        return r[0],tuple(-x for x in r[1])
    base=(t,-1)+(0,)*(2*n-2);assert ev(base[:n],t)==0
    best=single=cap;winners={base};attempts=[];cost_hist=Counter()
    for j,(a,b,_) in enumerate(c['planar_gauss_bases']):
        for k in range(-C,C+1):
            for l in range(-C,C+1):
                if k==l==0:continue
                A,B=(k*a[i]+l*b[i] for i in range(2))
                assert (A+h*pow(t,j,q)*B)%q==0
                ca,cb=price(A),price(B);cost=None;status='coordinate_cap'
                if ca is not None and cb is not None:
                    cost=ca[0]+cb[0];status='sum_cap'
                    if cost<=cap:
                        physical=ca[1]+rotate(cb[1],j)
                        assert any(physical) and norm(physical)==cost
                        assert (ev(physical[:n],t)+h*ev(physical[n:],t))%q==0
                        status='repeat_witness' if physical in priors else 'fresh_witness'
                        priors.add(physical);cost_hist[cost]+=1
                        if abs(k)==1 and l==0:single=min(single,cost)
                        if cost<=best:
                            if cost<best:winners.clear();best=cost
                            winners.add(physical)
                work[status]+=1;attempts.append([j,k,l,cost,status])
    assert len(attempts)==288*n
    return {'id':c['id'],'best':best,'first_gauss_only':single,'zero_kernel':cap,'winners':sorted(winners),
            'work':dict(work),'priced_unique_absolute_coordinates':len(cache),'cost_hist':cost_hist,
            'attempts':attempts,'seconds':time.perf_counter()-start}

def truth(c):
    from acquisition_corpus import solve_truth
    n,t,q,h=[c[k] for k in ('n','t','q','h')];d=2*n
    row=[k*pow(t,j,q)%q for k in (1,h) for j in range(n)]
    b=fmpz_mat([[q if i==j==0 else -center(row[j],q) if i==0 else int(i==j) for j in range(d)] for i in range(d)])
    gram=b.transpose()*b
    r,u=b.transpose().lll(transform=True,gram='exact',delta=0.99,eta=0.51)
    assert abs(u.det())==1 and r==u*b.transpose()
    baseline=min(sum(int(r[j,i])**2 for i in range(d)) for j in range(d))
    try:
        tr=solve_truth({'gram':[[int(gram[i,j]) for j in range(d)] for i in range(d)]},BUDGET,SECONDS)
        physical=[tuple(map(int,(b*fmpz_mat(d,1,v)).entries())) for v in tr.pop('minima')]
        assert all(norm(v)==tr['minimum'] and dot(v,row)%q==0 for v in physical)
        return {'id':c['id'],'lll_baseline':baseline,'minima':sorted(physical),**tr}
    except (RuntimeError,ValueError,subprocess.TimeoutExpired) as e:
        return {'id':c['id'],'lll_baseline':baseline,'censored':str(e)}

def evaluation(c,s,ref):
    n,t,q,h=[c[k] for k in ('n','t','q','h')]
    a={k:s[k] for k in ('id','best','first_gauss_only','zero_kernel','work','seconds','priced_unique_absolute_coordinates')}
    a.update(n=n,t=t,h=h,Q=q,Mstar=c['Mstar'],lll=ref.get('lll_baseline'),censored=ref.get('censored',ref.get('error')))
    if 'minima' not in ref:return a
    shell={tuple(v) for v in ref['minima']};height={}
    for w in shell:
        m=None
        for j,(u,v,_) in enumerate(c['planar_gauss_bases']):
            pair=(ev(w[:n],t),ev(rotate(w[n:],-j),t));D=det(u,v)
            k,r=divmod(det(pair,v),D);l,r1=divmod(det(u,pair),D);assert r==r1==0
            cur=max(abs(k),abs(l));m=cur if m is None else min(m,cur)
        height[w]=m
    closure={rotate(tuple(w[:n]),j)+rotate(tuple(w[n:]),j) for w in s['winners'] for j in range(2*n)}
    known=shell&closure
    assert all((v in shell)==(s['best']==ref['minimum']) for v in map(tuple,s['winners']))
    assert (min(height.values())<=C)==(s['best']==ref['minimum']) or s['best']==s['zero_kernel']
    acquired={v for v in shell if height[v]<=C}
    all_rotations={rotate(w[:n],j)+rotate(w[n:],j) for w in acquired for j in range(2*n)}
    assert not (all_rotations-shell)
    a.update(reference=ref['minimum'],shell_size=len(shell),returned_orbit_closure=len(known),
             fiber_witnesses=len(acquired),fiber_orbit_closure=len(all_rotations),
             minimum_gauss_height=min(height.values()),maximum_minword_best_height=max(height.values()),
             minimum_height_bit_length=min(height.values()).bit_length(),
             reference_nodes=ref['enumeration_nodes'],reference_seconds=ref['elapsed_seconds'])
    return a
def dispatch(which,c):
    start=time.perf_counter()
    try:result=(truth if which=='truth' else select)(c)
    except Exception as e:result={'id':c['id'],'error':repr(e)}
    save(P/which/(c['id']+'.json'),result)
    return c['id'],result.get('best',result.get('minimum',result.get('censored',result.get('error')))),time.perf_counter()-start

def run(mode,jobs):
    verify();inputs=read(P/'inputs.json')
    if mode=='evaluate':
        out=[evaluation(c,read(P/'select'/(c['id']+'.json')),read(P/'truth'/(c['id']+'.json'))) for c in inputs]
        save(P/'evaluation.json',out);return
    (P/mode).mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        futures={pool.submit(dispatch,mode,c):c for c in inputs}
        for f in as_completed(futures):print(f.result(),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=('freeze','select','truth','evaluate'));ap.add_argument('--jobs',type=int,default=3);a=ap.parse_args()
    if a.mode=='freeze':freeze()
    else:run(a.mode,a.jobs)
