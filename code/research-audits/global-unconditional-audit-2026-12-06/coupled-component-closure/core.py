"""Exact transition, fixed source bindings, binary formats and budgets."""
import hashlib,json,os,struct,time,uuid
from pathlib import Path
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'coupled-bellman-potentials';GAP=HERE.parent/'coupled-bellman-gap-cover';PREV=HERE.parent/'coupled-sparse-closure-batch'
EDGE=struct.Struct('<IbBIH');PREFIX=struct.Struct('<IbBIIB')
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def manifest(directory):
    f=read(directory/'freeze.json')
    for name,digest in f['hashes'].items():assert sha(directory/name)==digest,name
def binary(path,data):
    temporary=path.with_name(path.name+'.tmp.'+uuid.uuid4().hex)
    with temporary.open('xb') as f:f.write(data);f.flush();os.fsync(f.fileno())
    os.link(temporary,path);temporary.unlink()
    return dict(file=path.name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
class Budget(Exception):pass
class Work:
    def __init__(self,deadline):self.deadline=deadline;self.attempts=0;self.processed=0
    def time(self):
        if time.perf_counter()>self.deadline:raise Budget('soft deadline')
    def offer(self):
        self.attempts+=1
        if self.attempts>10000000:raise Budget('10 million macroedge cap')
        if self.attempts%1024==0:self.time()
        self.processed+=1
    def data(self):return dict(macroedge_attempts=self.attempts,macroedges_processed=self.processed)
def acquire_sources():
    for directory in (HERE,OLD,GAP,PREV):manifest(directory)
    data=read(OLD/'input.json');saved=read(OLD/'run/results.json');verified=read(OLD/'run/independent_results.json');gap=read(GAP/'run/result.json');prior=read(PREV/'run/independent_results.json')
    assert verified['status']=='PASS' and verified['results_sha256']==sha(OLD/'run/results.json')
    assert gap['status']=='PASS' and gap['source_result_sha256']==sha(OLD/'run/results.json') and gap['source_independent_sha256']==sha(OLD/'run/independent_results.json')
    assert prior['status']=='PASS' and prior['global_lower_bound']==33 and prior['upper_bound']==45 and prior['results_sha256']==sha(PREV/'run/results.json')
    p=saved['preparation'];assert (p['n'],p['Q'],p['D'],p['P'],p['X'],p['cap'])==(16,8,6,19,9,44)
    assert p['incumbent']==45 and saved['arrays']==verified['arrays']
    import math
    menu=[dict(threshold=t,anchors=sum(v for k,v in gap['histogram'].items() if int(k)<=t)) for t in range(33,45)]
    for row in menu:
        row['prefix_bound']=2*row['anchors']*math.isqrt(2*row['threshold'])*16
        row['admitted']=row['prefix_bound']<=1000000
    assert [r['threshold'] for r in menu if r['admitted']]==[33]
    bindings={str(path.relative_to(HERE.parent)):sha(path) for path in (OLD/'input.json',OLD/'run/results.json',OLD/'run/independent_results.json',GAP/'run/result.json',PREV/'run/results.json',PREV/'run/independent_results.json')}
    return data,p,saved,menu,bindings
class Model:
    def __init__(self,p):
        self.p=p;self.Q=p['Q'];self.D=p['D'];self.P=p['P'];self.X=p['X'];self.U=p['U_coeff'];self.V=p['V_coeff'];self.powers=[self.Q**j for j in range(self.D)]
        self.b=[self.V[0]*self.U[j+1]-self.V[j+1] for j in range(self.D)]
    def decode(self,index):
        z=index//self.P;digits=[]
        for _ in range(self.D):digits.append(z%self.Q);z//=self.Q
        assert z==0;return tuple(digits)+(index%self.P-self.X,)
    def encode(self,state):return sum(v*w for v,w in zip(state[:-1],self.powers))*self.P+state[-1]+self.X
    def negative(self,index):
        a=self.decode(index);return self.encode(tuple((-x)%self.Q for x in a[:-1])+(-a[-1],))
    def step(self,state,x):
        s=state[:-1];p=state[-1];d=((1+2*self.V[0])*x-2*s[0]+self.Q)%(2*self.Q)-self.Q
        assert (d-x)%2==0;y=(d-x)//2;cost=(p+x)**2+(x*x+d*d)//2
        nxt=tuple(((s[r+1] if r+1<self.D else 0)-self.U[r+1]*s[0]+self.b[r]*x)%self.Q for r in range(self.D))+(x,)
        return nxt,cost,y
