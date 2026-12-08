"""Construct matrices only; this driver calls no LLL or SVP routine."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from time import perf_counter
from flint import fmpz_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
assert not (HERE/'panel.json').exists()

def identity(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def shift(n):
    return [[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)]

def rows(m):
    return [[int(x) for x in row] for row in m.tolist()]

def add(name,g,j,n,minimum,provenance):
    panel.append(dict(name=name,gram=g,action=j,degree=n,
                      reference_minimum=minimum,provenance=provenance))

panel=[]
add('ordinary-prefix-modulus',[[6,0,2],[0,6,2],[2,2,5]],None,None,5,
    'Explicit control; independent complete bounded coordinate enumeration.')
source=ROOT/'experiments/one_word_lll_selector.gp'
text=source.read_text()
fresh=text[text.index('fresh32()='):text.index('local_data(G,J,p)=')]
script='''check(ok,msg)=if(!ok,error(msg));
cf(a,n)=Vecrev(liftall(lift(a)),n)~;
cm(a,X,n)=matconcat(vector(n,j,cf(a*X^(j-1),n)));
blockdiag(A,B)={my(n=matsize(A)[1]);matconcat([A,matrix(n,n);matrix(n,n),B])};
'''+fresh+'''
f=fresh32();
print(vector(2,k,vector(matsize(f[k])[1],i,vector(matsize(f[k])[2],j,f[k][i,j]))));
'''
(HERE/'fresh32_fixture.gp').write_text(script)
start=perf_counter()
run=subprocess.run(['gp','-fq','-s','512000000'],input=script,text=True,
                   capture_output=True,timeout=10,cwd=ROOT)
record=dict(returncode=run.returncode,seconds=perf_counter()-start,
            stdout=run.stdout,stderr=run.stderr,contains_optimizer_call=False)
(HERE/'fixture_construction.json').write_text(json.dumps(record,indent=2)+'\n')
assert run.returncode==0 and not run.stderr.strip()
g,j=json.loads(run.stdout)
add('even-minimum-six',g,j,32,6,
    'fresh32() exact matrix construction; research-audits/fresh-odd-graph-parity.md certifies minimum 6.')
norm_source=ROOT/'experiments/dyadic_counterexample.json'
norm=json.loads(norm_source.read_text())
g=norm['integral_gram']; j=shift(16)
add('norm97-primitive',g,j,16,10,'experiments/dyadic_counterexample.json; independently checked enumeration certificate.')
u=fmpz_mat(identity(16)); ui=fmpz_mat(identity(16)); large=2**64+13
for i in range(16):
    k=(i+1)%16
    for a in range(16):
        u[a,i]+=(-1)**i*large*u[a,k]
        ui[k,a]-=(-1)**i*large*ui[i,a]
assert abs(int(u.det()))==1
assert u*ui==fmpz_mat(identity(16))
transport=ui*fmpz_mat(j)*u
add('norm97-large-shear',rows(u.transpose()*fmpz_mat(g)*u),
    [[int(x) for x in row] for row in transport.tolist()],16,10,
    'Fixed product of elementary column shears, explicitly specified in PROTOCOL.md.')
scale=2**128+51
add('norm97-large-scale',[[scale*x for x in row] for row in g],j,16,10*scale,
    'Exact integer scalar multiple of the primitive norm97 fixture; explicit grid control.')
nonfree_source=ROOT/'experiments/nonfree_class.json'
nonfree=json.loads(nonfree_source.read_text())
add('unitary-I193',nonfree['gram'],nonfree['action'],32,3,
    'experiments/nonfree_class.json; ordinary nonprincipal class, integral determinant-one Gram, minimum 3.')
graph_source=HERE.parent/'global_graph_fixtures.json'
graph=next(a for a in json.loads(graph_source.read_text()) if a['name']=='dense-n8-q16')
h=graph['H'][0][0]; n=8; q=graph['Q']; mult=[[0]*n for _ in range(n)]
for col in range(n):
    for k,value in enumerate(h):
        mult[(k+col)%n][col]+=(1 if k+col<n else -1)*value
b=[[int(i==j) if i<n else mult[i-n][j] for j in range(n)]
   +[q*int(i==n+j) for j in range(n)] for i in range(2*n)]
action=[[0]*(2*n) for _ in range(2*n)]
for block in (0,n):
    for i,row in enumerate(shift(n)):
        for k,value in enumerate(row): action[block+i][block+k]=value
bm=fmpz_mat(b)
add('dense-n8-q16',rows(bm.transpose()*bm),action,8,27,
    'Archived dense graph H=[2,15,2,12,7,1,5,14], Q=16; exact original Gram enumerator certified 27.')
for a,t in ((11,4),(101,11)):
    j=shift(4)
    g=[[a*int(i==k)+t*(j[i][k]+j[k][i]) for k in range(4)] for i in range(4)]
    add(f'tiny-marked-{a}-{t}',g,j,4,a,
        'Fixed integral negacyclic metric; reference minimum checked independently by complete box enumeration.')
with (HERE/'panel.json').open('x') as handle:
    json.dump(panel,handle,indent=2,sort_keys=True);handle.write('\n')
sources=[source,norm_source,nonfree_source,graph_source,
         ROOT/'experiments/odd_dual_certificate.py',
         ROOT/'research-audits/fresh-odd-graph-parity.md',
         HERE.parent/'public-line-cone/gp_exact_search.py']
with (HERE/'provenance.json').open('x') as handle:
    json.dump({str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},handle,indent=2,sort_keys=True)
    handle.write('\n')
print(json.dumps({'fixtures':len(panel),'construction_seconds':record['seconds']}))
