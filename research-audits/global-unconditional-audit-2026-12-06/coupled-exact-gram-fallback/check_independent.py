"""Independent exact tree-prefix replay; no producer/historical imports."""
import copy,hashlib,json,os,sys,tempfile,time,traceback
from math import gcd,isqrt
from pathlib import Path
from flint import fmpq,fmpq_mat,fmpz_mat
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
PARENT=HERE.parent
MODULUS=(1<<61)-1
BASE=1000003
LIMIT=1000000
NAMES=['processed_nodes','candidate_offers','leaf_nodes','nonzero_leaves','used_rejections','empty_intervals','grid_tightenings','improvements','events']
class Incomplete(Exception):pass
def load(path):return json.loads(Path(path).read_text())
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def rows(a):return [[int(x) for x in row] for row in a]
def zm(a):return fmpz_mat(rows(a))
def qm(a):return fmpq_mat([[fmpq(str(x)) for x in row] for row in a])
def eye(d):return zm([[int(i==j) for j in range(d)] for i in range(d)])
def energy(g,w):return sum(w[i]*g[i][j]*w[j] for i in range(len(w)) for j in range(len(w)))
def rational(x):return fmpq(str(x))
def parts(q):return int(q.numerator),int(q.denominator)
def check_word(g,best,w):
    assert type(best) is int and 34<=best<=45
    assert isinstance(w,list) and len(w)==len(g) and any(w)
    assert all(type(x) is int for x in w) and energy(g,w)==best
def check_completion(h,tri):
    d=len(h);assert len(tri)==d and all(len(r)==d for r in tri)
    t=[[rational(x) for x in row] for row in tri]
    assert all(t[i][i]>0 for i in range(d))
    r=[[int(i==j) if j<=i else t[i][j] for j in range(d)] for i in range(d)]
    diagonal=[[t[i][i] if i==j else 0 for j in range(d)] for i in range(d)]
    assert qm(r).transpose()*qm(diagonal)*qm(r)==qm(h)
    return t
def provenance(data):
    sealed=load(HERE/'freeze.json')
    for name,digest in sealed['hashes'].items():assert sha(HERE/name)==digest,name
    source={}
    for key,relative in data['source_paths'].items():
        path=PARENT/relative;assert sha(path)==data['source_hashes'][key]
        source[key]=load(path)
    old=source['old_input'];assert data['input']==old['input'] and rows(data['U'])==rows(old['U'])
    prep=source['old_case']['result']['preparation']
    assert rows(data['U'])==rows(prep['U']) and rows(data['saved_gram'])==rows(prep['gram'])
    assert data['saved_lll_conditions']==prep['lll_conditions'] and prep['unimodular_verified'] is True
    case=source['old_panel']['cases'][3]
    assert data['input']['id']==case['id'] and int(data['input']['n'])==int(case['n'])
    assert rows(data['input']['G'])==rows(case['G']) and rows(data['input']['J'])==rows(case['J'])
    inc=source['old_incumbent'];assert data['incumbent']==inc['incumbent']==45
    assert data['witness']==inc['witness'] and data['lower_bound']==34
    for key in ('old_case_independent','old_bellman_independent','old_lower_independent','old_current_independent'):
        assert source[key]['status']=='PASS'
    assert source['old_lower_result']['checkpoint']['global_lower_bound']==34
    assert source['old_lower_independent']['global_lower_bound']==34
    assert source['old_current_result']['checkpoint']['lower_bound']==34
    assert source['old_current_result']['checkpoint']['upper_bound']==45
    assert source['old_current_independent']['global_lower_bound']==34
    assert source['old_current_independent']['upper_bound']==45
    old_cost=source['old_current_preparation']
    assert data['inherited_costs']==dict(preceding_stages=old_cost['inherited_stages'],original_costs=old_cost['original_costs'],
        full_cap_wrapper_seconds=source['old_current_process']['seconds'],full_cap_seal_seconds=source['old_current_freeze_process']['seconds'])
    return len(sealed['hashes'])
def geometry(data):
    inp=data['input'];assert int(inp['n'])==16
    g,j,u=map(rows,(inp['G'],inp['J'],data['U']));d=len(g)
    assert d==32 and all(len(a)==d and all(len(r)==d for r in a) for a in (g,j,u))
    gm,jm,um=map(zm,(g,j,u))
    assert gm==gm.transpose() and jm**16==-eye(d)
    assert jm.transpose()*gm*jm==gm and abs(int(um.det()))==1
    h=rows((um.transpose()*gm*um).tolist());assert h==rows(data['saved_gram'])
    content=gcd(*(g[i][j]*(1 if i==j else 2) for i in range(d) for j in range(i,d)))
    assert content>0;check_word(g,data['incumbent'],data['witness'])
    return g,j,u,h,content
def preparation(data,rec,geo):
    g,j,u,h,content=geo
    assert rec['status']=='PASS' and rec['input_sha256']==sha(HERE/'input.json')
    assert [rows(rec[k]) for k in ('G','J','U','H')]==[g,j,u,h]
    assert rec['grid']==content and rec['lower']==34
    assert rec['initial_best']==45 and rec['initial_word']==data['witness']
    assert rec['saved_basis_reused'] is True and rec['lll_rerun'] is False
    assert rec['saved_lll_conditions']==data['saved_lll_conditions']
    check_word(g,rec['initial_best'],rec['initial_word'])
    return check_completion(h,rec['tri'])
def checkpoint(cp,geo):
    if cp is None:return 45
    g,j,u,h,content=geo
    assert isinstance(cp,list) and len(cp)==5
    best,w,counts,digest,history=cp;check_word(g,best,w)
    assert len(counts)==9 and all(type(x) is int and x>=0 for x in counts)
    assert counts[0]<=LIMIT and counts[7]==len(history)
    assert type(digest) is int and 0<=digest<MODULUS
    previous_best,previous_node=45,0
    for event in history:
        assert len(event)==4
        node,b,word,z=event
        assert type(node) is int and previous_node<node<=counts[0]
        assert 34<=b<previous_best and len(z)==len(g) and all(type(x) is int for x in z)
        expected=[sum(u[i][k]*z[k] for k in range(len(g))) for i in range(len(g))]
        assert word==expected and energy(h,z)==b;check_word(g,b,word)
        previous_best,previous_node=b,node
    if history:assert [best,w]==history[-1][1:3]
    else:assert best==45
    return best

class Replay:
    def __init__(self,geo,tri,data,payload,deadline):
        self.g,self.j,self.u,self.h,self.grid=geo
        self.tri,self.d=tri,len(self.g)
        self.best,self.word=45,data['witness'][:]
        self.coords=[0]*self.d
        self.counts,self.digest,self.history=[0]*9,1,[]
        self.code,self.frontier=0,[]
        self.target_code,self.target_nodes=payload[0],payload[3][0]
        self.deadline=deadline
    def emit(self,tokens):
        self.counts[8]+=1
        h=(self.digest*BASE+len(tokens))%MODULUS
        for token in tokens:h=(h*BASE+int(token))%MODULUS
        self.digest=h
    def stop(self,code,level,used):
        self.code=code;self.frontier=[level,str(used),self.coords[:]]
        a,b=parts(used);self.emit([6,code,self.counts[0],level,a,b]+self.coords)
    def visit(self,level,used):
        # Replay the saved deterministic prefix, not a second wall clock.
        if self.counts[0]==self.target_nodes and self.target_code in (1,2):
            if self.target_code==1:assert self.target_nodes==LIMIT
            else:assert self.target_nodes<LIMIT
            self.stop(self.target_code,level,used);return
        assert self.counts[0]<LIMIT
        assert self.counts[0]<self.target_nodes,'record omits a processed node'
        if self.counts[0]%1024==0 and time.perf_counter()>=self.deadline:
            raise Incomplete('independent replay deadline')
        self.counts[0]+=1;a,b=parts(used)
        self.emit([1,level,a,b,self.best])
        bound=(self.best-1)//self.grid*self.grid
        if bound<self.best-1:self.counts[6]+=1
        if used>bound:
            self.counts[4]+=1;self.emit([2,level,bound]);return
        if level==0:
            self.counts[2]+=1
            if used>0:
                self.counts[3]+=1;assert used.denominator==1
                value=int(used);assert 34<=value<self.best
                z=self.coords[:]
                word=[sum(self.u[i][k]*z[k] for k in range(self.d)) for i in range(self.d)]
                # Exact square completion proves every leaf energy identity;
                # all strict improvements also receive direct original checks.
                assert energy(self.h,z)==value;check_word(self.g,value,word)
                self.best,self.word=value,word;self.counts[7]+=1
                self.history.append([self.counts[0],value,word,z])
                self.emit([5,value]+z)
                if value==34:self.stop(3,level,used)
            return
        i=level-1
        offset=sum((self.tri[i][j]*self.coords[j] for j in range(i+1,self.d)),fmpq(0))
        num,den=parts(offset)
        radius=(bound-used)/self.tri[i][i];rn,rd=parts(radius)
        amax=isqrt((rn*den*den)//rd)
        lo=-((amax+num)//den);hi=(amax-num)//den
        self.emit([3,level,lo,hi,num,den,bound])
        if lo>hi:self.counts[5]+=1
        for val in range(lo,hi+1):
            self.coords[i]=val;self.counts[1]+=1;self.emit([4,level,val])
            self.visit(i,used+self.tri[i][i]*(val+offset)**2)
            if self.code:return
        self.coords[i]=0
    def run(self):
        self.emit([0,self.d,self.grid,45,34])
        self.visit(self.d,fmpq(0))
        self.emit([7,self.code,self.best])
        return [self.code,self.best,self.word,self.counts,self.digest,self.frontier,self.history]

def payload_binding(payload,expected):
    assert isinstance(payload,list) and len(payload)==8
    assert type(payload[7]) is int and payload[7]>=0
    assert payload[:7]==expected
def rejected(fn):
    try:fn()
    except (AssertionError,ValueError,TypeError,IndexError,ZeroDivisionError):return True
    raise AssertionError('corrupted record accepted')

def main():
    started=time.perf_counter();out=Path(sys.argv[1]);destination=out/'independent_results.json'
    assert not destination.exists()
    report=dict(status='PARTIAL',validated_upper_bound=45,inherited_lower_bound=34,tree_verified=False,corruptions=[])
    replay=None
    try:
        data=load(HERE/'input.json');report['frozen_hashes_checked']=provenance(data)
        geo=geometry(data);results=load(out/'results.json')
        assert results['input_sha256']==sha(HERE/'input.json')
        assert results['preparation']==load(out/'preparation_process.json')
        if (out/'producer_process.json').exists():
            assert results['producer']==load(out/'producer_process.json')
        else:assert results['producer'] is None
        assert results['artifact_inventory']==load(out/'artifact_inventory.json')
        for name,meta in results['artifact_inventory'].items():
            assert name!='active_process.json','mutable supervisor log must not be inventoried here'
            path=out/name
            assert path.stat().st_size==meta['bytes'] and sha(path)==meta['sha256'],name
        report['results_sha256']=sha(out/'results.json');report['freeze_sha256']=sha(HERE/'freeze.json')
        cp=results.get('checkpoint')
        if (out/'search_checkpoint.json').exists():assert cp==load(out/'search_checkpoint.json')
        report['validated_upper_bound']=checkpoint(cp,geo)
        badword=data['witness'][:];badword[0]+=100
        report['corruptions'].append(dict(kind='original_word',rejected=rejected(lambda:check_word(geo[0],45,badword))))
        if not (out/'prepare.json').exists():raise Incomplete('preparation produced no square completion')
        prep=load(out/'prepare.json');tri=preparation(data,prep,geo)
        prep_record=results['preparation_record']
        assert prep_record==load(out/'prepare_record.json') and prep_record['status']=='PASS'
        assert prep_record['prepare_sha256']==sha(out/'prepare.json')
        badtri=copy.deepcopy(prep['tri']);badtri[0][0]=str(rational(badtri[0][0])+1)
        report['corruptions'].append(dict(kind='square_completion',rejected=rejected(lambda:check_completion(geo[3],badtri))))
        rec=results.get('record')
        if not isinstance(rec,dict) or 'payload' not in rec:
            raise Incomplete('no complete GP prefix record; checkpoint words only')
        assert rec==load(out/'producer.json')
        assert rec['input_sha256']==sha(HERE/'input.json') and rec['preparation_sha256']==sha(out/'prepare.json')
        payload=rec['payload'];assert len(payload)==8
        code,best,w,counts,digest,frontier,history,gp_ms=payload
        assert code in (0,1,2,3) and len(counts)==9
        assert all(type(x) is int and x>=0 for x in counts) and counts[0]<=LIMIT
        assert cp==[best,w,counts,digest,history];checkpoint(cp,geo)
        assert rec['counts']==dict(zip(NAMES,counts))
        assert rec['stop_code']==code and rec['search_complete']==(code==0)
        assert rec['status']==('EXACT' if code in (0,3) else 'UNKNOWN')
        assert rec['lower_bound']==(best if code in (0,3) else 34)
        assert rec['upper_bound']==best and rec['witness']==w
        assert rec['minimum']==(best if code in (0,3) else None) and rec['tree_verified'] is False
        assert (frontier==[])==(code==0)
        if code==3:assert best==34
        replay=Replay(geo,tri,data,payload,started+56)
        expected=replay.run();payload_binding(payload,expected)
        bad=copy.deepcopy(payload);bad[4]=(bad[4]+1)%MODULUS
        report['corruptions'].append(dict(kind='tree_digest_binding',rejected=rejected(lambda:payload_binding(bad,expected))))
        process_ok=(results['preparation']['returncode']==0 and not results['preparation']['timed_out']
            and isinstance(results.get('producer'),dict) and results['producer']['returncode']==0
            and not results['producer']['timed_out'] and rec['process_status']=='PASS')
        report.update(status='PASS' if process_ok else 'PARTIAL',tree_verified=True,validated_upper_bound=best,
            lower_bound=best if code in (0,3) else 34,mathematical_status=rec['status'],minimum=rec['minimum'],
            stop_code=code,replayed_counts=dict(zip(NAMES,replay.counts)),digest=replay.digest,
            frontier=replay.frontier,improvement_count=len(replay.history),
            scope='Independent complete deterministic tree or stopped prefix; no GP producer import.')
    except Incomplete as exc:report['reason']=str(exc)
    except Exception as exc:report.update(status='FAIL',reason=repr(exc),traceback=traceback.format_exc())
    if replay is not None:report['independent_processed_nodes']=replay.counts[0]
    report['corruptions_rejected']=sum(x['rejected'] for x in report['corruptions'])
    report['seconds']=time.perf_counter()-started
    # Exclusive atomic publication, with an orphan preserved on failure.
    with tempfile.NamedTemporaryFile(mode='w',dir=out,prefix='independent_results.pending.',delete=False) as f:
        temporary=Path(f.name)
        json.dump(report,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(temporary,destination)
    temporary.unlink()
    return int(report['status']=='FAIL')
if __name__=='__main__':raise SystemExit(main())
