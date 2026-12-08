"""Independent nearest-neighbor certificate checker: source preparation only.

Rational utilities are copied as source text, never imported from an old run.
The native stream checks every Bellman inequality and an attained predecessor;
it does not perform dynamic programming or repeat a producer optimizer.
Schema integration is complete. Reciprocal/root review precedes any execution.
"""
from fractions import Fraction as Q
from math import gcd,lcm,isqrt
from itertools import product
from pathlib import Path
import copy,hashlib,json,os,signal,struct,subprocess,sys,tempfile,time,traceback
from flint import fmpq,fmpq_mat,fmpz_mat
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
RUN=ROOT/'run'
START=time.monotonic();COUNTS={};CACHE={}
def charge(k,n=1):COUNTS[k]=COUNTS.get(k,0)+n
def guard():
    if time.monotonic()-START>57:raise TimeoutError('independent soft deadline')

def rat(x):
    if isinstance(x,(Q,int,str,float)): return Q(x)
    return Q(int(x.numerator),int(x.denominator))

def matrix(a): return fmpq_mat([[fmpq(rat(x).numerator,rat(x).denominator) for x in r] for r in a])

def rows(a): return [[rat(x) for x in r] for r in a.tolist()]

def ident(n): return matrix([[int(i==j) for j in range(n)] for i in range(n)])

def column(a,j): return tuple(rat(a[i,j]) for i in range(a.nrows()))

def cols(cs): return matrix(list(zip(*cs)))

def isint(a): return all(rat(x).denominator==1 for r in a.tolist() for x in r)

def integer(a):
    assert isint(a)
    return fmpz_mat([[int(x) for x in r] for r in a.tolist()])

def power(a,k):
    r=ident(a.nrows())
    while k:
        if k&1: r=r*a
        a=a*a; k//=2
    return r

def enc(a):
    if isinstance(a,Q): return str(a)
    if isinstance(a,(tuple,list)): return [enc(x) for x in a]
    if isinstance(a,dict): return {k:enc(v) for k,v in a.items()}
    return a

def dh(a): return hashlib.sha256(json.dumps(enc(a),separators=(',',':')).encode()).hexdigest()

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def read(p): return json.loads(Path(p).read_text())

def eq(a,b): assert enc(a)==b,(enc(a),b)

def same(a,b): assert matrix(a)==matrix(b)

def bitmax(a):
    if isinstance(a,(Q,int,str)):
        try:
            x=Q(a); return max(abs(x.numerator).bit_length(),x.denominator.bit_length())
        except (ValueError,ZeroDivisionError): return 0
    if isinstance(a,dict): return max([0]+[bitmax(v) for v in a.values()])
    if isinstance(a,(list,tuple)): return max([0]+[bitmax(v) for v in a])
    return 0

def norm(g,v): return rat((matrix([v])*g*matrix([[x] for x in v]))[0,0])

def grid(g):
    assert isint(g)
    return gcd(*(int(g[i,j])*(1 if i==j else 2) for i in range(g.nrows()) for j in range(i,g.nrows())))

def ldlt(g):
    a=rows(g); n=len(a); l=[[Q(int(i==j)) for j in range(n)] for i in range(n)]; d=[]
    for k in range(n):
        pivot=a[k][k]; assert pivot>0; d.append(pivot)
        for i in range(k+1,n): l[i][k]=a[i][k]/pivot
        for i in range(k+1,n):
            for j in range(i,n): a[j][i]=a[i][j]=a[i][j]-l[i][k]*l[j][k]*pivot
    for k in range(n): l[k][k]=Q(0)
    return l,d

def ceilroot(a,n):
    lo,hi=0,1<<((a.bit_length()+n-1)//n)
    while lo<hi:
        z=(lo+hi)//2
        if z**n>=a: hi=z
        else: lo=z+1
    return lo

def load_saved(path):
    try:return read(path),None
    except (OSError,ValueError) as exc:return None,repr(exc)

def atomic_write(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
    try:
        with os.fdopen(fd,'w') as f:
            json.dump(enc(value),f,indent=2,sort_keys=True);f.write('\n');f.flush();os.fsync(f.fileno())
        os.link(tmp,path)
    except BaseException:
        # Preserve an unpublished temporary as failure evidence.
        raise
    else:os.unlink(tmp)


def negacyclic(n):
    return matrix([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])


def expected_control(index):
    assert index in (0,1,2);n=(4,2,4)[index];t=negacyclic(n);unit=ident(n)
    if index==0:b=unit
    elif index==1:b=matrix([[Q(3,5),Q(-4,5)],[Q(4,5),Q(3,5)]])
    else:b=(2*unit-t)*(2*unit-t.transpose()).inv()
    return dict(B=b,G0=unit,J=t,G=3*unit+t+t.transpose())


class CaseGeometry:
    """Independent identities, with no use of archived minima or theta data."""
    def __init__(self,index,b,g0,j,g):
        self.index=index;self.n=(4,2,4,32)[index];self.p=(1,5,17,193)[index]
        self.b=matrix(b);self.g0=matrix(g0);self.j=matrix(j);self.g=matrix(g)
        n=self.n;unit=ident(n);self.t=negacyclic(n)
        assert all(a.nrows()==a.ncols()==n for a in (self.b,self.g0,self.j,self.g))
        assert self.b.det()!=0 and isint(self.g0) and isint(self.g) and isint(self.j)
        assert self.g0==self.g0.transpose() and self.g==self.g.transpose()
        ldlt(self.g0);ldlt(self.g)
        assert self.b.transpose()*self.b==self.g0
        assert self.b*self.j==self.t*self.b and power(self.j,n)==-unit
        assert self.j.transpose()*self.g0*self.j==self.g0
        canonical=3*unit+self.t+self.t.transpose()
        assert self.t.transpose()*canonical*self.t==canonical
        assert self.g==self.b.transpose()*canonical*self.b
        assert self.g==self.g0*(3*unit+self.j+self.j.inv())
        assert self.j.transpose()*self.g*self.j==self.g
        assert abs(rat(self.b.det()))==1 and isint(self.p*self.b)
        if index<3:
            expected=expected_control(index)
            for name in ('B','G0','J','G'):
                assert expected[name]==getattr(self,dict(B='b',G0='g0',J='j',G='g')[name])
        self.incumbent_index=min(range(n),key=lambda k:(rat(self.g[k,k]),k))
        self.incumbent=[int(k==self.incumbent_index) for k in range(n)]
        self.upper=norm(self.g,self.incumbent)
        assert self.upper==(9 if index==3 else 3)
        self.binv=self.b.inv();charge('verified_original_geometries')

    def verify_intersection(self,denominator,w,k,h):
        n=self.n;generators=cols([column(self.binv.transpose(),j) for j in range(n)]+[column(ident(n),j) for j in range(n)])
        den=lcm(*(x.denominator for row in rows(generators) for x in row))
        assert denominator==den;w=matrix(w);k=matrix(k);h=matrix(h)
        assert w.nrows()==w.ncols()==n and isint(w) and w.det()!=0
        assert k==w/fmpq(den) and h==k.transpose().inv()
        scaled=generators*fmpq(den);assert isint(scaled) and isint(w.inv()*scaled)
        smith=integer(scaled).snf();divisor=1
        invariants=[]
        for i in range(n):
            a=abs(int(smith[i,i]));assert a>0;divisor*=a;invariants.append(a)
        assert abs(rat(w.det()))==divisor
        assert isint(h) and isint(self.binv*h)
        assert abs(rat(h.det()))==self.p and abs(rat((self.binv*h).det()))==self.p
        self.h=h;self.hinv=h.inv();charge('dual_sum_smith_index_certificates')
        return generators,invariants

    def acquire_quotient(self):
        n=self.n;p=self.p
        if p==1:
            self.a=[0]*n;self.v=[Q(0)]*n;self.lam=None
            self.syndrome_row=None;self.generator_column=None;self.fractional_coordinate=None
            self.inverse_residue=None;self.generator_residue=None
        else:
            assert p%2 and all(p%q for q in range(2,isqrt(p)+1))
            i=next(i for i,row in enumerate(rows(self.hinv)) if any(x.denominator!=1 for x in row))
            raw=[rat(self.hinv[i,j])*p for j in range(n)];assert all(x.denominator==1 for x in raw)
            self.a=[int(x)%p for x in raw];assert any(self.a)
            assert all(int(x)%p==0 for x in rows(matrix([self.a])*self.h)[0])
            j=next(j for j in range(n) if any(x.denominator!=1 for x in column(self.b,j)))
            self.v=list(column(self.b,j));numerators=[p*x for x in self.v];assert all(x.denominator==1 for x in numerators)
            c=next(c for c,x in enumerate(numerators) if int(x)%p)
            residue=int(numerators[c])%p;inverse=pow(residue,-1,p)
            tv=column(self.t*cols([self.v]),0);tvnum=p*tv[c];assert tvnum.denominator==1
            lam=int(tvnum)*inverse%p;assert lam!=0 and pow(lam,n,p)==p-1 and pow(lam,2*n,p)==1
            assert isint(self.hinv*cols([[x-lam*y for x,y in zip(tv,self.v)]]))
            self.lam=lam;self.syndrome_row=i;self.generator_column=j;self.fractional_coordinate=c
            self.inverse_residue=inverse;self.generator_residue=residue
        orbits=[[0]];unused=set(range(1,p))
        while unused:
            c=min(unused);orbit=[];v=c
            for _ in range(2*n):
                assert v in unused;unused.remove(v);orbit.append(v);v=v*self.lam%p
            assert v==c;orbits.append(orbit)
        assert len(orbits)==(1,2,3,4)[self.index]
        assert sorted(x for orbit in orbits for x in orbit)==list(range(p))
        self.orbits=orbits;self.representatives=[o[0] for o in orbits];self.cosets=[]
        for c in self.representatives:
            r=[]
            for x in self.v:
                numerator=p*c*x;assert numerator.denominator==1
                z=int(numerator)%p
                if z>p//2:z-=p
                r.append(z)
            shift=[c*x-Q(z,p) for x,z in zip(self.v,r)];assert all(x.denominator==1 for x in shift)
            shift=list(map(int,shift));syndrome=sum(x*y for x,y in zip(self.a,shift))%p
            digits=[];physical=[]
            for z in r:
                lo=-((3*p+z)//p);hi=(3*p-z)//p
                choices=list(range(lo,hi+1));assert len(choices)<=7
                values=[z+p*t for t in choices];assert all(abs(t)<=3*p for t in values)
                digits.append(choices);physical.append(values)
            self.cosets.append(dict(representative=c,r=r,shift=shift,syndrome=syndrome,digits=digits,numerators=physical))
        charge('quotient_classes_checked',p);charge('quotient_orbits',len(orbits))
        return self.cosets

    def original_word(self,numerators,energy):
        assert len(numerators)==self.n and all(isinstance(x,int) for x in numerators) and any(numerators)
        assert all(abs(x)<=3*self.p for x in numerators)
        y=cols([[Q(x,self.p) for x in numerators]]);word=self.binv*y
        assert isint(word);integer_word=[int(x) for x in column(word,0)]
        assert norm(self.g,integer_word)==Q(energy,self.p*self.p)
        charge('original_words_checked');return integer_word


def reference_box(context):
    assert context.index<3;n=context.n;g=rows(context.g)
    best=None;best_word=None;count=0
    for word in product(range(-3,4),repeat=n):
        count+=1
        if not any(word):continue
        energy=sum(g[i][j]*word[i]*word[j] for i in range(n) for j in range(n))
        if best is None or energy<best:best=energy;best_word=word
    assert count==(2401,49,2401)[context.index] and best==3
    charge('independent_control_box_words',count)
    return dict(words=count,minimum=str(best),witness=list(best_word))


def verify_dual_record(record,generators):
    vectors=[column(generators,j) for j in range(generators.ncols())]
    assert record['generator_count']==len(vectors) and record['generator_sha256']==dh(vectors)
    den=int(record['denominator']);w=matrix(record['integer_basis']);k=matrix(record['basis'])
    assert k==w/fmpq(den)
    # All fixed cases have at most 64 generators and fit one HNF batch.
    assert len(vectors)<=64 and len(record['batches'])==1
    batch=record['batches'][0]
    eq(dict(offset=0,count=len(vectors),rank=w.ncols(),basis_sha256=dh([list(map(int,column(w,j))) for j in range(w.ncols())])),batch)
    assert record['max_retained_columns']==len(vectors) and rat(record['seconds'])>=0


def verify_euclid(record,a,p):
    r0,r1=a,p;s0,s1=1,0;t0,t1=0,1
    for step in record['steps']:
        assert r1
        eq(dict(r0=r0,r1=r1,quotient=r0//r1,s0=s0,s1=s1,t0=t0,t1=t1),step)
        q=step['quotient'];r0,r1=r1,r0-q*r1;s0,s1=s1,s0-q*s1;t0,t1=t1,t0-q*t1
    assert r1==0 and r0==1 and s0*a+t0*p==1
    eq(dict(gcd=1,s=s0,t=t0,inverse=s0%p),{k:record[k] for k in ('gcd','s','t','inverse')})


def verify_prepared_case(record,data):
    guard();eq(data,record['input']);index=data['index']
    c=CaseGeometry(index,data['B'],data['G0'],data['J'],data['G']);n,p=c.n,c.p
    assert record['n']==n and record['p']==p and data['expected_index']==p
    same(rows(c.t),record['T']);same(rows(3*ident(n)+c.t+c.t.transpose()),record['canonical_gram'])
    same(rows(c.binv),record['B_inverse']);eq(ldlt(c.g0)[1],record['G0_pivots']);eq(ldlt(c.g)[1],record['G_pivots'])
    dual=record['dual_sum'];generators,_=c.verify_intersection(int(dual['denominator']),dual['integer_basis'],dual['basis'],record['intersection_basis'])
    eq([column(generators,j) for j in range(2*n)],record['dual_generators']);verify_dual_record(dual,generators)
    same(rows(matrix(dual['basis']).inv()*generators),record['dual_sum_generator_coordinates'])
    same(rows(c.hinv),record['intersection_inverse']);same(rows(c.binv*c.h),record['intersection_original_coordinates'])
    action=c.hinv*c.t*c.h;assert isint(action);same(rows(action),record['intersection_action'])
    c.acquire_quotient()
    for field,value in [('syndrome_row_index',c.syndrome_row),('syndrome',c.a),('generator_column',c.generator_column),
                        ('generator',c.v),('fractional_coordinate',c.fractional_coordinate),('lambda_value',c.lam)]:eq(value,record[field])
    if p==1:
        assert record['euclid'] is None;difference=[0]*n
    else:
        verify_euclid(record['euclid'],c.generator_residue,p)
        difference=list(map(int,column(c.hinv*(c.t-c.lam*ident(n))*cols([c.v]),0)))
    eq(difference,record['action_difference_in_intersection'])
    eq([] if p==1 else list(range(2,isqrt(p)+1)),record['prime_trial_divisors'])
    eq([dict(representative=o[0],classes=o) for o in c.orbits],record['orbits'])
    assert len(record['cosets'])==len(c.cosets)
    for i,(coset,saved) in enumerate(zip(c.cosets,record['cosets'])):
        eq(dict(index=i,representative=coset['representative'],orbit=c.orbits[i],centered_numerators=coset['r'],
                integer_shift=coset['shift'],target_syndrome=coset['syndrome'],digits=coset['digits'],numerators=coset['numerators']),saved)
    assert record['context_count']==sum(len(x['digits'][0]) for x in c.cosets)
    physical=column(c.b*cols([c.incumbent]),0);assert all(abs(x)<=3 for x in physical)
    eq(dict(index=c.incumbent_index,word=c.incumbent,energy=c.upper,physical=physical),record['incumbent'])
    assert rat(data['expected_upper'])==c.upper and rat(record['input_grid'])==grid(c.g)
    assert record['cost_absolute_bound']==45*n*p*p and rat(record['seconds'])>=0
    return c


def independent_parameter_text(contexts):
    lines=['NNIT1',f'{len(contexts)} 20000000 33554432']
    for c in contexts:
        lines.append(f'{c.index} {c.n} {c.p} {len(c.cosets)} {int(c.upper)}');lines.append(' '.join(map(str,c.a)))
        for i,coset in enumerate(c.cosets):
            lines.append(f"{i} {coset['representative']} {coset['syndrome']}")
            for r,digits,values in zip(coset['r'],coset['digits'],coset['numerators']):
                row=[r,len(digits)]
                for z,t in zip(digits,values):row.extend((z,t))
                lines.append(' '.join(map(str,row)))
    return '\n'.join(lines)+'\n'


def atomic_text(path,value):
    path=Path(path);fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
    with os.fdopen(fd,'w') as f:f.write(value);f.flush();os.fsync(f.fileno())
    os.link(tmp,path);os.unlink(tmp)


def write_independent_jobs(entries,path,parameters_sha):
    lines=['NN_BELLMAN_CHECK_V1',f'{len(entries)} {parameters_sha}']
    for i,(c,rep,first,filename) in enumerate(entries):
        co=c.cosets[rep]
        lines.append(f"{i} {c.index} {rep} {c.n} {c.p} {co['syndrome']} {first} {filename}")
        lines.append(' '.join(map(str,c.a)));lines.append(' '.join(map(str,co['r'])))
        for digits in co['digits']:lines.append(' '.join(map(str,[len(digits)]+digits)))
    atomic_text(path,'\n'.join(lines)+'\n')


OLD_BINDINGS=[
 'sparse-factor-unary-theta/panel.json','sparse-factor-unary-theta/freeze.json',
 'sparse-factor-unary-theta/run/case_3.json','sparse-factor-unary-theta/run/independent_results.json',
 'sparse-factor-unary-theta/run/results.json','sparse-factor-unary-theta/run/process.json',
 'unary-trace-square-acquisition/panel.json','unary-trace-square-acquisition/freeze.json',
 'unary-trace-square-acquisition/run/case_1.json','unary-trace-square-acquisition/run/independent_results.json',
 'unary-trace-square-acquisition/run/results.json','unary-trace-square-acquisition/run/outer_process.json',
 'unary-trace-square-powers/freeze.json','unary-trace-square-powers/run/outer_process.json',
 'unary-index-four-orbit-products/freeze.json','unary-index-four-orbit-products/run/outer_process.json']


def verify_panel():
    panel=read(ROOT/'panel.json');base=ROOT.parent
    eq([dict(path='../'+p,sha256=sha(base/p)) for p in OLD_BINDINGS],panel['bindings'])
    charge('inherited_file_bindings',len(OLD_BINDINGS))
    assert panel['radius']==3 and panel['transition_cap']==20000000 and panel['table_payload_cap']==33554432
    eq(dict(seal=10,prepare=10,compile=15,producer=30,readout=5,checker=60,outer=130),panel['caps'])
    cases=panel['cases'];assert len(cases)==4
    ids=['integral_index1','gaussian_index5','quartic_index17','perturbed_nonprincipal_degree32']
    for i,data in enumerate(cases):
        assert data['index']==i and data['id']==ids[i] and data['expected_index']==(1,5,17,193)[i]
        assert rat(data['expected_upper'])==(9 if i==3 else 3) and rat(data['inherited_lower'])==(7 if i==3 else 1)
    old=base/'sparse-factor-unary-theta';acq=base/'unary-trace-square-acquisition'
    source=read(old/'run/case_3.json');raw=source['result'];original=raw['original_input']
    new=read(acq/'run/case_1.json')['result']['original_input']
    assert source['id']==original['id']=='saved-unary-6' and new['id']==ids[3]
    eq(original,read(acq/'panel.json')['provenance'][1]['source_original_input'])
    eq(raw['embedding'],cases[3]['B']);eq(original['G'],cases[3]['G0']);eq(original['J'],cases[3]['J'])
    eq(new['gram'],cases[3]['G']);eq(new['action'],cases[3]['J'])
    oldresults=read(old/'run/results.json');assert oldresults['cases'][3]['record']==source
    oldind=read(old/'run/independent_results.json');newind=read(acq/'run/independent_results.json')
    assert oldind['status']==newind['status']=='PASS'
    assert oldind['cases'][3]['id']==original['id'] and oldind['cases'][3]['completed']
    assert newind['results_sha256']==sha(acq/'run/results.json')
    assert newind['panel_sha256']==sha(acq/'panel.json') and newind['freeze_sha256']==sha(acq/'freeze.json')
    assert read(acq/'panel.json')['cases'][1]==new
    # This old minimum supports only the explicitly inherited lower bound.
    assert raw['status']=='EXACT' and rat(raw['minimum'])==3
    eq(dict(base_id='saved-unary-6',base_minimum=raw['minimum'],
            proof='qprime(x)=q0(x)+q0((I+J)x); second term positive even',derived_lower=7),
       panel['source_minimum_used_only_for_inherited_bound'])
    inherited=dict(canonical_run=read(old/'run/process.json'),canonical_fixture=read(old/'freeze.json')['fixture_and_hash_seconds'],
                   original_children=read(old/'panel.json')['inherited_case_costs'],
                   later_outer={name:read(base/name/'run/outer_process.json')['outer_seconds'] for name in
                    ('unary-trace-square-acquisition','unary-trace-square-powers','unary-index-four-orbit-products')})
    eq(inherited,panel['inherited_records'])
    return panel


def verify_preparation(panel):
    prep=read(RUN/'preparation.json');assert prep['status']=='COMPLETE' and prep['panel_sha256']==sha(ROOT/'panel.json')
    assert len(prep['cases'])==4;contexts=[]
    for data,record in zip(panel['cases'],prep['cases']):
        c=verify_prepared_case(record,data);contexts.append(c)
        eq(dict(panel_sha256=sha(ROOT/'panel.json'),result=record),read(RUN/f'prepare_case_{c.index}.json'))
    parameter_text=independent_parameter_text(contexts)
    assert (RUN/'parameters.txt').read_text()==parameter_text
    assert prep['parameters_sha256']==sha(RUN/'parameters.txt')
    assert rat(prep['seconds'])>=0
    assert prep['max_recorded_numeric_bits']==bitmax({k:v for k,v in prep.items() if k!='max_recorded_numeric_bits'})
    c=contexts[3];w=ident(c.n)+c.j;even=w.transpose()*c.g0*w
    assert c.g==c.g0+even and grid(even)%2==0 and w.det()!=0
    CACHE.update(panel=panel,preparation=prep,geometries=contexts,parameters_sha=prep['parameters_sha256'])
    return contexts


def schedule(contexts):
    return [(c,ri,fi,f'table_{index:04d}.bin') for index,(c,ri,fi) in enumerate(
        (c,ri,fi) for c in contexts for ri,co in enumerate(c.cosets) for fi in range(len(co['digits'][0])))]


def table_header(path,c,ri,fi,parameters_sha):
    co=c.cosets[ri];n,p=c.n,c.p;size=136+12*n
    with Path(path).open('rb') as stream:data=stream.read(size)
    assert len(data)==size and data[:8]==b'NNTBL001'
    words=struct.unpack_from('<10I',data,8)
    assert words==(1,c.index,ri,fi,n,p,3,n,co['digits'][0][fi]%(1<<32),0)
    cells,offers=struct.unpack_from('<QQ',data,48);assert 0<=offers<=20000000
    assert data[64:128].decode('ascii')==parameters_sha
    lengths=struct.unpack_from('<'+'I'*n,data,128);assert list(lengths)==list(map(len,co['digits']))
    offsets=struct.unpack_from('<'+'Q'*(n+1),data,128+4*n);expected=[0]
    for d in lengths:expected.append(expected[-1]+2*p*d)
    assert list(offsets)==expected and cells==expected[-1]
    assert Path(path).stat().st_size==size+12*cells
    charge('independent_header_bytes',size)
    return dict(header_bytes=size,cells=cells,offers=offers,offsets=expected,bytes=size+12*cells,payload_bytes=12*cells)


def load_context_records(contexts,backend):
    all_entries=schedule(contexts);done=backend['completed_contexts']
    assert isinstance(done,int) and 0<=done<=len(all_entries)==backend['expected_contexts']
    assert backend['parameters_sha256']==CACHE['parameters_sha'] and backend['status'] in ('COMPLETE','BUDGET','ERROR')
    if backend['status']=='COMPLETE':assert done==len(all_entries) and backend['frontier'] is None and backend['error'] is None
    records=[];entries=all_entries[:done];totals=dict(transition_offers=0,published_cells=0,published_payload_bytes=0,finite_cells=0,strict_updates=0,tie_updates=0)
    for i,(c,ri,fi,name) in enumerate(entries):
        guard();co=c.cosets[ri];rec=read(RUN/f'context_{i:04d}.json')
        eq(dict(index=i,case_index=c.index,coset_index=ri,representative=co['representative'],first_index=fi,first_digit=co['digits'][0][fi],table=name),
           {k:rec[k] for k in ('index','case_index','coset_index','representative','first_index','first_digit','table')})
        head=table_header(RUN/name,c,ri,fi,CACHE['parameters_sha'])
        for k,h in [('payload_bytes','payload_bytes'),('table_bytes','bytes'),('cells','cells'),('transition_offers','offers')]:assert rec[k]==head[h]
        assert 0<=rec['finite_cells']<=rec['cells'] and 0<=rec['strict_updates']<=rec['transition_offers'] and 0<=rec['tie_updates']<=rec['transition_offers']
        assert isinstance(rec['improves_incumbent'],bool)
        for k,v in [('transition_offers',rec['transition_offers']),('published_cells',rec['cells']),('published_payload_bytes',rec['payload_bytes']),
                    ('finite_cells',rec['finite_cells']),('strict_updates',rec['strict_updates']),('tie_updates',rec['tie_updates'])]:totals[k]+=v
        records.append(rec)
    assert totals['published_cells']<=2443336 and totals['published_payload_bytes']<=33554432
    assert totals['transition_offers']<=17103352
    CACHE.update(entries=entries,context_records=records,table_totals=totals,backend=backend)
    return entries,records,totals


def abort_group(reason):
    """Do not leave compiler descendants running while publishing an inventory."""
    try:atomic_write(RUN/'independent_abort.json',dict(status='ABORT',reason=reason,seconds=time.monotonic()-START))
    finally:
        os.killpg(os.getpgrp(),signal.SIGKILL)
    raise RuntimeError(reason)


def joined_process(arguments,label,timeout):
    assert timeout>0
    begun=time.monotonic();proc=None;record=dict(arguments=arguments,cap=timeout,timed_out=False,launch_or_wait_error=None,exit_code=None)
    try:
        with (RUN/(label+'.stdout')).open('xb') as out,(RUN/(label+'.stderr')).open('xb') as err:
            proc=subprocess.Popen(arguments,cwd=ROOT,stdout=out,stderr=err)
            record['pid']=proc.pid
            record['exit_code']=proc.wait(timeout=max(0.001,timeout-(time.monotonic()-begun)))
    except subprocess.TimeoutExpired:
        record['timed_out']=True;record['seconds']=time.monotonic()-begun
        atomic_write(RUN/(label+'_process.json'),record);abort_group(label+' timeout')
    except BaseException as exc:
        record['launch_or_wait_error']=repr(exc);record['seconds']=time.monotonic()-begun
        atomic_write(RUN/(label+'_process.json'),record);abort_group(label+' launch/wait failure')
    record['seconds']=time.monotonic()-begun
    for stream in ('stdout','stderr'):record[stream+'_sha256']=sha(RUN/(label+'.'+stream))
    atomic_write(RUN/(label+'_process.json'),record)
    return record


def compile_and_check(entries):
    jobs=RUN/'independent_jobs.txt';write_independent_jobs(entries,jobs,CACHE['parameters_sha'])
    compiler=CACHE['freeze']['compiler']['path'];assert compiler=='/usr/bin/clang++'
    compile_record=joined_process([compiler,'-v','-std=c++17','-O2',str(ROOT/'check_bellman.cpp'),'-o',str(RUN/'check_bellman')],
                                  'independent_compile',max(0.001,55-(time.monotonic()-START)))
    if compile_record['exit_code']!=0:abort_group('independent compilation failure')
    guard();remaining=max(0.001,55-(time.monotonic()-START))
    process=joined_process([str(RUN/'check_bellman'),str(jobs),str(RUN),str(RUN/'independent_bellman.json'),str(remaining)],
                           'independent_bellman',max(0.001,57-(time.monotonic()-START)))
    report=read(RUN/'independent_bellman.json')
    assert report['status'] in ('PASS','PARTIAL','FAIL')
    assert process['exit_code']==(1 if report['status']=='FAIL' else 0)
    assert report['status']!='FAIL',report['error']
    if report['status']=='PASS':assert len(report['contexts'])==len(entries) and report['error'] is None
    else:assert len(report['contexts'])<=len(entries)
    CACHE['native']=report
    return report


def verify_native_report(report,entries,records):
    work=report['counts'];done=report['contexts'];assert len(done)<=len(entries)
    totals=dict(cells=0,table_bytes=0,payload_bytes=0,header_bytes=0,finite_cells=0,initialization_checks=0,
                predecessor_attainments=0,terminal_checks=0,backtrack_cells=0,transition_checks=0)
    for i,result in enumerate(done):
        c,ri,fi,name=entries[i];co=c.cosets[ri];rec=records[i]
        eq(dict(id=i,case_index=c.index,representative_index=ri,first_index=fi,file=name),
           {k:result[k] for k in ('id','case_index','representative_index','first_index','file')})
        assert result['minimum']==rec['minimum'] and result['terminal_index']==rec['terminal_state']
        assert result['terminal_costs']==rec['terminal_costs'] and result['transition_checks']==rec['transition_offers']
        assert len(result['layer_finite_counts'])==c.n and result['layer_finite_counts'][0]==1
        assert sum(result['layer_finite_counts'])==rec['finite_cells']
        expectedwrap=[-2*co['numerators'][0][fi]*x for x in co['numerators'][-1]]
        assert result['wrap_terms']==expectedwrap
        if result['minimum'] is None:
            assert rec['path_states'] is None and rec['numerator_word'] is None
            assert result['path_indices']==result['numerators']==[]
        else:
            assert result['path_indices']==rec['path_states'] and result['numerators']==rec['numerator_word']
            c.original_word(result['numerators'],result['minimum'])
        for k,v in [('cells',rec['cells']),('table_bytes',rec['table_bytes']),('payload_bytes',rec['payload_bytes']),('header_bytes',136+12*c.n),
                    ('finite_cells',rec['finite_cells']),('initialization_checks',2*c.p*len(co['digits'][0])),
                    ('predecessor_attainments',rec['finite_cells']-1),('terminal_checks',len(co['digits'][-1])),
                    ('backtrack_cells',c.n if rec['minimum'] is not None else 0),('transition_checks',rec['transition_offers'])]:totals[k]+=v
    assert work['contexts']==len(done)
    for key,value in totals.items():
        if report['status']=='PASS':assert work[key]==value,(key,work[key],value)
        else:assert work[key]>=value
    assert work['cells']<=2443336 and work['payload_bytes']<=33554432 and work['transition_checks']<=20000000
    assert work['unreachable_cells']==work['cells']-work['finite_cells'] and 0<=work['tie_checks']<=work['transition_checks']
    CACHE['native_verified_count']=len(done)
    return totals


def verify_backend_and_readout(contexts,backend,readout,records):
    entries=CACHE['entries'];totals=CACHE['table_totals'];work=backend['work']
    for key,value in totals.items():
        if key in ('published_cells','published_payload_bytes','finite_cells') or backend['status']=='COMPLETE':assert work[key]==value
        else:assert work[key]>=value
    assert work['transition_offers']<=20000000 and work['published_payload_bytes']<=33554432
    assert 0<=work['strict_updates']<=work['transition_offers'] and 0<=work['tie_updates']<=work['transition_offers']
    assert rat(backend['seconds'])>=0 and len(backend['cases'])==4
    if backend['status']=='BUDGET':
        frontier=backend['frontier'];assert frontier['completed_contexts']==len(entries)
        assert frontier['work']==work and len(entries)<len(schedule(contexts))
        nextc,nextri,nextfi,_=schedule(contexts)[len(entries)]
        assert (frontier['case_index'],frontier['coset_index'],frontier['first_index'])==(nextc.index,nextri,nextfi)
    refs=[];per=[[] for _ in contexts]
    readwork=dict(verified_words=0,original_gram_terms=0,coordinate_matrix_terms=0,table_header_bytes=0,hashed_table_bytes=0)
    for i,(rec,(c,ri,fi,name)) in enumerate(zip(records,entries)):
        ref=dict(index=i,path=f'context_{i:04d}.json',sha256=sha(RUN/f'context_{i:04d}.json'),table=name,table_sha256=sha(RUN/name),table_bytes=(RUN/name).stat().st_size)
        readwork['table_header_bytes']+=136+12*c.n;readwork['hashed_table_bytes']+=ref['table_bytes']
        if rec['minimum'] is not None:
            nums=rec['numerator_word'];word=c.original_word(nums,rec['minimum']);energy=Q(rec['minimum'],c.p*c.p)
            ref.update(original_word=word,energy=energy,physical_numerators=nums)
            readwork['verified_words']+=1;readwork['original_gram_terms']+=c.n*c.n;readwork['coordinate_matrix_terms']+=2*c.n*c.n
        refs.append(ref);per[c.index].append((rec,ref))
    expected_cases=[]
    for c,pairs,summary in zip(contexts,per,backend['cases']):
        upper=c.upper;word=c.incumbent;physical=column(c.b*cols([word]),0);best=None;chosen=None
        for rec,ref in pairs:
            finite=rec['minimum'] is not None
            assert rec['improves_incumbent']==(finite and Q(rec['minimum'],c.p*c.p)<upper)
            if not finite:continue
            energy=Q(rec['minimum'],c.p*c.p)
            if energy<upper:upper=energy;word=ref['original_word'];physical=[Q(x,c.p) for x in ref['physical_numerators']]
            key=(rec['minimum'],rec['index'],rec['terminal_state'])
            if best is None or key<best:best=key;chosen=ref
        expected=sum(len(co['digits'][0]) for co in c.cosets);complete=len(pairs)==expected
        eq(dict(case_index=c.index,completed_contexts=len(pairs),expected_contexts=expected,minimum=None if best is None else best[0],
                context_index=None if best is None else best[1],terminal_state=None if best is None else best[2]),summary)
        if complete:
            assert chosen is not None and rat(chosen['energy'])<=c.upper
            upper=rat(chosen['energy']);word=chosen['original_word'];physical=[Q(x,c.p) for x in chosen['physical_numerators']]
            lower=upper;status='EXACT';minimum_context=chosen['index']
        else:lower=Q(7 if c.index==3 else 1);status='UNKNOWN';minimum_context=None
        assert lower<=upper and any(word) and all(isinstance(x,int) for x in word) and norm(c.g,word)==upper
        expected_cases.append(dict(index=c.index,id=CACHE['panel']['cases'][c.index]['id'],status=status,lower=lower,upper=upper,word=word,physical=physical,
                                   complete=complete,completed_contexts=len(pairs),expected_contexts=expected,minimum_context=minimum_context))
    CACHE['derived_cases']=expected_cases
    if readout is None:return expected_cases
    for field,path in [('panel_sha256',ROOT/'panel.json'),('preparation_sha256',RUN/'preparation.json'),('backend_sha256',RUN/'backend_result.json'),('parameters_sha256',RUN/'parameters.txt')]:assert readout[field]==sha(path)
    eq(refs,readout['contexts']);eq(expected_cases,readout['cases']);eq(readwork,readout['work'])
    assert readout['status']==('COMPLETE' if backend['status']=='COMPLETE' and all(x['complete'] for x in expected_cases) else 'PARTIAL')
    assert rat(readout['seconds'])>=0 and readout['max_recorded_numeric_bits']==bitmax({k:v for k,v in readout.items() if k!='max_recorded_numeric_bits'})
    for c in expected_cases:
        eq(dict(panel_sha256=sha(ROOT/'panel.json'),preparation_sha256=sha(RUN/'preparation.json'),backend_sha256=sha(RUN/'backend_result.json'),result=c),read(RUN/f"readout_case_{c['index']}.json"))
    return expected_cases


def reject(label,check):
    try:check()
    except AssertionError as exc:return dict(id=label,status='REJECTED',reason=str(exc) or 'exact assertion rejected')
    raise AssertionError('corruption accepted: '+label)


def check_acquired_syndrome(c,a):
    assert a==c.a,'syndrome differs from the prescribed first nonintegral dual row'
    assert any(a) and all(int(x)%c.p==0 for x in rows(matrix([a])*c.h)[0]),'syndrome does not cut out the full intersection'


def check_orbit_partition(c,orbits):
    assert sorted(x for orbit in orbits for x in orbit)==list(range(c.p)),'quotient orbit list is incomplete'
    assert orbits==c.orbits,'wrong deterministic quotient schedule'


def spot_cell(entry,layer,state):
    c,ri,fi,name=entry;co=c.cosets[ri];sizes=[2*c.p*len(d) for d in co['digits']]
    assert 0<=layer<c.n and 0<=state<sizes[layer]
    offset=136+12*c.n+12*(sum(sizes[:layer])+state)
    with (RUN/name).open('rb') as stream:stream.seek(offset);data=stream.read(12)
    assert len(data)==12;charge('corruption_extra_cell_reads');assert COUNTS['corruption_extra_cell_reads']<=64
    return struct.unpack('<qI',data)


def check_closure(cost,t0,tlast,saved):
    charge('corruption_extra_closure_checks');assert COUNTS['corruption_extra_closure_checks']<=64
    assert cost!=9223372036854775807 and saved==cost-2*t0*tlast,'wrong signed negacyclic terminal closure'


def check_nonzero_path(c,nums,energy,flag):
    assert flag==int(any(nums))==1,'zero path cannot carry the nonzero terminal flag'
    c.original_word(nums,energy)


def corruption_controls(contexts):
    out=[];c=contexts[1]
    check_acquired_syndrome(c,c.a);changed=c.a.copy();pos=next(i for i,x in enumerate(changed) if x)
    changed[pos]=(changed[pos]+1)%c.p;assert changed!=c.a
    out.append(reject('wrong_index5_syndrome',lambda:check_acquired_syndrome(c,changed)))
    c=contexts[2];check_orbit_partition(c,c.orbits);assert len(c.orbits)>1 and c.orbits[-1][0]!=0
    out.append(reject('omitted_index17_orbit',lambda:check_orbit_partition(c,c.orbits[:-1])))
    entries=CACHE['entries'];records=CACHE['context_records'];native_done=CACHE['native_verified_count']
    eligible=[i for i,(c,ri,fi,_) in enumerate(entries[:native_done]) if c.index==0 and c.cosets[ri]['digits'][0][fi]==3]
    if eligible:
        i=eligible[0];entry=entries[i];c,ri,fi,_=entry;co=c.cosets[ri]
        assert co['digits'][-1][-1]==3;state=(co['syndrome']*len(co['digits'][-1])+len(co['digits'][-1])-1)*2+1
        cost,_=spot_cell(entry,c.n-1,state);t0=co['numerators'][0][fi];tlast=co['numerators'][-1][-1]
        expected=records[i]['terminal_costs'][-1];check_closure(cost,t0,tlast,expected)
        assert expected>records[i]['minimum'],'the fixed wrap corruption must use a nonwinning terminal'
        bad=cost+2*t0*tlast;assert bad-expected==36
        out.append(reject('altered_nonwinning_terminal_wrap',lambda:check_closure(cost,t0,tlast,bad)))
    else:out.append(dict(id='altered_nonwinning_terminal_wrap',status='SKIPPED',reason='required complete context not independently certified'))
    zero=[i for i,(c,ri,fi,_) in enumerate(entries[:native_done]) if c.index==0 and c.cosets[ri]['digits'][0][fi]==0]
    if zero:
        entry=entries[zero[0]];c,ri,fi,_=entry;initial=fi*2
        cost,prev=spot_cell(entry,0,initial);assert cost==0 and prev==4294967295
        assert norm(c.g,[0]*c.n)==0
        out.append(reject('zero_accepted_as_minimum',lambda:check_nonzero_path(c,[0]*c.n,0,1)))
    else:out.append(dict(id='zero_accepted_as_minimum',status='SKIPPED',reason='required complete context not independently certified'))
    assert CACHE['native']['counts']['transition_checks']+COUNTS.get('corruption_extra_closure_checks',0)<=20000000
    return out


def certified_cases(contexts,declared):
    entries=CACHE['entries'][:CACHE['native_verified_count']];out=[]
    for c,result in zip(contexts,declared):
        record=copy.deepcopy(result);done=sum(entry[0].index==c.index for entry in entries)
        if done!=record['expected_contexts']:
            record['status']='UNKNOWN';record['lower']=Q(7 if c.index==3 else 1);record['complete']=False;record['minimum_context']=None
        record['independently_certified_contexts']=done;out.append(record)
    return out


def verify_freeze():
    freeze=read(ROOT/'freeze.json');assert freeze['status']=='SEALED';seen=set()
    for item in freeze['files']:
        name=item['path'];assert name not in seen;seen.add(name);path=ROOT/name
        assert path.is_file() and path.stat().st_size==item['bytes'] and sha(path)==item['sha256']
        charge('frozen_files_checked')
    assert {'check_independent.py','check_bellman.cpp','producer.cpp','panel.json','PROTOCOL.md','SOURCE_SCHEMA.md','/usr/bin/clang++'}<=seen
    assert set('../'+s for s in OLD_BINDINGS)<=seen
    current={str((ROOT/item['path']).resolve()):item['sha256'] for item in freeze['files']}
    for folder in ('sparse-factor-unary-theta','unary-trace-square-acquisition','unary-trace-square-powers','unary-index-four-orbit-products'):
        parent=ROOT.parent/folder;old=read(parent/'freeze.json')
        historical=old['hashes'].items() if 'hashes' in old else ((item['path'],item['sha256']) for item in old['files'])
        for name,digest in historical:
            assert current[str((parent/name).resolve())]==digest
            charge('historical_manifest_bindings')
    compiler=freeze['compiler'];assert compiler['path']=='/usr/bin/clang++'
    assert compiler['resolved_path']==str(Path(compiler['path']).resolve()) and compiler['sha256']==sha(compiler['path'])
    eq(dict(seal=10,prepare=10,compile=15,producer=30,readout=5,checker=60,outer=130),freeze['caps'])
    assert 0<=freeze['constructor_seconds']<=freeze['constructor_and_prepublication_seconds']
    seal=read(ROOT/'seal_process.json');assert seal['status']=='PASS' and seal['freeze_sha256']==sha(ROOT/'freeze.json')
    assert seal['exit_code']==0 and not seal['timed_out'] and seal['launch_or_wait_error'] is None and seal['cap_seconds']==10
    for stream in ('stdout','stderr'):assert sha(ROOT/seal[stream])==seal[stream+'_sha256']
    source=read(RUN/'source_verification.json');assert source['status']=='PASS' and source['verified_files']==len(seen)
    assert source['freeze_sha256']==sha(ROOT/'freeze.json') and source['panel_sha256']==sha(ROOT/'panel.json')
    assert source['seal_process_sha256']==sha(ROOT/'seal_process.json')
    CACHE['freeze']=freeze;return freeze


def verify_initial_inventory():
    inv=read(RUN/'initial_inventory.json')
    excluded={'initial_inventory.json','active_process.json','active_transfer.json','checker_stdout.log','checker_stderr.log',
              'checker_process.json','independent_results.json','final_inventory.json','outer_process.json','completion.json','panel_stdout.log','panel_stderr.log'}
    assert inv['excluded']==sorted(excluded);seen=set()
    for item in inv['files']:
        name=item['path'];assert name not in seen and name not in excluded;seen.add(name)
        path=RUN/name;assert path.is_file() and path.stat().st_size==item['bytes'] and sha(path)==item['sha256']
        charge('initial_inventory_files');charge('initial_inventory_bytes',item['bytes'])
    actual={str(p.relative_to(RUN)) for p in RUN.rglob('*') if p.is_file() and str(p.relative_to(RUN)) not in excluded}
    assert seen==actual,(sorted(seen-actual),sorted(actual-seen))
    CACHE['initial_inventory']=inv


def verify_stage_processes(saved,backend):
    expected=[('prepare',[sys.executable,'-B',str(ROOT/'stage_worker.py'),'prepare'],10,0),
              ('compile',['/usr/bin/clang++','-v','-std=c++17','-O2',str(ROOT/'producer.cpp'),'-o',str(RUN/'producer')],15,0),
              ('producer',[str(RUN/'producer'),str(RUN/'parameters.txt'),str(RUN),sha(RUN/'parameters.txt')],30,0 if backend['status']=='COMPLETE' else 3),
              ('readout',[sys.executable,'-B',str(ROOT/'stage_worker.py'),'readout'],5,0)]
    assert len(saved['processes'])==4
    for (stage,args,cap,code),record in zip(expected,saved['processes']):
        eq(record,read(RUN/(stage+'_process.json')))
        assert record['stage']==stage and record['arguments']==args and record['cap_seconds']==cap
        assert record['status']=='PASS' and record['exit_code']==code and not record['timed_out'] and record['launch_or_wait_error'] is None
        assert record['joined'] and record['logs_closed'] and record['seconds']>=0
        for stream in ('stdout','stderr'):
            assert record[stream]==stage+'_'+stream+'.log' and sha(RUN/record[stream])==record[stream+'_sha256']
    binary=read(RUN/'producer_binary.json')
    eq(dict(path='producer',sha256=sha(RUN/'producer'),source_sha256=sha(ROOT/'producer.cpp'),process_sha256=sha(RUN/'compile_process.json')),binary)


def verify_aggregate(saved,backend,readout,panel):
    assert saved['status'] in ('COMPLETE','PARTIAL')
    for field,path in [('panel_sha256',ROOT/'panel.json'),('preparation_sha256',RUN/'preparation.json'),('backend_sha256',RUN/'backend_result.json'),('readout_sha256',RUN/'readout.json')]:assert saved[field]==sha(path)
    assert saved['case_statuses']==readout['cases'] and saved['inherited_records']==panel['inherited_records']
    assert saved['status']==('COMPLETE' if readout['status']=='COMPLETE' and backend['status']=='COMPLETE' else 'PARTIAL')
    assert saved['seconds']>=0;verify_stage_processes(saved,backend)
    expected={f'context_{i:04d}.json' for i in range(backend['completed_contexts'])}
    assert {p.name for p in RUN.glob('context_*.json')}==expected
    return saved['status']


def main():
    report=dict(status='PARTIAL',cases=[],controls=[],corruptions=[],scope='Original rational geometry plus complete Bellman certificate traversal; no second optimizer.',
                results_sha256=None,panel_sha256=None,freeze_sha256=None)
    CACHE['native_verified_count']=0
    try:
        guard();verify_freeze();panel=verify_panel();verify_initial_inventory()
        report.update(panel_sha256=sha(ROOT/'panel.json'),freeze_sha256=sha(ROOT/'freeze.json'))
        contexts=verify_preparation(panel)
        backend=read(RUN/'backend_result.json');readout=read(RUN/'readout.json');saved=read(RUN/'results.json')
        report['results_sha256']=sha(RUN/'results.json')
        entries,records,_=load_context_records(contexts,backend);verify_aggregate(saved,backend,readout,panel)
        declared=verify_backend_and_readout(contexts,backend,readout,records)
        report['cases']=certified_cases(contexts,declared)
        for c in contexts[:3]:
            guard();reference=reference_box(c);report['controls'].append(dict(index=c.index,**reference))
            if declared[c.index]['complete']:assert rat(declared[c.index]['upper'])==rat(reference['minimum'])
        guard();native=compile_and_check(entries);verify_native_report(native,entries,records)
        report['cases']=certified_cases(contexts,declared);report['corruptions']=corruption_controls(contexts)
        report['native_counts']=native['counts'];report['native_status']=native['status']
        report['producer_work_instrumentation']=backend['work']
        report['table_schedule_complete']=backend['status']=='COMPLETE' and len(entries)==len(schedule(contexts))
        report['status']='PASS' if (saved['status']=='COMPLETE' and native['status']=='PASS' and report['table_schedule_complete']
            and all(c['status']=='EXACT' for c in report['cases']) and all(c['status']=='REJECTED' for c in report['corruptions'])) else 'PARTIAL'
        report['inherited_records']=panel['inherited_records']
    except TimeoutError as exc:
        report.update(status='PARTIAL',error=repr(exc))
    except BaseException as exc:
        report.update(status='FAIL',error=repr(exc),traceback=traceback.format_exc())
    report['counts']=COUNTS;report['seconds']=time.monotonic()-START
    report['unpublished_files']=[str(p.relative_to(RUN)) for p in sorted(RUN.rglob('*')) if p.is_file() and (p.name.endswith('.tmp') or '.tmp_' in p.name)]
    atomic_write(RUN/'independent_results.json',report)
    print(json.dumps(enc(dict(status=report['status'],cases=report['cases'],counts=COUNTS,seconds=report['seconds']))))
    return 0 if report['status']=='PASS' else 3 if report['status']=='PARTIAL' else 2


if __name__=='__main__':raise SystemExit(main())
