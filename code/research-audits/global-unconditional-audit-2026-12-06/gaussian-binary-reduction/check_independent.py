"""Independent exact replay. No constructor or solver imports."""
from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt, lcm
from pathlib import Path
import json
import sys
import time
from flint import fmpq, fmpq_mat

if hasattr(sys,'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

HERE = Path(__file__).resolve().parent
J = [[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]

def require(ok, message):
    if not ok: raise AssertionError(message)
def frac(x): return F(str(x))
def matrix(rows):
    return fmpq_mat([[fmpq(frac(x).numerator,frac(x).denominator) for x in r] for r in rows])
def identity(n=4): return matrix([[int(i==j) for j in range(n)] for i in range(n)])
def scalar(x): return F(int(x.p),int(x.q))
def integral(a): return all(a[i,j].q==1 for i in range(a.nrows()) for j in range(a.ncols()))
def vec(a): return matrix([[x] for x in a])
def entries(a): return [[scalar(a[i,j]) for j in range(a.ncols())] for i in range(a.nrows())]
def column(a,j): return [scalar(a[i,j]) for i in range(a.nrows())]
def from_columns(cols): return matrix(list(map(list,zip(*cols))))
def pair(a):
    require(len(a)==2,"Gaussian pair length")
    return (frac(a[0]),frac(a[1]))
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def neg(a): return (-a[0],-a[1])
def conj(a): return (a[0],-a[1])
def norm(a): return a[0]**2+a[1]**2
def gaussian(a): return all(x.denominator==1 for x in a)
def hermitian(h): return (frac(h[0]),frac(h[1]),pair(h[2]))
def real_h(h):
    a,b,(r,s)=hermitian(h)
    return matrix([[a,0,r,-s],[0,a,s,r],[r,s,b,0],[-s,r,0,b]])
def complex_transform(u):
    rows=[[F(0)]*4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            a,b=pair(u[i][j]);require(gaussian((a,b)),"nonintegral Gaussian transform")
            rows[2*i][2*j]=a;rows[2*i][2*j+1]=-b
            rows[2*i+1][2*j]=b;rows[2*i+1][2*j+1]=a
    return matrix(rows)
def energy(g,v): return scalar((vec(v).transpose()*g*vec(v))[0,0])
def positive(g):
    require(g==g.transpose(),"nonsymmetric Gram")
    for k in range(1,5):
        minor=matrix([[g[i,j] for j in range(k)] for i in range(k)])
        require(minor.det()>0,"nonpositive Gram")
def original(case):
    if case['kind']=='hermitian':
        g=real_h([case['a'],case['b'],case['c']]);j=matrix(J)
    else:
        require(case['kind']=='marked',"unknown input kind")
        g,j=matrix(case['G']),matrix(case['J'])
    require(g.nrows()==g.ncols()==j.nrows()==j.ncols()==4,"input dimensions")
    positive(g);require(integral(j),"nonintegral marking")
    require(j*j==-identity() and j.transpose()*g*j==g,"invalid marking")
    return g,j
def nearest_choices(t):
    a=t.numerator//t.denominator
    return [a] if t-a<F(1,2) else [a+1] if t-a>F(1,2) else [a,a+1]
def fq(x): return fmpq(x.numerator,x.denominator)
def c_action(j,c,v): return (identity()*fq(c[0])+j*fq(c[1]))*v
def flat_pair(z): return [*pair(z[0]),*pair(z[1])]

def check_provenance(case,g,j):
    p=case.get('provenance',{})
    if 'source_hermitian' in p:
        t=matrix(p['transport']);require(integral(t) and abs(t.det())==1,"provenance transport")
        require(t.transpose()*real_h(p['source_hermitian'])*t==g,"provenance Gram")
        require(t.inv()*matrix(J)*t==j,"provenance marking")
    if 'graph_h' in p:
        a,b=p['graph_h'];q=p['graph_modulus']
        require(g==real_h([1+a*a+b*b,q*q,[q*a,-q*b]]),"graph provenance")

def check_euclid(steps,a,b):
    for step in steps:
        require(pair(step['a'])==a and pair(step['b'])==b and norm(b)>0,"Euclidean state")
        q,r=pair(step['q']),pair(step['remainder'])
        require(gaussian(q) and add(mul(q,b),r)==a,"Euclidean identity")
        require(2*norm(r)<=norm(b),"Euclidean descent")
        a,b=b,r
    require(b==(0,0) and norm(a)>0,"unfinished Euclidean chain")
    return a

def check_recovery(case,out,g,j,counts):
    rec=out['recovery'];b=matrix(rec['basis'])
    if case['kind']=='hermitian':
        require(rec['kind']=='already_gaussian' and b==identity(),"supplied Gaussian basis")
    else:
        k=rec['chart_partner_index'];require(k in (1,2,3),"chart index")
        e=identity()
        c=from_columns([column(e,0),column(j,0),column(e,k),column(j,k)])
        require(matrix(rec['rational_chart'])==c and c.det()!=0,"rational chart")
        for before in range(1,k):
            earlier=from_columns([column(e,0),column(j,0),column(e,before),column(j,before)])
            require(earlier.det()==0,"skipped first chart")
        counts['chart_trials']=k
        inv=c.inv();d=lcm(*(scalar(inv[i,h]).denominator for i in range(4) for h in range(4)))
        require(frac(rec['denominator'])==d,"chart denominator")
        w=identity();coords=inv*d
        for op in rec['operations']:
            p,t=op['p'],op['k'];require(0<=p<4 and 0<=t<4 and p!=t,"column indices")
            if op['kind']=='swap':
                for mat in (w,coords):
                    for i in range(4):mat[i,p],mat[i,t]=mat[i,t],mat[i,p]
                counts['module_column_swaps']=counts.get('module_column_swaps',0)+1
            else:
                require(op['kind']=='combine' and op['row'] in (0,1),"column operation")
                r=2*op['row']
                a=(scalar(coords[r,p]),scalar(coords[r+1,p]));bb=(scalar(coords[r,t]),scalar(coords[r+1,t]))
                h=check_euclid(op['euclidean_steps'],a,bb)
                require(pair(op['gcd'])==h,"gcd output")
                u,v,s,tau=map(pair,op['coefficients'])
                require(all(gaussian(z) for z in (u,v,s,tau)),"column coefficient integrality")
                require([pair(z) for z in op['bezout']]==[u,v],"Bezout coefficients")
                require(add(mul(u,a),mul(v,bb))==h,"Bezout identity")
                require(mul(s,h)==neg(bb) and mul(tau,h)==a,"quotient coefficients")
                require(add(mul(u,tau),neg(mul(v,s)))==(1,0),"column determinant")
                wp,wt=vec(column(w,p)),vec(column(w,t))
                np=c_action(j,u,wp)+c_action(j,v,wt)
                nt=c_action(j,s,wp)+c_action(j,tau,wt)
                for i in range(4):w[i,p],w[i,t]=np[i,0],nt[i,0]
                coords=inv*w*d
                counts['module_column_combinations']=counts.get('module_column_combinations',0)+1
                counts['gaussian_divisions']=counts.get('gaussian_divisions',0)+len(op['euclidean_steps'])
            require(integral(w) and integral(coords) and coords==inv*w*d,"module transport")
        for t in (2,3):require(column(w,t)==[0]*4,"nonzero eliminated column")
        reported=rec['final_scaled_columns'];require(len(reported)==4,"scaled columns length")
        for t in range(4):require(flat_pair(reported[t])==column(coords,t),"scaled column mismatch")
        require(rec['eliminated_original_columns']==[[0]*4,[0]*4],"eliminated witness record")
        u,v=vec(column(w,0)),vec(column(w,1))
        expected=from_columns([column(u,0),column(j*u,0),column(v,0),column(j*v,0)])
        require(b==expected and frac(rec['basis_determinant'])==scalar(b.det()),"acquired basis")
    require(integral(b) and abs(b.det())==1 and j*b==b*matrix(J),"Gaussian basis invariants")
    require(b.transpose()*g*b==real_h(rec['hermitian']),"recovered Hermitian metric")
    require(hermitian(rec['hermitian'])==hermitian(out['initial_hermitian']),"initial Hermitian binding")
    return b

def check_reduction(out,g0,counts):
    red=out['reduction'];cur=g0;transport=identity();swaps=0
    for step in red['steps']:
        require(real_h(step['before'])==cur,"reduction before")
        a,b,c=hermitian(step['before']);q=pair(step['quotient']);require(gaussian(q),"size quotient")
        e=complex_transform([[(1,0),neg(q)],[(0,0),(1,0)]])
        after=e.transpose()*cur*e
        require(after==real_h(step['after_size']),"size reduction identity")
        aa,bb,cc=hermitian(step['after_size'])
        require(aa==a and bb<=b and abs(cc[0])<=a/2 and abs(cc[1])<=a/2,"size reduction bounds")
        transport=transport*e
        swap=bb<F(3,4)*a;require(step['swap'] is swap,"swap condition")
        if swap:
            perm=complex_transform([[(0,0),(1,0)],[(1,0),(0,0)]])
            after=perm.transpose()*after*perm;transport=transport*perm;swaps+=1
        require(after==real_h(step['after']),"swap metric")
        cur=after
    require(red['steps'] and not red['steps'][-1]['swap'],"unfinished reduction")
    require(complex_transform(red['transform'])==transport and abs(transport.det())==1,"reduction transform")
    require(transport.transpose()*g0*transport==cur==real_h(red['reduced_hermitian']),"final metric transport")
    a0,b0,c0=hermitian(out['initial_hermitian'])
    den=lcm(a0.denominator,b0.denominator,c0[0].denominator,c0[1].denominator)
    bound=4*(den*a0).numerator.bit_length()+1
    require(red['common_denominator']==den and red['swap_count']==swaps and red['swap_bound']==bound and swaps<=bound,"swap bound")
    counts['reduction_iterations']=len(red['steps'])
    if swaps:counts['hermitian_swaps']=swaps
    return cur,transport

def check_result(case,out):
    require(out['input']==case and out['id']==case['id'],"frozen input binding")
    public={k:v for k,v in case.items() if k in ('id','kind','a','b','c','G','J','work_limit')}
    require(out['solver_input']==public,"public optimizer payload")
    try:g,j=original(case)
    except (AssertionError,ValueError,ZeroDivisionError):
        require(out['status']=='rejected',"invalid input accepted")
        return dict(id=case['id'],status='PASS',rejection_checked=True)
    require(out['status'] in ('complete','incomplete'),"valid input rejected")
    check_provenance(case,g,j)
    require(matrix(out['original_gram'])==g and matrix(out['original_marking'])==j,"original input geometry")
    initial=min(scalar(g[i,i]) for i in range(4))
    require(frac(out['initial_energy'])==initial,"initial incumbent")
    witness=list(map(frac,out['witness']));require(len(witness)==4 and any(witness) and all(x.denominator==1 for x in witness),"invalid original witness")
    best=frac(out['minimum']);require(energy(g,witness)==best<=initial,"witness energy")
    work=out['work'];require(work['total_charged']==sum(work['counts'].values()),"work total")
    if out['status']=='incomplete':
        require('certificate' not in out and work['total_charged']>case.get('work_limit',200000),"invalid incomplete claim")
        return dict(id=case['id'],status='PASS',incomplete_incumbent_checked=True,energy=str(best))
    counts={'validated_inputs':1}
    b=check_recovery(case,out,g,j,counts)
    reduced,t=check_reduction(out,b.transpose()*g*b,counts)
    a,bb,c=hermitian(out['reduction']['reduced_hermitian']);cert=out['certificate']
    d=bb-norm(c)/a
    require(d>=a/4 and frac(cert['a'])==a and frac(cert['schur'])==d and frac(cert['schur_floor'])==a/4,"Schur certificate")
    require(pair(cert['c_over_a'])==(c[0]/a,c[1]/a) and cert['closed_second_norm_bound']==4,"completion bound")
    expected=[]
    for re,im in product(range(-2,3),repeat=2):
        z2=(F(re),F(im))
        if norm(z2)>4:continue
        if z2==(0,0):choices=[(1,0),(-1,0),(0,1),(0,-1)]
        else:
            target=neg(mul((c[0]/a,c[1]/a),z2))
            choices=list(product(nearest_choices(target[0]),nearest_choices(target[1])))
        for z1 in choices:
            z=[*z1,*z2];expected.append((z,energy(reduced,z)))
    require(len(expected)<=52 and len(cert['candidates'])==len(expected),"completion coverage length")
    for row,(z,e) in zip(cert['candidates'],expected):
        require(flat_pair(row['z'])==z and frac(row['energy'])==e,"completion coverage or energy")
    require(best==min(e for z,e in expected),"wrong complete minimum")
    rw=flat_pair(out['reduced_witness'])
    require(any(rw==z and e==best for z,e in expected),"unlisted reduced witness")
    require(b*t*vec(rw)==vec(witness),"original witness transport")
    counts['completion_candidates']=len(expected)
    require(work['counts']==counts,"independent work counts")
    require(work['total_charged']<=case.get('work_limit',200000),"complete case exceeds work cap")
    return dict(id=case['id'],status='PASS',energy=str(best),candidates_checked=len(expected),
                norm_four_second_values=len({tuple(z[2:]) for z,e in expected if z[2]**2+z[3]**2==4}),
                reduction_steps_checked=len(out['reduction']['steps']),work_counts_checked=True,
                module_operations_checked=len(out['recovery'].get('operations',[])))

def small_box(case,out):
    g,j=original(case);upper=min(scalar(g[i,i]) for i in range(4));inv=g.inv()
    bounds=[]
    for i in range(4):
        r=upper*scalar(inv[i,i]);bounds.append(isqrt(r.numerator//r.denominator))
    volume=1
    for b in bounds:volume*=2*b+1
    require(volume<=100000,"independent reference unexpectedly large")
    coeff=entries(g);best=None;ties=0
    for z in product(*(range(-b,b+1) for b in bounds)):
        if not any(z):continue
        e=sum(coeff[i][j]*z[i]*z[j] for i in range(4) for j in range(4))
        if best is None or e<best:best,ties=e,1
        elif e==best:ties+=1
    require(best==frac(out['minimum']),"independent box minimum")
    return dict(id=case['id'],bounds=bounds,box_points=volume,minimum=str(best),signed_minimum_count=ties,status='PASS')

def corruption_checks(cases,results):
    lookup={c['id']:(c,r) for c,r in zip(cases,results)};changes=[]
    case,good=lookup['identity'];bad=deepcopy(good)
    bad['reduction']['transform'][0][0][0]='2';changes.append(('transform',case,bad))
    case,good=lookup['closed_boundary_ties'];bad=deepcopy(good)
    rows=bad['certificate']['candidates'];index=next(i for i,r in enumerate(rows) if norm(pair(r['z'][1]))==4)
    del rows[index];changes.append(('closed_boundary_omission',case,bad))
    bad=deepcopy(good);rows=bad['certificate']['candidates'];index=next(i for i,r in enumerate(rows) if norm(pair(r['z'][1]))==1)
    del rows[index];changes.append(('nearest_tie_omission',case,bad))
    case,good=lookup['graph_1_plus_4i_q16'];bad=deepcopy(good);bad['witness']=[0]*4
    changes.append(('witness',case,bad));records=[]
    for label,case,bad in changes:
        try:check_result(case,bad)
        except AssertionError as error:records.append(dict(name=label,rejected=True,reason=str(error)))
        else:raise AssertionError('corruption accepted: '+label)
    return records

def main():
    started=time.perf_counter();target=HERE/'independent_results.json'
    require(not target.exists(),"independent output already exists")
    panel_path=HERE/'panel.json';result_path=HERE/'results.json'
    cases=json.loads(panel_path.read_text())['cases'];results=json.loads(result_path.read_text())
    require(len(cases)==len(results)==15,"frozen panel length")
    checked=[];references=[]
    for case,out in zip(cases,results):
        require(out['status']==case['expected_status'],"unexpected frozen outcome")
        checked.append(check_result(case,out))
        if case.get('independent_box'):references.append(small_box(case,out))
    corruption=corruption_checks(cases,results)
    payload=dict(status='PASS',imports_solver=False,cases=checked,small_box_checks=references,
                 corruption_checks=corruption,panel_sha256=sha256(panel_path.read_bytes()).hexdigest(),
                 artifact_sha256=sha256(result_path.read_bytes()).hexdigest(),
                 checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),seconds=time.perf_counter()-started)
    with target.open('x') as f:json.dump(payload,f,indent=2,sort_keys=True);f.write('\n')
    print(json.dumps(dict(status='PASS',cases=len(checked),references=len(references),corruptions=len(corruption))))

if __name__=='__main__':main()
