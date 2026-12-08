"""Independent exact replay; never imports the Gaussian constructor."""
from copy import deepcopy
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
import hashlib
import json
import time


def need(condition, message):
    if not condition:
        raise ValueError(message)


def gauss(value):
    need(isinstance(value, (list, tuple)) and len(value) == 2
         and all(type(v) is int for v in value), "invalid Gaussian integer")
    return tuple(value)


def gm(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def gs(a, b):
    return (a[0]-b[0], a[1]-b[1])


def gn(a):
    return a[0]**2+a[1]**2


def pa(*parts):
    out = {}
    for p in parts:
        for a, c in p.items(): out[a] = out.get(a, 0)+c
    return {a:c for a,c in out.items() if c}


def pc(p, c):
    return {a:v*c for a,v in p.items() if v*c}


def pm(p, q):
    out = {}
    for a,c in p.items():
        for b,d in q.items():
            z = tuple(x+y for x,y in zip(a,b))
            out[z] = out.get(z,0)+c*d
    return {a:c for a,c in out.items() if c}


def pd(p, divisor):
    need(all(c%divisor == 0 for c in p.values()), "nonintegral polynomial quotient")
    return {a:c//divisor for a,c in p.items()}


def decode(rows):
    need(isinstance(rows,list), "invalid polynomial encoding")
    out = {}
    for row in rows:
        a,c = row['powers'],row['coefficient']
        need(len(a)==4 and all(type(v) is int and v>=0 for v in a)
             and type(c) is int and c!=0, "bad polynomial term")
        a=tuple(a)
        need(a not in out, "repeated polynomial term")
        out[a]=c
    return out


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def transpose(a):
    return list(map(list,zip(*a)))


def check_setup(setup,h,Q):
    variables=[{tuple(int(i==j) for i in range(4)):1} for j in range(4)]
    x0,x1,k0,k1=variables
    y0=pa(pc(x0,h[0]),pc(x1,-h[1]),pc(k0,Q))
    y1=pa(pc(x0,h[1]),pc(x1,h[0]),pc(k1,Q))
    S=pa(pm(x0,x0),pm(x1,x1));T=pa(pm(y0,y0),pm(y1,y1))
    R=pa(pm(y0,x0),pm(y1,x1));I=pa(pm(y1,x0),pc(pm(y0,x1),-1))
    L=pd(pa(T,pc(S,-gn(h))),2*Q)
    U=pd(pa(R,pc(S,-h[0])),Q);V=pd(pa(I,pc(S,-h[1])),Q)
    expected=dict(zip(('x0','x1','k0','k1'),variables))
    expected.update(y0=y0,y1=y1,S=S,T=T,R=R,I=I,L=L,U=U,V=V)
    need(set(setup['polynomials'])==set(expected),"wrong polynomial names")
    for name,p in expected.items():
        need(decode(setup['polynomials'][name])==p,"wrong defining polynomial "+name)
    residuals={
      'norm_congruence':pa(T,pc(S,-gn(h)),pc(L,-2*Q)),
      'real_congruence':pa(R,pc(S,-h[0]),pc(U,-Q)),
      'imag_congruence':pa(I,pc(S,-h[1]),pc(V,-Q)),
      'rank_one':pa(pm(S,T),pc(pm(R,R),-1),pc(pm(I,I),-1)),
      'line_real':pa(pm(S,y0),pc(pm(R,x0),-1),pm(I,x1)),
      'line_imag':pa(pm(S,y1),pc(pm(R,x1),-1),pc(pm(I,x0),-1))}
    need(set(setup['identity_residuals'])==set(residuals),"wrong identity names")
    for name,p in residuals.items():
        need(not p and not decode(setup['identity_residuals'][name]),"failed polynomial identity")
    basis=[[1,0,0,0],[0,1,0,0],[h[0],-h[1],Q,0],[h[1],h[0],0,Q]]
    gram=mm(transpose(basis),basis)
    marking=[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]
    need(setup['basis']==basis and setup['gram']==gram and setup['marking']==marking,
         "wrong basis, Gram or marking")
    need(mm(marking,marking)==[[-int(i==j) for j in range(4)] for i in range(4)],"marking square")
    need(mm(mm(transpose(marking),gram),marking)==gram,"marking isometry")
    need(mm(basis,marking)==mm(marking,basis),"physical marking transport")
    content=0
    for i in range(4):
        content=gcd(content,gram[i][i])
        for j in range(i): content=gcd(content,2*gram[i][j])
    minor_gcd=0;count=0
    for rows in combinations(range(4),2):
        for cols in combinations(range(4),2):
            minor=gram[rows[0]][cols[0]]*gram[rows[1]][cols[1]]-gram[rows[0]][cols[1]]*gram[rows[1]][cols[0]]
            minor_gcd=gcd(minor_gcd,abs(minor));count+=1
    delta=isqrt(minor_gcd)
    need(delta*delta==minor_gcd,"unpaired Smith divisor")
    return gram,{'polynomial_identities':len(residuals),'energy_content':content,
                 'two_by_two_minors_checked':count,'smith_product_first_two':minor_gcd,
                 'pfaffian_divisor':delta}


def check_bezout(cert,d,m):
    need(gauss(cert['d'])==d and gauss(cert['m'])==m,"wrong gcd inputs")
    c,u,v=map(gauss,(cert['c'],cert['u'],cert['v']))
    du,mu=gauss(cert['d_over_c']),gauss(cert['m_over_c'])
    need(c!=(0,0) and gm(c,du)==d and gm(c,mu)==m,"gcd divisibility failed")
    ud,vm=gm(u,d),gm(v,m)
    need((ud[0]+vm[0],ud[1]+vm[1])==c,"Bezout identity failed")
    a,b=d,m
    for step in cert['steps']:
        need(gauss(step['a'])==a and gauss(step['b'])==b and b!=(0,0),"wrong Euclidean chain")
        quotient,remainder=gauss(step['quotient']),gauss(step['remainder'])
        need(gs(a,gm(quotient,b))==remainder,"wrong Gaussian remainder")
        need(2*gn(remainder)<=gn(b),"nondecreasing Gaussian division")
        a,b=b,remainder
    need(b==(0,0) and a==c,"unfinished Gaussian gcd")
    return mu,du,len(cert['steps'])


def check_witness(w,h,Q,B,gram,expected):
    x,y,k=map(gauss,(w['x'],w['y'],w['k']))
    need((x,y)==expected,"witness differs from certified construction")
    need(gs(y,gm(h,x))==gm((Q,0),k),"witness violates graph")
    coordinates=list(x+k)
    need(w['coordinates']==coordinates,"wrong original-basis coordinates")
    e=gn(x)+gn(y)
    need(0<e<=B and w['energy']==e,"invalid witness energy")
    need(sum(coordinates[i]*gram[i][j]*coordinates[j] for i in range(4) for j in range(4))==e,
         "original Gram witness mismatch")
    return e


def check_result(result):
    case=result['input'];h=gauss(case['h']);Q=case['Q'];B=case['cap']
    if not(type(Q) is int and Q>0 and Q%2==0 and type(B) is int and B>=0):
        need(result['status']=='invalid' and not result['complete_exclusion'],"invalid input accepted")
        need(all(result['work'].get(key,0)==0 for key in
                 ('energy_context_attempts','correlation_pair_attempts','gaussian_divisions')),
             'invalid-input work counters')
        return {'status':'PASS','input_rejection_checked':True}
    need(result['status'] in ('excluded','witness'),"unexpected incomplete or invalid frozen case")
    proof=result['proof'];gram,metrics=check_setup(proof['setup'],h,Q)
    pairs=[(S,T) for S in range(B+1) for T in range(B-S+1) if S+T]
    rows=proof['energy_contexts']
    need(len(rows)<=len(pairs),"too many energy contexts")
    found=None;correlations=0;bezout_count=0;divisions=0
    for pos,row in enumerate(rows):
        S,T=pairs[pos]
        need((row['S'],row['T'])==(S,T),"incomplete or reordered energy coverage")
        residue=(T-gn(h)*S)%(2*Q)
        if residue:
            need(row['status']=='norm_congruence_reject' and row['residue']==residue,
                 "wrong norm-congruence rejection")
            continue
        if S==0:
            if T<Q*Q:
                need(row['status']=='axis_bound_reject',"wrong axis exclusion")
            else:
                need(row['status']=='axis_witness',"missed axis witness")
                found=((0,0),(Q,0))
            if found is not None:
                need(pos==len(rows)-1,"continued after witness")
                break
            continue
        radius=isqrt(S*T)
        real=[r for r in range(-radius,radius+1) if (r-h[0]*S)%Q==0]
        imag=[i for i in range(-radius,radius+1) if (i-h[1]*S)%Q==0]
        need(row['radius']==radius and row['real_levels']==real and row['imag_levels']==imag,
             "incomplete correlation interval")
        leaves=row['correlations'];levels=list(product(real,imag))
        if not levels:
            need(row['status']=='empty_correlation_interval' and not leaves,"wrong empty interval")
            continue
        need(len(leaves)<=len(levels),"too many correlation leaves")
        for index,leaf in enumerate(leaves):
            R,I=levels[index];correlations+=1
            need((leaf['R'],leaf['I'])==(R,I),"incomplete or reordered correlation coverage")
            if R*R+I*I!=S*T:
                need(leaf['status']=='rank_identity_reject',"wrong rank-one rejection")
                continue
            r=(R,I);d=gs(r,gm((S,0),h));m=(S*Q,0)
            g,k,steps=check_bezout(leaf['bezout'],d,m)
            bezout_count+=1;divisions+=steps;Ng=gn(g)
            need(gauss(leaf['generator'])==g and leaf['generator_norm']==Ng,"wrong line generator")
            if Ng>S:
                need(leaf['status']=='generator_norm_reject',"wrong generator-norm rejection")
                continue
            need(leaf['status']=='witness' and row['status']=='witness',"missed generated witness")
            numerator=gm(r,g)
            need(all(v%S==0 for v in numerator),"constructed second coordinate nonintegral")
            y=tuple(v//S for v in numerator)
            need(gs(y,gm(h,g))==gm((Q,0),k),"gcd did not imply graph membership")
            need((gn(g)+gn(y))*S==Ng*(S+T),"wrong energy scaling")
            found=(g,y)
            need(index==len(leaves)-1 and pos==len(rows)-1,"continued after generated witness")
            break
        if found is not None: break
        need(len(leaves)==len(levels) and row['status']=='all_correlations_rejected',
             "unfinished correlation exclusion")
    if result['status']=='excluded':
        need(found is None and len(rows)==len(pairs) and result['complete_exclusion'],
             "exclusion does not cover the full nonzero ball")
    else:
        need(found is not None and not result['complete_exclusion'],"uncertified witness outcome")
        metrics['witness_energy']=check_witness(result['witness'],h,Q,B,gram,found)
    for key,count in (('energy_context_attempts',len(rows)),
                      ('correlation_pair_attempts',correlations),('gaussian_divisions',divisions)):
        need(result['work'].get(key,0)==count,'incorrect recorded counter '+key)
    metrics.update(status='PASS',energy_contexts_checked=len(rows),
                   correlation_leaves_checked=correlations,bezout_certificates_checked=bezout_count,
                   gaussian_divisions_checked=divisions,work_counter_checks=3)
    return metrics


def physical_reference():
    cap=18;Q=16;h=(1,4);theta=[0]*(cap+1);vectors=[];checked=0
    for x0,x1,y0,y1 in product(range(-isqrt(cap),isqrt(cap)+1),repeat=4):
        checked+=1;e=x0*x0+x1*x1+y0*y0+y1*y1
        if e>cap:continue
        difference=gs((y0,y1),gm(h,(x0,x1)))
        if any(v%Q for v in difference):continue
        theta[e]+=1
        if e:vectors.append({'x':[x0,x1],'y':[y0,y1],'energy':e})
    need(theta[0]==1 and min(v['energy'] for v in vectors)==18,"physical reference minimum")
    need(theta[18]==8 and sum(theta[1:18])==0,"physical reference shell")
    return {'status':'PASS','physical_coordinates':'x0,x1,y0,y1',
            'coordinate_bound':isqrt(cap),'box_points_checked':checked,
            'cap':cap,'minimum':18,'theta':theta,'nonzero_vectors':vectors}


def corruption_checks(original):
    encoded=json.dumps(original,sort_keys=True)
    variants=[]
    broken=deepcopy(original);broken['proof']['energy_contexts'].pop(0)
    variants.append(('energy_coverage',broken))
    broken=deepcopy(original)
    broken['proof']['setup']['polynomials']['S'][0]['coefficient']+=1
    variants.append(('polynomial_coefficient',broken))
    broken=deepcopy(original);changed=False
    for row in broken['proof']['energy_contexts']:
        for leaf in row.get('correlations',[]):
            cert=leaf.get('bezout')
            if cert and gauss(cert['d'])!=(0,0):
                cert['u']=list(cert['u']);cert['u'][0]+=1;changed=True;break
        if changed:break
    need(changed,'missing nonzero Bezout corruption target')
    variants.append(('bezout_identity',broken))
    outcomes=[]
    for name,broken in variants:
        try:check_result(broken)
        except (ValueError,KeyError,IndexError,TypeError) as error:
            outcomes.append({'name':name,'rejected':True,'reason':str(error)})
        else:raise ValueError('corrupted artifact accepted: '+name)
    need(json.dumps(original,sort_keys=True)==encoded,'corruption changed original')
    return outcomes


if __name__=='__main__':
    here=Path(__file__).resolve().parent
    output=here/'independent_results.json'
    need(not output.exists(),'refusing to replace independent results')
    started=time.perf_counter();blob=(here/'run/results.jsonl').read_bytes()
    rows=[json.loads(line) for line in blob.splitlines() if line.strip()]
    expected={'main-cap17':'excluded','main-boundary18':'witness',
              'energy-control5':'excluded','energy-boundary6':'witness',
              'pure-axis':'witness','odd-modulus-invalid':'invalid'}
    panel_blob=(here/'panel.json').read_bytes()
    panel=json.loads(panel_blob);frozen={case['name']:case for case in panel}
    need(len(panel)==6 and {name:case['expected'] for name,case in frozen.items()}==expected,
         'unexpected frozen input panel')
    need(len(rows)==6 and {r['name'] for r in rows}==set(expected),'wrong frozen panel')
    checked=[];main=None
    for row in rows:
        name,result=row['name'],row['result']
        need(result['input']==frozen[name],'artifact input differs from frozen panel '+name)
        need(result['status']==expected[name],'unexpected outcome '+name)
        metrics=check_result(result);metrics['name']=name;checked.append(metrics)
        if name=='main-cap17':
            main=result
            need(metrics['energy_content']==2 and metrics['smith_product_first_two']==4
                 and metrics['pfaffian_divisor']==2,'main cheap lower certificates')
            need((2-17*2)%32==0 and 2+2<=17,'two-energy gap control')
    corruptions=corruption_checks(main)
    reference=physical_reference()
    report={'status':'PASS','imports_constructor':False,'cases':checked,
            'corruption_checks':corruptions,'physical_reference':reference,
            'weaker_two_energy_survivor':{'S':2,'T':2,'energy':4},
            'artifact_sha256':hashlib.sha256(blob).hexdigest(),
            'panel_sha256':hashlib.sha256(panel_blob).hexdigest(),
            'checker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'seconds':time.perf_counter()-started}
    with output.open('x') as handle:
        handle.write(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':'PASS','cases':len(checked),'seconds':report['seconds']}))
