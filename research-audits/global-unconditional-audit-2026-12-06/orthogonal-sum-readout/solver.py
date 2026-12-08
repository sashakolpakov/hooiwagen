"""First verified integral orbit projector, then bounded exact child readout."""
import json,subprocess,sys,time
from pathlib import Path
from arith import *
from record_io import write
HERE=Path(__file__).resolve().parent

def unary_call(data,out,index):
    prefix=out/f'unary_{index}';write(prefix.with_suffix('.input.json'),data)
    started=time.perf_counter();p=subprocess.Popen([sys.executable,'-B',str(HERE/'unary_worker.py'),str(prefix)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    timed_out=False
    try:stdout,stderr=p.communicate(timeout=max(0,12-(time.perf_counter()-started)))
    except subprocess.TimeoutExpired:
        timed_out=True
        try:p.kill()
        except ProcessLookupError:pass
        stdout,stderr=p.communicate()
    process=dict(returncode=p.returncode,timed_out=timed_out,seconds=time.perf_counter()-started,stdout=stdout,stderr=stderr)
    write(prefix.with_suffix('.process.json'),process)
    def load(suffix):
        path=prefix.with_suffix(suffix)
        if not path.exists():return None
        try:return json.loads(path.read_text())
        except Exception as error:return dict(malformed=True,error=repr(error))
    return dict(process=process,record=load('.json'),checkpoint=load('.checkpoint.json'))

def solve(data,out,checkpoint=lambda x:None):
    started=time.perf_counter();n,g,j,u,den=validated(data);d=2*n
    ug=u.transpose()*g*u;seed=min(range(d),key=lambda k:ug[k,k]);best=int(ug[seed,seed]);witness=vector(col(u,seed))
    counts=dict(projector_attempts=0,image_hnfs=0,projected_column_energies=0,primitive_completions=0,bezout_divisions=0,content_normalizations=0,unary_calls=0)
    r=dict(status='UNKNOWN',phase='validated',n=n,metric_denominator=den,energy_content=grid(g),initial_basis_energies=[int(ug[k,k]) for k in range(d)],initial_index=seed,
        attempts=[],children=[],counts=counts,max_rational_bits=0)
    def see(*matrices):
        for a in matrices:
            for row in a.tolist():
                for value in row:r['max_rational_bits']=max(r['max_rational_bits'],abs(int(value.numerator)).bit_length(),int(value.denominator).bit_length())
    def save():
        r['incumbent']=dict(scaled_energy=best,energy=str(F(best,den)),witness=witness)
        r['seconds']=time.perf_counter()-started;checkpoint(r)
    def accept(word):
        nonlocal best,witness
        ints(word);assert any(vector(word));q=word.transpose()*g*word;assert q[0,0].denominator==1
        if q[0,0]<best:best=int(q[0,0]);witness=vector(word);save()
    see(g,j,u);save();selected=None
    for k in range(d):
        v=orbit(j,col(u,k),n);a=v.transpose()*g*v;assert a.det()>0
        p=v*a.inv()*v.transpose()*g;pd=lcm(*(int(x.denominator) for row in p.tolist() for x in row))
        assert p*p==p and p.transpose()*g==g*p and p*j==j*p
        counts['projector_attempts']+=1;see(v,a,p)
        r['attempts'].append(dict(column=k,orbit_rank=n,projector_denominator=pd,integral=pd==1));r['phase']='projector_scan'
        if pd==1:
            selected=p;r['selected_column']=k;r['selected_projector']=rows(p);save();break
        save()
    if selected is None:r.update(phase='finished',reason='complete written-basis projector schedule has no integral projector');save();return r
    p=selected;complement=eye(d)-p;bases=[image_basis(p),image_basis(complement)];counts['image_hnfs']=2
    assert all(b.ncols()==n for b in bases);t=hstack(*bases);assert abs(t.det())==1;ti=t.inv();ints(ti)
    assert bases[0].transpose()*g*bases[1]==mat([[0]*n for _ in range(n)])
    jt=ti*j*t;ints(jt);assert all(jt[a,b]==0 for a in range(d) for b in range(d) if (a<n)!=(b<n))
    r['split']=dict(image_bases=[rows(b) for b in bases],completion=rows(t),completion_inverse=rows(ti),transported_action=rows(jt));r['phase']='split_verified';see(t,ti,jt);save()
    # Prepare both children before recognition, retaining every available projection.
    for ci,(projector,b) in enumerate(zip((p,complement),bases)):
        projected=projector*u;energies=[int((col(projected,k).transpose()*g*col(projected,k))[0,0]) for k in range(d)]
        counts['projected_column_energies']+=d;chosen=min((k for k in range(d) if energies[k]>0),key=lambda k:energies[k])
        coords=ti*col(projected,chosen);z=[int(coords[ci*n+k,0]) for k in range(n)];assert all(coords[k,0]==0 for k in range(d) if not ci*n<=k<(ci+1)*n)
        divisor=gcd(*z);zp=[x//divisor for x in z];q,s,steps=primitive_completion(zp);counts['primitive_completions']+=1;counts['bezout_divisions']+=steps
        bp=b*s;gp=bp.transpose()*g*bp;action=s.inv()*mat([[jt[ci*n+a,ci*n+b] for b in range(n)] for a in range(n)])*s;ints(gp);ints(action)
        assert j*bp==bp*action and power(action,n)==-eye(n) and action.transpose()*gp*action==gp
        content=gcd(*(int(x) for row in gp.tolist() for x in row));assert content>0;gn=gp/content;ints(gn);counts['content_normalizations']+=1
        bound=lower_bound(gn);child=dict(index=ci,status='PREPARED',basis=rows(bp),gram=rows(gp),action=rows(action),content=content,
            projected_energies=energies,chosen_column=chosen,coordinates=z,coordinate_gcd=divisor,primitive_coordinates=zp,
            row_completion=rows(q),column_completion=rows(s),bezout_divisions=steps,normalized_input=dict(id=data['id']+f'/child-{ci}',G=rows(gn),J=rows(action)),
            cheap_bound=bound,scaled_lower_bound=content*bound['lower_bound'])
        r['children'].append(child);see(projected,bp,gp,action,q,s);accept(col(bp,0));r['phase']='children_prepared';save()
    for ci,child in enumerate(r['children']):
        if child['scaled_lower_bound']>=best:child.update(status='RESOLVED_BY_BOUND');save();continue
        counts['unary_calls']+=1;child['status']='RECOGNIZING';r['phase']='child_recognition';save()
        call=unary_call(child['normalized_input'],out,ci);child['recognition']=call
        record=call['record'];completed=call['process']['returncode']==0 and not call['process']['timed_out'] and record and record.get('process_status')=='PASS'
        result=record.get('result') if completed else call['checkpoint']
        if completed and result['status']=='EXACT':
            z=mat([[x] for x in result['witness']]);assert (z.transpose()*mat(child['normalized_input']['G'])*z)[0,0]==result['minimum']
            child.update(status='EXACT',normalized_minimum=result['minimum'],scaled_minimum=child['content']*result['minimum'],scaled_lower_bound=child['content']*result['minimum'])
        else:child.update(status='UNKNOWN')
        if result and not result.get('malformed'):
            word=result.get('witness',result.get('seed'))
            if word is not None:
                z=mat([[x] for x in word]);ints(z);assert z.nrows()==n;accept(mat(child['basis'])*z)
        save()
    # A later child improvement can make an earlier retained lower bound sufficient.
    resolved=all(child['scaled_lower_bound']>=best for child in r['children'])
    if resolved:r.update(status='EXACT',minimum=str(F(best,den)),scaled_minimum=best,reason='verified orthogonal direct sum and both child lower bounds')
    else:r['reason']='verified split but bounded child certificates do not reach final incumbent'
    r['phase']='finished';save();return r
