"""Budgeted marked rank-two sparse norm products; no completeness promise."""
import itertools,random,time
from math import comb,lcm
from exact import *
from images import acquire,encode
from prepare import validate,reduce,chart
import unary

def nthceil(value,n):
    assert value>0 and value.denominator==1
    target=value.numerator;lo=0;hi=1<<((target.bit_length()+n-1)//n)
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**n>=target:hi=mid
        else:lo=mid
    return hi

def eta(field,hi,a,b):
    out=field.zero
    for i in range(2):
        for j in range(2):out=field.add(out,field.mul(field.mul(a[i],hi[j][i]),field.conj(b[j])))
    return out

def normalized(field,form):
    first=next(v for v in form if v!=field.zero);inv=field.inv(first)
    return tuple(field.mul(v,inv) for v in form)

def child(field,form,c,g,j,cap):
    n=field.n;work=field.work
    if form[1]!=field.zero:
        slope=field.neg(field.div(form[0],form[1]));local=vstack(eye(n),field.matrix(slope))
    else:local=vstack(matrix([[0]*n for _ in range(n)]),eye(n))
    w=c*local;den=lcm(*(frac(x).denominator for row in w.tolist() for x in row))
    work.charge('child_saturation_hnfs');h=column_hnf(integer(w.transpose()*den))
    parameter=matrix(h.tolist()).inv().transpose()*den;b=w*parameter;integer(b)
    gram=b.transpose()*g*b;integer(gram)
    action=parameter.inv()*field.matrix(field.zeta)*parameter;integer(action);assert j*b==b*action
    grid=content(gram);det=frac(gram.det());root=nthceil(det,n);lower=((root+grid-1)//grid)*grid
    k=min(range(n),key=lambda t:gram[t,t]);witness=column(b,k);inc=frac(gram[k,k])
    record=dict(form=form,W=mrows(w),denominator=den,parameter_basis=mrows(parameter),basis=mrows(b),
        gram=mrows(gram),action=mrows(action),determinant=str(det),energy_content=grid,
        determinant_root_ceiling=root,lower_bound=lower,incumbent=int(inc),witness=[int(x) for x in witness])
    if lower>cap:record['status']='excluded_through_cap'
    elif lower==inc:record['status']='exact';record['minimum']=int(inc)
    else:
        work.charge('unary_fallback_calls');sol=unary.solve(integer(gram).tolist(),node_limit=25000,timeout=5)
        record['unary']=sol;v=column(b*matrix([[x] for x in sol['witness']]),0)
        assert energy(g,v)==sol['incumbent'];record.update(incumbent=sol['incumbent'],witness=[int(x) for x in v])
        if sol['status']=='complete':record.update(status='exact',minimum=sol['minimum'])
        else:record['status']='unresolved'
    return encode(record)

def solve(data,index=0,checkpoint=lambda r:None,work_limit=10**12):
    started=time.perf_counter();work=Work();r=dict(status='UNKNOWN',attempts=[],images=[],children=[])
    g,j,den,grid,witness=validate(data,work);work.limit=work_limit
    r.update(n=int(data['n']),metric_denominator=den,energy_content=grid,
        incumbent=int(energy(g,witness)),witness=witness,phase='validated')
    def save():
        r['work']=work.data();r['seconds']=time.perf_counter()-started
        r['incumbent_original_metric']=str(F(r['incumbent'],den))
        if 'minimum' in r:r['minimum_original_metric']=str(F(r['minimum'],den))
        checkpoint(encode(r))
    save()
    try:
        work.charge('start_search')
        u,jred,prep=reduce(g,j,work);r['preparation']=prep
        if prep['witness_energy']<r['incumbent']:r.update(incumbent=prep['witness_energy'],witness=prep['witness'])
        cap=r['incumbent']-grid;r['cap']=cap;r['phase']='metric_prepared';save()
        if cap<grid:r.update(status='EXACT',minimum=r['incumbent'],reason='smallest positive energy-grid value');save();return encode(r)
        field=Field(r['n'],work);c,ci,h,hi,chart_record=chart(g,j,u,jred,field);r['chart']=encode(chart_record);r['phase']='chart';save()
        zero,one=field.zero,field.one
        raw=[(one,zero),(zero,one)]+[(one,field.neg(v)) for v in (one,field.neg(one),field.i,field.neg(field.i),field.zeta,field.neg(field.zeta))]
        dictionary=[];duplicates=[]
        for k,a in enumerate(raw):
            b=normalized(field,a)
            if b in dictionary:duplicates.append(dict(raw_index=k,dictionary_index=dictionary.index(b)))
            else:dictionary.append(b)
        r['dictionary']=encode(dictionary);r['projective_duplicates']=duplicates
        cache={}
        def image(a):
            if a not in cache:
                value=acquire(field,a,ci);cache[a]=len(r['images']);r['images'].append(value)
            else:work.charge('image_cache_hits')
            return cache[a],r['images'][cache[a]]
        def acquire_cover(forms,attempt):
            r['cover']=dict(forms=encode(forms),attempt_index=attempt);r['phase']='cover';save()
            complete=True
            for form in forms:
                out=child(field,form,c,g,j,cap);r['children'].append(out)
                if out['incumbent']<r['incumbent']:r.update(incumbent=out['incumbent'],witness=out['witness'])
                if out['status']=='unresolved':complete=False
                save()
            if complete:r.update(status='EXACT',minimum=r['incumbent'],reason='complete strict-cap kernel cover')
            else:r['reason']='unresolved unary child'
            r['phase']='finished';save()
            return encode(r)
        for a in dictionary:
            work.charge('single_norm_hypotheses');idx,img=image(a);norm=field.norm_real(eta(field,hi,a,a));kappa=norm/F(img['divisor_norm_squared']);score=kappa*cap**field.m
            r['attempts'].append(dict(kind='single',images=[idx],kappa=str(kappa),score=str(score),passes=score<1))
            save()
            if score<1:return acquire_cover([a],len(r['attempts'])-1)
        pairs=[]
        for pivot in range(2):
            other=1-pivot;a=[zero,zero];a[pivot]=one;b=[zero,zero];b[other]=one
            b[pivot]=field.neg(field.div(hi[pivot][other],hi[pivot][pivot]))
            aa,bb=tuple(a),tuple(b);assert eta(field,hi,aa,bb)==zero
            pairs.append(('orthogonal',aa,bb))
        choices=list(itertools.combinations(range(len(dictionary)),2));rng=random.Random(2026120709+index)
        for a,b in rng.sample(choices,min(8,len(choices))):pairs.append(('sampled',dictionary[a],dictionary[b]))
        r['pair_schedule']=encode([dict(kind=k,forms=[a,b]) for k,a,b in pairs]);save()
        for kind,a,b in pairs:
            work.charge('pair_hypotheses');ia,imga=image(a);ib,imgb=image(b)
            aa=eta(field,hi,a,a);bb=eta(field,hi,b,b);ab=eta(field,hi,a,b)
            A=field.mul(aa,bb);cross=field.mul(ab,field.conj(ab));divisor=F(imga['divisor_norm_squared'])*F(imgb['divisor_norm_squared'])
            bounds=[]
            weights=[None] if cross==zero else [F(1,4),F(1,2),F(1),F(2),F(4)]
            for s in weights:
                work.charge('local_product_bounds')
                local=field.scale(A,F(1,4)) if s is None else field.scale(field.add(field.scale(A,1+s),field.scale(cross,1+1/s)),F(1,4))
                kappa=field.norm_real(local)/divisor
                bounds.append(dict(s=None if s is None else str(s),local=encode(local),kappa=str(kappa),score=str(kappa*cap**field.n)))
            best=min(bounds,key=lambda x:F(x['kappa']));score=F(best['score'])
            attempt=dict(kind=kind,images=[ia,ib],eta_diagonals=encode([aa,bb]),eta_cross=encode(ab),bounds=bounds,kappa=best['kappa'],score=best['score'],passes=score<1)
            if cross==zero:
                attempt['fock_powers']=[dict(r=t,kappa=str(F(best['kappa'])**t*F(4**t,comb(2*t,t))**field.m),
                    score=str(F(best['kappa'])**t*F(4**t,comb(2*t,t))**field.m*cap**(field.n*t)),
                    inherited_power_score=str((F(best['kappa'])*2**field.m*cap**field.n)**t)) for t in (1,2,4)]
            r['attempts'].append(attempt);save()
            if score<1:return acquire_cover([a,b],len(r['attempts'])-1)
        r.update(reason='fixed hypothesis schedule exhausted',phase='finished');save();return encode(r)
    except Budget as e:
        r.update(reason='work budget: '+str(e),phase='budget');save();return encode(r)
