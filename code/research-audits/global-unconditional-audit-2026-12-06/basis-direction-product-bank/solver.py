"""Complete basis-column flag bank, with budgeted exact kernel readout."""
import time
from math import comb
from dependencies import *

def solve(data,checkpoint=lambda r:None):
    started=time.perf_counter();work=Work();field,g,j,den,grid,witness,u,c,ci,h,hi,prep=prepare_cached(data,work)
    n=field.n;zero=field.zero
    r=dict(status='UNKNOWN',n=n,metric_denominator=den,energy_content=grid,incumbent=int(energy(g,witness)),witness=witness,
        preparation=encode(prep),columns=[],flags=[],images=[],evaluations=[],children=[],bank_complete=False,phase='prepared')
    r['cap']=r['incumbent']-grid;cap=r['cap']
    def save():
        r['work']=work.data();r['seconds']=time.perf_counter()-started;r['incumbent_original_metric']=str(F(r['incumbent'],den))
        if 'minimum' in r:r['minimum_original_metric']=str(F(r['minimum'],den))
        checkpoint(encode(r))
    save()
    if cap<grid:
        r.update(status='EXACT',minimum=r['incumbent'],reason='smallest positive grid value');save();return encode(r)
    try:
        coordinates=ci*u;flags=[];keys={}
        for index in range(2*n):
            work.charge('basis_direction_columns');v=tuple(tuple(frac(coordinates[a*n+k,index]) for k in range(n)) for a in range(2))
            a=tuple(field.add(field.mul(h[k][0],field.conj(v[0])),field.mul(h[k][1],field.conj(v[1]))) for k in range(2))
            b=(field.neg(v[1]),v[0]);an=normalized(field,a);bn=normalized(field,b)
            assert eta(field,hi,an,bn)==zero
            orbit=c*vstack(field.matrix(v[0]),field.matrix(v[1]))
            amap=hstack(field.matrix(a[0]),field.matrix(a[1]))*ci
            bmap=hstack(field.matrix(b[0]),field.matrix(b[1]))*ci
            assert amap==orbit.transpose()*g and bmap*orbit==matrix([[0]*n for _ in range(n)])
            assert bmap.rank()==n and orbit.rank()==n
            key=tuple(sorted((an,bn)))
            if key not in keys:
                keys[key]=len(flags);flags.append((an,bn));r['flags'].append(dict(first_column=index,columns=[],forms=encode([an,bn])))
            flag_index=keys[key];r['flags'][flag_index]['columns'].append(index)
            r['columns'].append(dict(index=index,energy=prep['basis_energies'][index],direction=encode(v),raw_forms=encode([a,b]),
                normalization_scalars=encode([next(x for x in a if x!=zero),next(x for x in b if x!=zero)]),
                flag_index=flag_index,reversed=(an,bn)!=flags[flag_index],original_flag_identities_verified=True))
            save()
        r['phase']='evaluating';save();cache={};passing=[]
        def image(form):
            if form not in cache:
                cache[form]=len(r['images']);r['images'].append(acquire(field,form,ci))
            else:work.charge('image_cache_hits')
            return cache[form],r['images'][cache[form]]
        for index,(a,b) in enumerate(flags):
            work.charge('unique_flag_evaluations');ia,imga=image(a);ib,imgb=image(b)
            aa=eta(field,hi,a,a);bb=eta(field,hi,b,b);cross=eta(field,hi,a,b);assert cross==zero
            kappas=[field.norm_real(aa)/F(imga['divisor_norm_squared']),field.norm_real(bb)/F(imgb['divisor_norm_squared'])]
            singles=[dict(kappa=str(k),score=str(k*cap**field.m),passes=k*cap**field.m<1) for k in kappas]
            sharp=kappas[0]*kappas[1]/4**field.m;score=sharp*cap**n
            work.charge('fock_power_diagnostics',3);work.see([kappas,sharp,score])
            record=dict(flag_index=index,images=[ia,ib],eta_diagonals=encode([aa,bb]),eta_cross=encode(cross),singles=singles,
                pair=dict(local=encode(field.scale(field.mul(aa,bb),F(1,4))),kappa=str(sharp),score=str(score),passes=score<1),
                fock_powers=[dict(r=t,kappa=str(sharp**t*F(4**t,comb(2*t,t))**field.m),
                    score=str(sharp**t*F(4**t,comb(2*t,t))**field.m*cap**(n*t)),
                    inherited_power_score=str((sharp*2**field.m*cap**n)**t)) for t in (1,2,4)])
            work.see([F(x[k]) for x in record['fock_powers'] for k in ('kappa','score','inherited_power_score')])
            r['evaluations'].append(record)
            for kind,test,forms in [('single_a',singles[0],[a]),('single_b',singles[1],[b]),('pair',record['pair'],[a,b])]:
                work.charge('certificate_tests')
                if test['passes']:passing.append((index,kind,forms))
            save()
        r['bank_complete']=True;r['phase']='bank_complete';r['passing_covers']=[dict(flag_index=i,kind=k) for i,k,f in passing];save()
        if not passing:r.update(reason='complete basis-direction bank declined',phase='finished');save();return encode(r)
        index,kind,forms=passing[0];r['cover']=dict(flag_index=index,kind=kind,forms=encode(forms));r['phase']='readout';save();complete=True
        for form in forms:
            out=child(field,form,c,g,j,cap);r['children'].append(out)
            if out['incumbent']<r['incumbent']:r.update(incumbent=out['incumbent'],witness=out['witness'])
            if out['status']=='unresolved':complete=False
            save()
        if complete:r.update(status='EXACT',minimum=r['incumbent'],reason='complete original-cap cover and child readout')
        else:r['reason']='unresolved unary child'
        r['phase']='finished';save();return encode(r)
    except Budget as error:
        r.update(reason='work budget: '+str(error),phase='budget');save();return encode(r)
