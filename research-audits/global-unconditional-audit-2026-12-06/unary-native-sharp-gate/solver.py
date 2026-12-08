"""Verified native basis, full image ideals, all exact row gates, then readout."""
from fractions import Fraction as F
import time
import exact as e
from field import Field
from gate import Gate,image_ideal
from readout import quadratic_roots,child,paired_map

def validate_native(prepared,native):
    started=time.monotonic();g=e.mat(prepared['integer_gram']);u=e.mat(native['transform'])
    assert u.nrows()==u.ncols()==32 and e.integral(u) and abs(e.frac(u.det()))==1
    reduced=u*g*u.transpose();mu,piv=e.gs(reduced);delta=F(127,128);eta=F(33,64)
    assert all(abs(mu[i][j])<=eta for i in range(32) for j in range(i))
    assert all(piv[i]>=(delta-mu[i][i-1]**2)*piv[i-1] for i in range(1,32))
    coefficients=e.mat(prepared['dual_basis'])*u.transpose()
    return dict(transform=e.rows(u),reduced_gram=e.rows(reduced),mu=mu,pivots=piv,delta=delta,eta=eta,
                determinant=e.frac(u.det()),raw_buffer_equal=e.mat(native['raw_gram'])==reduced,
                coefficients=e.rows(coefficients),work=dict(gram_schmidt_decompositions=1,size_inequalities=496,lovasz_inequalities=31),
                seconds=time.monotonic()-started)

def rows(prepared,certificate,publish,checkpoint):
    started=time.monotonic();gate=Gate(prepared['hermitian'],prepared['kernel']['kernel'],prepared['roots'])
    basis=e.mat(prepared['value_basis']);coeff=e.mat(certificate['coefficients']);refs=[];passing=[]
    for k in range(32):
        a,b=gate.f.coefficients(e.col(coeff,k));ideal=image_ideal(gate.f,a,b,basis)
        row=gate.evaluate(a,b,ideal['norm'],8);row.update(index=k,value_ideal=ideal,work_after=gate.work())
        ref=publish(row);refs.append(ref)
        if row['accepted']:passing.append(k)
        checkpoint(dict(phase='rows',completed_indices=list(range(k+1)),unstarted_indices=list(range(k+1,32)),
                        rows=refs,passing_rows=passing,work=gate.work(),internal_seconds=time.monotonic()-started))
    return dict(status='completed',rows=refs,passing_rows=passing,completed_indices=list(range(32)),unstarted_indices=[],
                context=gate.context,work=gate.work(),internal_seconds=time.monotonic()-started)

def support_bound(gram):
    g=e.rows(gram);radii=[sum(abs(g[i][j]) for j in range(len(g)) if i!=j) for i in range(len(g))]
    gap=min(g[i][i]-radii[i] for i in range(len(g)));diag=min(g[i][i] for i in range(len(g)))
    return dict(row_radii=radii,gap=gap,least_diagonal=diag,lower=min(diag,2*gap) if gap>0 else F(0))

def finish(prepared,records,checkpoint):
    started=time.monotonic();field=Field(16);data=prepared['original_input'];g=e.mat(data['gram']);j=e.mat(data['action']);t=e.mat(prepared['chart'])
    out=dict(original_input=data,status='UNKNOWN',lower=F(prepared['inherited_lower']),incumbent=prepared['incumbent'],
             passing_rows=[r['index'] for r in records if r['accepted']],children=[])
    assert [r['index'] for r in records]==list(range(32))
    def save(phase):
        out['phase']=phase;out['internal_seconds']=time.monotonic()-started;out['work']=dict(field.counts);checkpoint(e.encode(out))
    def end():
        assert out['lower']<=F(out['incumbent']['energy'])
        if out['lower']==F(out['incumbent']['energy']):out['status']='EXACT';out['minimum']=out['lower']
        save('complete');return out
    passing=[r for r in records if r['accepted']]
    if not passing:out['acquisition_status']='no_passing_row';return end()
    first=passing[0];a,b=[tuple(map(F,c)) for c in first['coefficients']];out['selected_row']=first['index']
    grid=int(prepared['energy_grid']);cover_limit=(8//grid+1)*grid
    for row in passing[1:]:
        c,d=[tuple(map(F,z)) for z in row['coefficients']]
        if field.sub(field.mul(a,d),field.mul(b,c))!=field.zero:
            out.update(acquisition_status='independent_zero_rows',independent_rows=[first['index'],row['index']],lower=max(out['lower'],cover_limit));return end()
    roots=quadratic_roots(field,a,b,field.mul(a,field.w));out.update(acquisition_status='certified_cover',readout=roots);save('roots')
    if not roots['slopes']:out['lower']=max(out['lower'],cover_limit);return end()
    assert len(roots['slopes'])==2
    for beta in roots['slopes']:
        item=child(beta,t,g,j,field);item['support_bound']=support_bound(e.mat(item['gram']))
        item['certified_lower']=max(F(item['bound']['lower']),item['support_bound']['lower'])
        assert item['certified_lower']<=item['energy'];out['children'].append(item)
        word=[int(x) for x in item['word']];energy=e.energy(g,word);assert any(word) and energy==item['energy']
        if energy<F(out['incumbent']['energy']):out['incumbent']=dict(word=word,energy=energy)
        save('children')
    out['paired_map']=paired_map(*out['children'],j)
    out['lower']=max(out['lower'],min(cover_limit,min(c['certified_lower'] for c in out['children'])))
    return end()
