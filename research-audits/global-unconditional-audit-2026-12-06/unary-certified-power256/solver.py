"""One saved row, one power, then a fresh original-coordinate axis readout."""
from fractions import Fraction as Q
import time
import exact as e
from field import Field
from kernel import compute
from readout import quadratic_roots,child,paired_map
from search import search

def support_bound(g):
    a=e.rows(g);n=len(a)
    radii=[sum(abs(a[i][j]) for j in range(n) if i!=j) for i in range(n)]
    gap=min(a[i][i]-radii[i] for i in range(n));diagonal=min(a[i][i] for i in range(n))
    lower=min(diagonal,2*gap) if gap>0 else Q(0)
    return dict(row_radii=radii,gap=gap,least_diagonal=diagonal,lower=lower)

def solve(data,prior,saved_power,save_kernel,checkpoint=lambda _:None):
    started=time.monotonic();assert data==prior['original_input']
    g=e.mat(data['gram']);j=e.mat(data['action']);n=g.nrows();assert n==8 and data['cap']==6
    assert g==g.transpose() and e.integral(g) and e.integral(j);e.gs(g)
    assert e.mpow(j,n)==-e.eye(n) and j.transpose()*g*j==g
    field=Field(4);t=e.mat(prior['chart']['matrix']);assert t.det()!=0
    h=[[tuple(map(Q,x)) for x in r] for r in prior['hermitian']]
    assert field.gram(h)==t.transpose()*g*t
    row=prior['candidates'][2];assert row['index']==2
    a,b=[tuple(map(Q,x)) for x in row['coefficients']];assert a==field.zero and b!=field.zero
    word=prior['incumbent']['word'];energy=e.energy(g,word)
    assert energy==Q(prior['incumbent']['energy']) and any(word) and e.integral(e.mat([word]))
    out=dict(original_input=data,status='UNKNOWN',lower=prior['lower'],incumbent=dict(word=word,energy=energy),
             row_index=2,source_row_sha256=e.digest(row),children=[],readout_work={})
    field.counts=out['readout_work']
    def save(phase):
        out['phase']=phase;out['seconds']=time.monotonic()-started
        out['max_recorded_numeric_bits']=e.bits(out);checkpoint(e.encode(out))
    def accept(v):
        assert any(v) and e.integral(e.mat([v]));q=e.energy(g,v);assert q>0
        if q<out['incumbent']['energy']:out['incumbent']=dict(word=v,energy=q)
    def finish():
        assert out['lower']<=out['incumbent']['energy']
        if out['lower']==out['incumbent']['energy']:out['status']='EXACT';out['minimum']=out['incumbent']['energy']
        save('complete');return e.encode(out)
    save('validated')
    def progress(rec):out['kernel_progress']=rec;save('power_progress')
    kernel=compute(4,h,(a,b,field.zero),Q(row['value_ideal']['norm']),6,'xy',progress,row['kappa'])
    assert e.encode(kernel['delta'])==saved_power['delta']
    out['kernel']=save_kernel(e.encode(kernel));out['kernel_max_recorded_bits']=e.bits(kernel)
    out['score_below_theorem_bound']=kernel['score']<Q(85,99);save('power_complete')
    if not kernel['accepted']:out['acquisition_status']='power_declined';return finish()
    roots=quadratic_roots(field,a,b,field.zero);assert roots['slopes']==[None,field.zero]
    out['readout']=roots;out['acquisition_status']='certified_axis_cover'
    for beta in roots['slopes']:
        ch=child(beta,t,g,j,field);ch['support_bound']=support_bound(e.mat(ch['gram']))
        ch['lower']=max(ch['bound']['lower'],ch['support_bound']['lower'])
        out['children'].append(ch);accept(ch['word']);save('children')
    out['paired_map']=paired_map(*out['children'],j)
    limit=(6//prior['original_bound']['energy_grid']+1)*prior['original_bound']['energy_grid']
    out['lower']=max(out['lower'],min(limit,*(c['lower'] for c in out['children'])));save('paired')
    if out['lower']<out['incumbent']['energy']:
        first=out['children'][0];basis=e.mat(first['basis'])
        def improve(item):
            original=[int(x) for x in e.col(basis*e.mat([[x] for x in item['word']]),0)]
            accept(original);out['active_child_improvement']=dict(search=item,original_word=original);save('child_improvement')
        rec=search(e.mat(first['gram']),6,5,100000,improve);out['child_search']=rec
        accept([int(x) for x in e.col(basis*e.mat([[x] for x in rec['word']]),0)])
        out['lower']=max(out['lower'],min(limit,rec['lower']))
    return finish()
