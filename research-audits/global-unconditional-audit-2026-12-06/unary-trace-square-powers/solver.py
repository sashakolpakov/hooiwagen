"""Two separately scheduled phases: all powers first, then bounded readout."""
from fractions import Fraction as F
import time
import exact as e
from field import Field
from power_kernel import powers
from readout import quadratic_roots,child,paired_map
from search import search

def context(data,prior):
    assert prior['original_input']==data and prior['status']=='UNKNOWN'
    assert prior['acquisition_status']=='no_passing_row' and not prior['passing_rows']
    g=e.mat(data['gram']);j=e.mat(data['action']);n=g.nrows();field=Field(n//2)
    assert n in (8,32) and e.integral(g) and e.integral(j) and g==g.transpose();e.gs(g)
    assert e.mpow(j,n)==-e.eye(n) and j.transpose()*g*j==g
    t=e.mat(prior['chart']['matrix']);assert t.det()!=0
    h=[[tuple(F(x) for x in a) for a in r] for r in prior['hermitian']]
    assert field.gram(h)==t.transpose()*g*t
    word=prior['incumbent']['word'];energy=e.energy(g,word)
    assert energy==F(prior['incumbent']['energy']) and any(word) and e.integral(e.mat([word]))
    result=dict(original_input=data,status='UNKNOWN',lower=prior['lower'],
                incumbent=dict(word=word,energy=energy),children=[],power_rows=[],work={})
    field.counts=result['work']
    return result,g,j,t,h,field

def acquire_powers(data,prior,write_row,checkpoint=lambda _:None):
    started=time.monotonic();result,g,j,t,h,field=context(data,prior);n=g.nrows();cap=int(data['cap'])
    def save(phase):
        result['phase']=phase;result['elapsed_seconds']=time.monotonic()-started
        result['max_recorded_numeric_bits']=max([e.bits(result)]+[r['max_recorded_numeric_bits'] for r in result['power_rows']]);checkpoint(e.encode(result))
    result['score_tests']=0;save('power_validated')
    for k,row in enumerate(prior['candidates']):
        assert row['index']==k
        a,b=[tuple(F(x) for x in z) for z in row['coefficients']]
        abc=(a,b,field.mul(a,field.w));kappa=tuple(F(x) for x in row['kappa'])
        record=powers(field,h,abc,kappa,F(row['value_ideal']['norm']),cap,F(row['score']))
        record.update(source_row_index=k,source_row_sha256=e.digest(row),field_degree=field.d)
        record['max_recorded_numeric_bits']=e.bits(record)
        reference=write_row(k,e.encode(record))
        reference.update(index=k,passing_powers=[s['power'] for s in record['scores'] if s['accepted']],
                         max_recorded_numeric_bits=record['max_recorded_numeric_bits'])
        result['power_rows'].append(reference);result['score_tests']+=3;save('powers')
    assert len(result['power_rows'])==n and result['score_tests']==3*n
    result['power_phase_complete']=True;save('powers_complete');return e.encode(result)

def readout(data,prior,power_result,checkpoint=lambda _:None):
    started=time.monotonic();result,g,j,t,h,field=context(data,prior);n=g.nrows();cap=int(data['cap'])
    assert power_result['power_phase_complete'] and len(power_result['power_rows'])==n
    assert power_result['original_input']==data and power_result['score_tests']==3*n
    result['power_rows']=power_result['power_rows'];result['score_tests']=power_result['score_tests']
    def save(phase):
        result['phase']=phase;result['elapsed_seconds']=time.monotonic()-started
        result['max_recorded_numeric_bits']=max([e.bits(result)]+[r['max_recorded_numeric_bits'] for r in result['power_rows']]);checkpoint(e.encode(result))
    def accept(word):
        assert any(word) and e.integral(e.mat([word]));q=e.energy(g,word);assert q>0
        if q<result['incumbent']['energy']:result['incumbent']=dict(word=word,energy=q)
    def finish():
        assert result['lower']<=result['incumbent']['energy']
        if result['lower']==result['incumbent']['energy']:
            result['status']='EXACT';result['minimum']=result['incumbent']['energy']
        save('complete');return e.encode(result)
    passing=[r['index'] for r in power_result['power_rows'] if r['passing_powers']]
    result['passing_rows']=passing;save('readout_validated')
    if not passing:result['acquisition_status']='no_passing_power';return finish()
    selected=passing[0];result['selected_row']=selected
    result['selected_power']=min(power_result['power_rows'][selected]['passing_powers'])
    a,b=[tuple(F(x) for x in z) for z in prior['candidates'][selected]['coefficients']]
    grid=prior['original_bound']['energy_grid'];limit=(cap//grid+1)*grid
    for index in passing[1:]:
        c,d=[tuple(F(x) for x in z) for z in prior['candidates'][index]['coefficients']]
        det=field.sub(field.mul(a,d),field.mul(b,c))
        if det!=field.zero:
            result['acquisition_status']='independent_zero_rows';result['independent_rows']=[selected,index]
            result['independence_determinant']=det;result['lower']=max(result['lower'],limit);return finish()
    rr=quadratic_roots(field,a,b,field.mul(a,field.w));result['readout']=rr
    assert len(rr['slopes']) in (0,2)
    result['acquisition_status']='certified_cover'
    if not rr['slopes']:result['lower']=max(result['lower'],limit);return finish()
    for beta in rr['slopes']:
        ch=child(beta,t,g,j,field);result['children'].append(ch);accept(ch['word']);save('children')
    result['paired_map']=paired_map(*result['children'],j)
    lo=min(c['bound']['lower'] for c in result['children'])
    result['lower']=max(result['lower'],min(limit,lo));save('paired')
    if n==8 and result['lower']<result['incumbent']['energy']:
        first=result['children'][0];basis=e.mat(first['basis']);cg=e.mat(first['gram'])
        def improve(item):
            original=[int(x) for x in e.col(basis*e.mat([[x] for x in item['word']]),0)]
            accept(original);result['active_child_improvement']=dict(search=item,original_word=original);save('child_improvement')
        searched=search(cg,cap,5,100000,improve);result['child_search']=searched
        original=[int(x) for x in e.col(basis*e.mat([[x] for x in searched['word']]),0)]
        accept(original);result['lower']=max(result['lower'],min(limit,searched['lower']))
    return finish()
