"""Finite exact schedule; no child readout until every retained gate is complete."""
from fractions import Fraction as F
import time
import exact as e
from gate import Gate
from dictionary import build
from orbit import image_ideal,fock,child_readout,vec

def directions(preparation,emit_offer,emit_row,checkpoint):
    started=time.monotonic();prepared=preparation['main'];dictionary=build(prepared,emit_offer)
    checkpoint(dict(phase='dictionary_complete',dictionary=dictionary,completed_rows=[],unstarted_rows=list(range(dictionary['retained_count']))))
    counts={};gate=Gate(prepared,preparation['roots']['16'],counts);records=[];accepted=[]
    for retained in dictionary['retained']:
        index=retained['index'];a=tuple(vec(x) for x in retained['coefficients'])
        ideal=image_ideal(prepared,a,counts);decision=gate.evaluate(a,ideal['norm'],int(prepared['original_input']['cap']))
        diagnostic=fock(prepared,a,ideal['norm'],int(prepared['original_input']['cap']),counts)
        row=dict(index=index,offer_index=retained['offer_index'],coefficients=a,image_ideal=ideal,
                 gate=decision,fock=diagnostic,work_cumulative=gate.work())
        reference=emit_row(row);records.append(reference)
        if decision['accepted']:accepted.append(index)
        checkpoint(dict(phase='direction_complete',dictionary=dictionary,rows=list(records),
                        completed_rows=list(range(index+1)),unstarted_rows=list(range(index+1,dictionary['retained_count'])),
                        accepted_rows=list(accepted),work=gate.work()))
    return dict(dictionary=dictionary,rows=records,completed_rows=list(range(len(records))),unstarted_rows=[],
                accepted_rows=accepted,work=gate.work(),seconds=time.monotonic()-started)

def finish(preparation,rows,checkpoint):
    started=time.monotonic();prepared=preparation['main'];g=e.mat(prepared['original_input']['gram'])
    upper=F(prepared['incumbent']['energy']);initial_upper=upper;incumbent=prepared['incumbent'];lower=3
    accepted=[r for r in rows if r['gate']['accepted']]
    state=dict(status='UNKNOWN',lower=lower,upper=upper,incumbent=incumbent,selected_row=None,
               selected_offer=None,child=None,all_retained_gates_complete=True)
    checkpoint(state)
    if accepted:
        row=accepted[0];counts={};child=child_readout(prepared,row['coefficients'],counts)
        # The complete four-child cover is available before its bound is used.
        for c in child['children']:
            word=c['witness']['word'];energy=e.energy(g,word);assert energy==F(c['witness']['energy'])
            if energy<upper:upper=energy;incumbent=dict(word=word,energy=energy,source='child_basis',child=c['index'],column=c['witness']['column'])
        lower=max(lower,min(initial_upper,F(child['bounds']['lower'])))
        assert lower<=upper
        state.update(lower=lower,upper=upper,incumbent=incumbent,selected_row=row['index'],
                     selected_offer=row['offer_index'],child=child,readout_field_calls=counts)
        if lower==upper:state['status']='EXACT';state['minimum']=upper
        checkpoint(state)
    state['seconds']=time.monotonic()-started
    return state
