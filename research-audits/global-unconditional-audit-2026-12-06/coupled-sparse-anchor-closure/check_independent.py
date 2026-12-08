#!/usr/bin/env python3
"""Independent single-digit DP, not the producer's zero-run compression.

This file is written and inspected before the one frozen run. It imports no
producer or previous optimizer/checker.
"""
import copy
import hashlib
import json
import os
from pathlib import Path
import struct
import sys
import time

sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'coupled-bellman-potentials'
GAP = HERE.parent/'coupled-bellman-gap-cover'

def load(path):
    return json.loads(path.read_text())

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def publish(path, value):
    temp = path.with_name(path.name+'.tmp.'+str(os.getpid()))
    with temp.open('x') as f:
        json.dump(value,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(temp,path);temp.unlink()

def negative(state,Q):
    return tuple((-a)%Q for a in state[:-1])+(-state[-1],)

def decode(index,model):
    residue,pindex=divmod(index,model['P']);digits=[]
    for _ in range(model['D']):
        digits.append(residue%model['Q']);residue//=model['Q']
    assert residue==0
    return tuple(digits)+(pindex-model['X'],)

def encode(state,model):
    Q=model['Q'];assert len(state)==model['D']+1 and -model['X']<=state[-1]<=model['X']
    residue=sum(a*Q**j for j,a in enumerate(state[:-1]))
    assert all(0<=a<Q for a in state[:-1])
    return residue*model['P']+state[-1]+model['X']

def direct_transition(state,x,model):
    """Choose nearest integral y, then update the original pending checks."""
    Q=model['Q'];U=model['U_coeff'];V=model['V_coeff'];s=state[:-1];p=state[-1]
    residue=(V[0]*x-s[0])%Q
    floor=(-x-2*residue)//(2*Q)
    candidates=[residue+Q*floor,residue+Q*(floor+1)]
    y=min(candidates,key=lambda a:((x+a)**2+a*a,a))
    assert (s[0]+y-V[0]*x)%Q==0
    next_s=tuple(((s[j+1] if j+1<len(s) else 0)+U[j+1]*y-V[j+1]*x)%Q for j in range(len(s)))
    return next_s+(x,), (p+x)**2+(x+y)**2+y*y, y

def single_digit_dp(start,anchors,model,cap,deadline):
    """Every step is explicit; zero is allowed even away from all anchors."""
    assert start in anchors
    X=__import__('math').isqrt(2*cap);Q=model['Q'];n=model['n']
    current={start:(0,())};layers=[];attempted=0;accepted=0;relaxations=0
    signed=anchors|{negative(a,Q) for a in anchors}
    entries=[[dict(state=encode(start,model),cost=0)]]
    for layer in range(n):
        assert time.perf_counter()<deadline,'checker deadline'
        following={}
        for state in sorted(current):
            value,path=current[state]
            if layer==0:
                choices=range(1,X+1)
            else:
                choices=[0]
                if state in anchors:choices+=list(range(1,X+1))
                if negative(state,Q) in anchors:choices+=list(range(-X,0))
            for x in choices:
                attempted+=1
                nxt,cost,y=direct_transition(state,x,model);total=value+cost
                if total>cap:continue
                accepted+=1
                old=following.get(nxt)
                if old is None or total<old[0]:
                    following[nxt]=(total,path+((x,y),));relaxations+=1
        current=following
        entries.append([dict(state=encode(s,model),cost=current[s][0])
                        for s in sorted(current,key=lambda z:encode(z,model)) if s in signed])
        layers.append(dict(layer=layer+1,states=len(current),
                           minimum=min((v[0] for v in current.values()),default=None),
                           maximum=max((v[0] for v in current.values()),default=None)))
    found=current.get(negative(start,Q))
    return dict(start=list(start),energy=found[0] if found else None,
                xy=[list(x) for x in found[1]] if found else None,layers=layers,
                attempted_actions=attempted,accepted_actions=accepted,relaxations=relaxations,
                anchor_entries=entries)

def convolution(a,b):
    n=len(a);answer=[0]*n
    for i,x in enumerate(a):
        for j,y in enumerate(b):answer[(i+j)%n]+=x*y*(1 if i+j<n else -1)
    return answer

def check_word(xy,expected_energy,model,original):
    n=model['n'];Q=model['Q'];assert len(xy)==n
    x=[int(a[0]) for a in xy];y=[int(a[1]) for a in xy]
    assert any(x)
    hx=convolution(model['H'],x)
    assert all((y[i]-hx[i])%Q==0 for i in range(n))
    k=[(y[i]-hx[i])//Q for i in range(n)];word=x+k
    value=sum(word[i]*int(original['G'][i][j])*word[j] for i in range(2*n) for j in range(2*n))
    direct=sum((x[i]+(x[i-1] if i else -x[-1]))**2+(x[i]+y[i])**2+y[i]**2 for i in range(n))
    assert value==direct==expected_energy and value<=30
    return word

def rejected(call):
    try:call()
    except (AssertionError,KeyError,ValueError):return True
    raise AssertionError('corrupted record was accepted')

def check_anchors(records,model,histogram,complete=True):
    assert len(records)==10 if complete else len(records)<=10
    indices=[a['index'] for a in records]
    assert indices==sorted(set(indices))
    assert sum(v for k,v in histogram.items() if int(k)<=30)==10
    result=set()
    handles=[(OLD/'run'/f'pass_{k}.u16').open('rb') for k in range(1,5)]
    try:
        for record in records:
            index=record['index'];assert 0<=index<model['M']*model['P']
            values=[0]
            for f in handles:
                f.seek(2*index);values.append(struct.unpack('<H',f.read(2))[0])
            differences=[values[k]-values[k-1] for k in range(1,5)]
            assert record['values']==values and record['differences']==differences
            assert max(differences)<=30 and values[1]<=44
            result.add(decode(index,model))
    finally:
        for f in handles:f.close()
    assert len(result)==len(records)
    return result

def check_actions(actions,edges,anchors,model):
    Q=model['Q'];signed=anchors|{negative(a,Q) for a in anchors}
    wanted=set()
    for state in signed:
        if state in anchors:wanted.update((encode(state,model),x) for x in range(1,8))
        if negative(state,Q) in anchors:wanted.update((encode(state,model),x) for x in range(-7,0))
    assert len(actions)==len(wanted)==140
    keys=[(a['start'],a['x']) for a in actions]
    assert keys==sorted(wanted)
    expected_edges=[]
    for ai,action in enumerate(actions):
        current=decode(action['start'],model);cumulative=0;retained=[]
        assert len(action['steps'])==16
        for j,step in enumerate(action['steps']):
            x=action['x'] if j==0 else 0
            nxt,cost,y=direct_transition(current,x,model);cumulative+=cost
            expected=dict(start=encode(current,model),end=encode(nxt,model),x=x,y=y,cost=cost,cumulative=cumulative)
            for key,value in expected.items():assert step[key]==value,key
            if nxt in signed and cumulative<=30:
                retained.append(j+1)
                expected_edges.append(dict(action=ai,start=action['start'],end=encode(nxt,model),length=j+1,cost=cumulative))
            current=nxt
        assert action['retained_lengths']==retained
    assert edges==expected_edges
    return signed

def bindings():
    for directory in (HERE,OLD,GAP):
        freeze=load(directory/'freeze.json')
        for name,digest in freeze['hashes'].items():assert sha(directory/name)==digest,name
    old=load(OLD/'run/results.json');verified=load(OLD/'run/independent_results.json')
    gap=load(GAP/'run/result.json');data=load(OLD/'input.json')
    assert verified['status']=='PASS' and verified['results_sha256']==sha(OLD/'run/results.json')
    assert verified['freeze_sha256']==sha(OLD/'freeze.json')
    assert gap['status']=='PASS' and gap['freeze_sha256']==sha(GAP/'freeze.json')
    assert gap['source_result_sha256']==sha(OLD/'run/results.json')
    assert gap['source_independent_sha256']==sha(OLD/'run/independent_results.json')
    assert gap['combined_lower_bound']==30 and gap['cap']==44 and gap['incumbent']==45
    assert sum(v for k,v in gap['histogram'].items() if int(k)<=30)==10
    assert old['arrays']==verified['arrays'] and len(old['passes'])==4
    for k,rec in enumerate(old['passes'],1):
        assert rec['pass']==k and rec['array']==f'pass_{k}.u16'
        item=next(a for a in old['arrays'] if a['name']==rec['array'])
        assert item['sha256']==rec['array_sha256'] and item['bytes']==2*rec['entries']
        assert (OLD/'run'/rec['array']).stat().st_size==item['bytes']
    model=old['preparation']
    assert (model['n'],model['Q'],model['D'],model['X'],model['P'],model['cap'],model['incumbent'])==(16,8,6,9,19,44,45)
    # Recheck the original physical metric and row; no fresh basis or search.
    n=model['n'];H=model['H'];Q=model['Q'];features=[]
    for i in range(n):
        features.append([int(i==j)+int(i==j+1)-int(i==0 and j==n-1) for j in range(n)]+[0]*n)
    for i in range(n):
        row=[H[(i-j)%n]*(1 if i>=j else -1) for j in range(n)]
        features.append([row[j]+int(i==j) for j in range(n)]+[Q*int(i==j) for j in range(n)])
    for i in range(n):
        features.append([H[(i-j)%n]*(1 if i>=j else -1) for j in range(n)]+[Q*int(i==j) for j in range(n)])
    G=data['input']['G']
    assert all(sum(row[i]*row[j] for row in features)==int(G[i][j]) for i in range(2*n) for j in range(2*n))
    expected=dict(original_input=sha(OLD/'input.json'),bellman_results=sha(OLD/'run/results.json'),
                  bellman_independent=sha(OLD/'run/independent_results.json'),gap_result=sha(GAP/'run/result.json'))
    return data,model,gap,expected

def check_start(rec,actions,edges,anchors,model,deadline):
    start=decode(rec['start'],model)
    assert start in anchors and rec['terminal']==encode(negative(start,model['Q']),model)
    direct=single_digit_dp(start,anchors,model,30,deadline)
    assert rec['cost']==direct['energy']
    assert len(rec['layers'])==17
    for length,rows in enumerate(rec['layers']):
        assert [dict(state=r['state'],cost=r['cost']) for r in rows]==direct['anchor_entries'][length]
    # Producer instrumentation is checked separately; the minima above came
    # from the independent one-digit computation, not this edge bookkeeping.
    adj={encode(a,model):[] for a in anchors|{negative(a,model['Q']) for a in anchors}}
    for ei,e in enumerate(edges):adj[e['start']].append(ei)
    counters=dict(attempts=0,length_rejects=0,first_sign_rejects=0,cost_rejects=0,updates=0,ties=0,dominated=0)
    acquired={(0,rec['start']):(0,None,None,None)}
    for length in range(16):
        for row in rec['layers'][length]:
            state=row['state'];cost=row['cost']
            for eid in adj[state]:
                counters['attempts']+=1;e=edges[eid];nxt=length+e['length']
                if nxt>16:counters['length_rejects']+=1;continue
                if length==0 and actions[e['action']]['x']<0:counters['first_sign_rejects']+=1;continue
                value=cost+e['cost']
                if value>30:counters['cost_rejects']+=1;continue
                key=(nxt,e['end']);old=acquired.get(key)
                if old is None or value<old[0]:
                    acquired[key]=(value,eid,length,state);counters['updates']+=1
                elif value==old[0]:counters['ties']+=1
                else:counters['dominated']+=1
    assert rec['counts']==counters
    written={}
    for length,rows in enumerate(rec['layers']):
        for row in rows:
            written[(length,row['state'])]=(row['cost'],row['edge'],row['previous_length'],row['previous_state'])
    assert written==acquired
    path=[]
    if rec['cost'] is not None:
        length=16;state=rec['terminal']
        while length:
            value,eid,previous,previous_state=acquired[(length,state)]
            path.append(eid);length,state=previous,previous_state
        assert state==rec['start'];path.reverse()
    assert rec['path']==path
    return direct

def check_work(rec,model):
    w=rec['work'];assert w['boundary_indices']==model['M']*model['P']
    assert len(rec['anchors'])<=w['gate_states']<=w['boundary_indices']
    assert w['value_reads']==w['boundary_indices']+3*w['gate_states']
    actions=rec['actions'];edges=rec['edges'];nodes={r['index'] for r in rec['nodes']}
    endpoint=cost=both=0
    for a in actions:
        for s in a['steps']:
            ep=s['end'] not in nodes;dear=s['cumulative']>30
            endpoint+=ep;cost+=dear;both+=ep and dear
    assert w['signed_actions']==len(actions)==140
    assert w['prefix_steps']==sum(len(a['steps']) for a in actions)==2240
    assert w['retained_edges']==len(edges)
    assert (w['endpoint_rejections'],w['cost_rejections'],w['both_rejections'])==(endpoint,cost,both)
    assert w['prefix_steps']-endpoint-cost+both==len(edges)

def require_equal(a,b):
    assert a==b

def main():
    begin=time.perf_counter();deadline=begin+18
    out=Path(sys.argv[1]);destination=out/'independent_results.json';assert not destination.exists()
    data,model,gap,source=bindings();summary=load(out/'results.json')
    wrapper=summary.get('record');rec=wrapper.get('result') if wrapper and not wrapper.get('malformed') else None
    checkpoint=summary.get('checkpoint')
    if rec is None and checkpoint and not checkpoint.get('malformed'):rec=checkpoint
    if rec is None:
        publish(destination,dict(status='PARTIAL',reason='No readable completed record or checkpoint',
                                 results_sha256=sha(out/'results.json'),seconds=time.perf_counter()-begin))
        return
    assert rec['source']==source and rec['threshold']==30
    assert rec['global_lower_bound']>=30 and rec['upper_bound']<=45
    if wrapper and wrapper.get('result') is not None:assert checkpoint==wrapper['result']
    complete=bool(rec['complete'])
    anchors=check_anchors(rec['anchors'],model,gap['histogram'],complete=complete or 'nodes' in rec)
    replays=[];corruptions=[]
    if 'nodes' in rec:
        signed=anchors|{negative(a,model['Q']) for a in anchors}
        expected_nodes=[]
        for state in sorted(signed,key=lambda a:encode(a,model)):
            expected_nodes.append(dict(index=encode(state,model),negative=encode(negative(state,model['Q']),model),
                                       residues=list(state[:-1]),p=state[-1],positive=state in anchors,
                                       negative_action=negative(state,model['Q']) in anchors))
        assert rec['nodes']==expected_nodes
    if 'actions' in rec:
        signed=check_actions(rec['actions'],rec['edges'],anchors,model)
        check_work(rec,model)
        starts=rec['starts'];expected_starts=sorted(encode(a,model) for a in anchors)
        assert [r['start'] for r in starts]==expected_starts[:len(starts)]
        if complete:assert len(starts)==10
        for record in starts:
            replays.append(check_start(record,rec['actions'],rec['edges'],anchors,model,deadline))
    else:
        assert not complete
    if complete:
        assert rec['stage']=='complete'
        successes=[(r['cost'],r['start'],r['path']) for r in rec['starts'] if r['cost'] is not None]
        assert rec['threshold_excluded']==(not successes)
        if successes:
            cost,start,path=min(successes,key=lambda a:a[:2]);assert cost>=30
            assert rec['status']=='EXACT' and rec['minimum']==rec['upper_bound']==cost==30
            assert rec['global_lower_bound']==30
            w=rec['witness'];assert (w['energy'],w['start'],w['path'])==(cost,start,path)
            trace=[]
            for eid in path:
                e=rec['edges'][eid];trace+=rec['actions'][e['action']]['steps'][:e['length']]
            assert trace==w['trace'] and len(trace)==16 and trace[0]['x']>0
            assert trace[0]['start']==start and trace[-1]['end']==encode(negative(decode(start,model),model['Q']),model)
            assert all(a['end']==b['start'] for a,b in zip(trace,trace[1:]))
            xy=[[a['x'],a['y']] for a in trace]
            assert w['x']==[a[0] for a in xy] and w['y']==[a[1] for a in xy]
            assert w['original_word']==check_word(xy,cost,model,data['input'])
        else:
            assert rec['status']=='UNKNOWN' and rec['global_lower_bound']==31 and rec['upper_bound']==45
            assert 'minimum' not in rec and 'witness' not in rec
        for r in replays:
            if r['energy'] is not None:check_word(r['xy'],r['energy'],model,data['input'])
        bad=copy.deepcopy(rec['anchors']);bad[0]['values'][1]+=1
        corruptions.append(rejected(lambda:check_anchors(bad,model,gap['histogram'])))
        bad_actions=copy.deepcopy(rec['actions']);bad_actions[0]['steps'][0]['cost']+=1
        corruptions.append(rejected(lambda:check_actions(bad_actions,rec['edges'],anchors,model)))
        bad_cost=0 if rec['starts'][0]['cost'] is None else rec['starts'][0]['cost']+1
        corruptions.append(rejected(lambda:require_equal(bad_cost,replays[0]['energy'])))
    else:
        assert rec['status']=='UNKNOWN' and rec['global_lower_bound']==30 and rec['upper_bound']==45
        assert not rec.get('threshold_excluded') and 'minimum' not in rec
    old_word=model['witness'];G=data['input']['G']
    assert any(old_word) and sum(old_word[i]*int(G[i][j])*old_word[j] for i in range(32) for j in range(32))==45
    passed=bool(complete and wrapper and wrapper.get('process_status')=='PASS' and not summary['worker']['timed_out'])
    report=dict(status='PASS' if passed else 'PARTIAL',complete=complete,result_status=rec['status'],
                global_lower_bound=rec['global_lower_bound'],upper_bound=rec['upper_bound'],
                minimum=rec.get('minimum'),anchors_verified=len(anchors),anchor_value_reads=4*len(anchors),
                additional_corruption_value_reads=4 if complete else 0,
                signed_actions_checked=len(rec.get('actions',[])),prefixes_checked=sum(len(a['steps']) for a in rec.get('actions',[])),
                independent_start_replays=replays,corruptions_rejected=sum(corruptions),
                acquisition_count_scope='Boundary/value-read counts obey their identities; gate_states is producer instrumentation, not a second full scan.',
                results_sha256=sha(out/'results.json'),freeze_sha256=sha(HERE/'freeze.json'),source=source,
                seconds=time.perf_counter()-begin)
    publish(destination,report)
    print(json.dumps({k:report[k] for k in ('status','result_status','global_lower_bound','upper_bound','corruptions_rejected','seconds')}))

if __name__=='__main__':main()
