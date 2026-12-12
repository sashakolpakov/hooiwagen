"""Threshold30 macrograph acquisition and exact twisted-closure readout."""
from array import array
import hashlib,json,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'coupled-bellman-potentials';GAP=HERE.parent/'coupled-bellman-gap-cover'
class Budget(Exception):pass
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify_manifest(directory):
    manifest=read(directory/'freeze.json')
    for name,digest in manifest['hashes'].items():assert sha(directory/name)==digest,name
    return manifest
def source():
    verify_manifest(HERE);verify_manifest(OLD);verify_manifest(GAP)
    data=read(OLD/'input.json');saved=read(OLD/'run/results.json');verified=read(OLD/'run/independent_results.json');gap=read(GAP/'run/result.json')
    assert verified['status']=='PASS' and verified['results_sha256']==sha(OLD/'run/results.json')
    assert gap['status']=='PASS' and gap['source_result_sha256']==sha(OLD/'run/results.json') and gap['source_independent_sha256']==sha(OLD/'run/independent_results.json')
    assert gap['combined_lower_bound']==30 and gap['cap']==44 and sum(v for k,v in gap['histogram'].items() if int(k)<=30)==10
    prep=saved['preparation'];assert prep['n']==16 and prep['Q']==8 and prep['D']==6 and prep['P']==19 and prep['X']==9
    assert prep['incumbent']==45 and saved['arrays']==verified['arrays']
    bindings=dict(original_input=sha(OLD/'input.json'),bellman_results=sha(OLD/'run/results.json'),bellman_independent=sha(OLD/'run/independent_results.json'),gap_result=sha(GAP/'run/result.json'))
    return data,prep,saved,gap,bindings
def solve(checkpoint,deadline):
    started=time.perf_counter();data,prep,saved,gap,bindings=source();Q,D,P,X=prep['Q'],prep['D'],prep['P'],prep['X'];n=prep['n'];U,V=prep['U_coeff'],prep['V_coeff']
    record=dict(status='UNKNOWN',complete=False,stage='acquiring',threshold=30,global_lower_bound=30,upper_bound=45,source=bindings,
                work=dict(boundary_indices=0,gate_states=0,value_reads=0,signed_actions=0,prefix_steps=0,retained_edges=0,endpoint_rejections=0,cost_rejections=0,both_rejections=0),anchors=[])
    def checktime():
        if time.perf_counter()>deadline:raise Budget('producer deadline')
    def mark():record['seconds']=time.perf_counter()-started;checkpoint(record)
    mark()
    try:
        potentials=[];count=prep['M']*P
        for k,meta in enumerate(saved['passes'],1):
            raw=(OLD/'run'/meta['array']).read_bytes();assert hashlib.sha256(raw).hexdigest()==meta['array_sha256'] and len(raw)==2*count
            a=array('H');assert a.itemsize==2;a.frombytes(raw)
            if sys.byteorder!='little':a.byteswap()
            potentials.append(a);checktime()
        assert len(potentials)==4;del raw
        h1,h2,h3,h4=potentials
        for index in range(count):
            if index%65536==0:checktime()
            a=int(h1[index]);record['work']['boundary_indices']+=1;record['work']['value_reads']+=1
            if a>30:continue
            record['work']['gate_states']+=1;record['work']['value_reads']+=3
            b=int(h2[index]);c=int(h3[index]);d=int(h4[index]);diff=[a,b-a,c-b,d-c]
            if max(diff)<=30:record['anchors'].append(dict(index=index,values=[0,a,b,c,d],differences=diff))
        assert len(record['anchors'])==10;T={a['index'] for a in record['anchors']}
        def decode(index):
            z=index//P;digits=[]
            for _ in range(D):digits.append(z%Q);z//=Q
            return digits,index%P-X
        def encode(s,p):return sum(v*Q**j for j,v in enumerate(s))*P+p+X
        def negative(index):
            s,p=decode(index);return encode([(-z)%Q for z in s],-p)
        W=T|{negative(u) for u in T}
        record['nodes']=[dict(index=u,negative=negative(u),residues=decode(u)[0],p=decode(u)[1],positive=u in T,negative_action=negative(u) in T) for u in sorted(W)]
        record['stage']='anchors_complete';mark();del potentials,h1,h2,h3,h4
        def step(index,x):
            s,p=decode(index);d=((1+2*V[0])*x-2*s[0]+Q)%(2*Q)-Q;assert (d-x)%2==0
            y=(d-x)//2;cost=(x+p)**2+(x*x+d*d)//2
            ns=[((s[r+1] if r+1<D else 0)-U[r+1]*s[0]+(V[0]*U[r+1]-V[r+1])*x)%Q for r in range(D)]
            return dict(start=index,end=encode(ns,x),x=x,y=y,cost=cost)
        actions=[];edges=[];adj={u:[] for u in W}
        for u in sorted(W):
            for x in list(range(-7,0))+list(range(1,8)):
                if (x>0 and u not in T) or (x<0 and negative(u) not in T):continue
                checktime();action=dict(start=u,x=x,steps=[],retained_lengths=[]);state=u;total=0;aid=len(actions);record['work']['signed_actions']+=1
                for length in range(1,17):
                    st=step(state,x if length==1 else 0);state=st['end'];total+=st['cost'];st['cumulative']=total;action['steps'].append(st);record['work']['prefix_steps']+=1
                    endpoint=state in W;affordable=total<=30
                    record['work']['endpoint_rejections']+=not endpoint;record['work']['cost_rejections']+=not affordable;record['work']['both_rejections']+=(not endpoint and not affordable)
                    if endpoint and affordable:
                        eid=len(edges);edges.append(dict(action=aid,start=u,end=state,length=length,cost=total));adj[u].append(eid);action['retained_lengths'].append(length);record['work']['retained_edges']+=1
                actions.append(action)
        assert record['work']['signed_actions']==140 and record['work']['prefix_steps']==2240
        record.update(actions=actions,edges=edges,stage='macrograph_complete',starts=[]);mark();best=None
        for start in sorted(T):
            checktime();layers=[{} for _ in range(17)];layers[0][start]=(0,None,None,None)
            counts=dict(attempts=0,length_rejects=0,first_sign_rejects=0,cost_rejects=0,updates=0,ties=0,dominated=0)
            for length in range(16):
                for state in sorted(layers[length]):
                    cost=layers[length][state][0]
                    for eid in adj[state]:
                        counts['attempts']+=1;e=edges[eid];end_length=length+e['length']
                        if end_length>16:counts['length_rejects']+=1;continue
                        if length==0 and actions[e['action']]['x']<0:counts['first_sign_rejects']+=1;continue
                        value=cost+e['cost']
                        if value>30:counts['cost_rejects']+=1;continue
                        old=layers[end_length].get(e['end'])
                        if old is None or value<old[0]:layers[end_length][e['end']]=(value,eid,length,state);counts['updates']+=1
                        elif value==old[0]:counts['ties']+=1
                        else:counts['dominated']+=1
            terminal=negative(start);end=layers[16].get(terminal);path=[]
            if end is not None:
                length=16;state=terminal
                while length:
                    value,eid,previous,previous_state=layers[length][state];path.append(eid);length,state=previous,previous_state
                path.reverse();candidate=(end[0],start,path)
                if best is None or candidate[:2]<best[:2]:best=candidate
            table=[[dict(state=state,cost=value[0],edge=value[1],previous_length=value[2],previous_state=value[3]) for state,value in sorted(layer.items())] for layer in layers]
            record['starts'].append(dict(start=start,terminal=terminal,cost=end[0] if end is not None else None,path=path,layers=table,counts=counts))
            record['stage']='closure_in_progress';mark()
        record.update(complete=True,stage='complete',threshold_excluded=best is None)
        if best is None:record['global_lower_bound']=31
        else:
            cost,start,path=best;trace=[]
            for eid in path:e=edges[eid];trace.extend(actions[e['action']]['steps'][:e['length']])
            assert len(trace)==16 and trace[0]['start']==start and trace[-1]['end']==negative(start)
            assert all(a['end']==b['start'] for a,b in zip(trace,trace[1:]))
            x=[s['x'] for s in trace];y=[s['y'] for s in trace];H=prep['H'];hx=[sum(H[(i-j)%n]*(1 if i>=j else -1)*x[j] for j in range(n)) for i in range(n)]
            assert all((a-b)%Q==0 for a,b in zip(y,hx));word=x+[(a-b)//Q for a,b in zip(y,hx)];G=[[int(v) for v in row] for row in data['input']['G']]
            energy=sum(word[i]*G[i][j]*word[j] for i in range(2*n) for j in range(2*n))
            assert energy==cost==sum(s['cost'] for s in trace) and any(word) and x[0]>0
            record['witness']=dict(start=start,path=path,x=x,y=y,original_word=word,energy=energy,trace=trace)
            record.update(status='EXACT' if cost==30 else 'INCONSISTENCY',minimum=cost,upper_bound=cost)
        mark();return record
    except Budget as e:record['budget']=str(e);mark();return record
