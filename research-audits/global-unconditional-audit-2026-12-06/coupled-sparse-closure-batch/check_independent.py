#!/usr/bin/env python3
"""Fresh one-digit validation of the fixed threshold31/32 batch.

No producer imports, old mains, or full checker array scan.
"""
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import struct
import sys
import time

sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'coupled-bellman-potentials'
GAP=HERE.parent/'coupled-bellman-gap-cover'
PRIOR=HERE.parent/'coupled-sparse-anchor-closure'
EDGE=struct.Struct('<IbBIH')
PREFIX=struct.Struct('<IbBIIB')

class Budget(Exception):pass

def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def publish(p,value):
    temp=p.with_name(p.name+'.tmp.'+str(os.getpid()))
    with temp.open('x') as f:
        json.dump(value,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(temp,p);temp.unlink()

def decode(index,m):
    residue,p=divmod(index,m['P']);s=[]
    for _ in range(m['D']):s.append(residue%m['Q']);residue//=m['Q']
    assert residue==0
    return tuple(s)+(p-m['X'],)

def encode(s,m):
    assert len(s)==m['D']+1 and -m['X']<=s[-1]<=m['X']
    assert all(0<=a<m['Q'] for a in s[:-1])
    return sum(a*m['Q']**j for j,a in enumerate(s[:-1]))*m['P']+s[-1]+m['X']

def negative(s,m):return tuple((-a)%m['Q'] for a in s[:-1])+(-s[-1],)

def step(s,x,m):
    Q=m['Q'];r=(m['V_coeff'][0]*x-s[0])%Q
    k=(-x-2*r)//(2*Q)
    y=min((r+k*Q,r+(k+1)*Q),key=lambda y:((x+y)**2+y*y,y))
    assert (s[0]+y-m['V_coeff'][0]*x)%Q==0
    nxt=tuple(((s[j+1] if j+1<m['D'] else 0)+m['U_coeff'][j+1]*y-m['V_coeff'][j+1]*x)%Q for j in range(m['D']))+(x,)
    return nxt,(s[-1]+x)**2+(x+y)**2+y*y,y

def convolution(a,b):
    n=len(a);out=[0]*n
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[(i+j)%n]+=x*y*(1 if i+j<n else -1)
    return out

def check_word(x,y,energy,m,original):
    n=m['n'];assert len(x)==len(y)==n and any(x) and x[0]>0
    assert all(type(a) is int for a in x+y)
    hx=convolution(m['H'],x);Q=m['Q']
    assert all((y[i]-hx[i])%Q==0 for i in range(n))
    word=x+[(y[i]-hx[i])//Q for i in range(n)]
    gram=sum(word[i]*int(original['G'][i][j])*word[j] for i in range(2*n) for j in range(2*n))
    physical=sum((x[i]+(x[i-1] if i else -x[-1]))**2+(x[i]+y[i])**2+y[i]**2 for i in range(n))
    assert gram==physical==energy
    return word

def one_digit(start,anchors,nodes,T,m,work,deadline):
    """Return all anchor costs; intermediate states need not be anchors."""
    node_column={s:i for i,s in enumerate(nodes)};width=len(nodes)
    table=bytearray([255])*((m['n']+1)*width)
    table[node_column[start]]=0;current={start:0};X=math.isqrt(2*T)
    counts=dict(attempts=0,accepted=0,updates=0,state_layers=0,maximum_layer=1)
    for layer in range(m['n']):
        if time.perf_counter()>deadline:raise Budget('checker deadline')
        following={}
        for state in sorted(current):
            if layer==0:choices=range(1,X+1)
            else:
                choices=[0]
                if state in anchors:choices+=list(range(1,X+1))
                if negative(state,m) in anchors:choices+=list(range(-X,0))
            for x in choices:
                work['digit_attempts']+=1;counts['attempts']+=1
                if work['digit_attempts']>10_000_000:raise Budget('checker action cap')
                if work['digit_attempts']%1024==0 and time.perf_counter()>deadline:raise Budget('checker deadline')
                nxt,cost,y=step(state,x,m);value=current[state]+cost
                if value>T:continue
                counts['accepted']+=1
                if nxt not in following or value<following[nxt]:following[nxt]=value;counts['updates']+=1
        current=following;counts['state_layers']+=len(current)
        counts['maximum_layer']=max(counts['maximum_layer'],len(current))
        for state,value in current.items():
            column=node_column.get(state)
            if column is not None:table[(layer+1)*width+column]=value
    return bytes(table),current.get(negative(start,m)),counts

def verify_anchors(records,m,histogram,T):
    expected=sum(v for k,v in histogram.items() if int(k)<=T)
    assert len(records)==expected
    indices=[r['index'] for r in records];assert indices==sorted(set(indices))
    files=[(OLD/'run'/f'pass_{k}.u16').open('rb') for k in range(1,5)]
    decoded={}
    try:
        for record in records:
            index=record['index'];assert 0<=index<m['M']*m['P'];values=[0]
            for f in files:f.seek(2*index);values.append(struct.unpack('<H',f.read(2))[0])
            differences=[values[i]-values[i-1] for i in range(1,5)]
            assert record['values']==values and record['differences']==differences
            maximum=max(differences);assert maximum<=T and record['gap']==maximum
            decoded[index]=(decode(index,m),maximum)
    finally:
        for f in files:f.close()
    return decoded

def independently_build(anchors,nodes,T,m,work,deadline):
    X=math.isqrt(2*T);node_set=set(nodes);digest=hashlib.sha256();edge_bytes=bytearray();edges=[]
    counts=dict(actions=0,prefixes=0,endpoint_rejections=0,cost_rejections=0,both_rejections=0,retained_edges=0)
    for initial in nodes:
        index=encode(initial,m)
        for x in range(-X,X+1):
            if x==0 or (x>0 and initial not in anchors) or (x<0 and negative(initial,m) not in anchors):continue
            counts['actions']+=1;state=initial;total=0
            for length in range(1,m['n']+1):
                if time.perf_counter()>deadline:raise Budget('checker prefix deadline')
                state,cost,y=step(state,x if length==1 else 0,m);total+=cost
                ep=state in node_set;ok=total<=T;flags=int(ep)+2*int(ok)
                digest.update(PREFIX.pack(index,x,length,encode(state,m),total,flags))
                counts['prefixes']+=1;work['prefix_steps']+=1
                counts['endpoint_rejections']+=not ep;counts['cost_rejections']+=not ok;counts['both_rejections']+=not ep and not ok
                if ep and ok:
                    edge=(index,x,length,encode(state,m),total);edges.append(edge)
                    edge_bytes.extend(EDGE.pack(*edge));counts['retained_edges']+=1
    return bytes(edge_bytes),edges,digest.hexdigest(),counts

def reject(call):
    try:call()
    except (AssertionError,KeyError,ValueError):return True
    raise AssertionError('corruption accepted')

def equal(a,b):assert a==b

def sources():
    for directory in (HERE,OLD,GAP,PRIOR):
        frozen=load(directory/'freeze.json')
        for name,digest in frozen['hashes'].items():assert sha(directory/name)==digest,name
    original=load(OLD/'input.json')['input'];saved=load(OLD/'run/results.json')
    checked=load(OLD/'run/independent_results.json');gap=load(GAP/'run/result.json')
    previous=load(PRIOR/'run/results.json');prior=load(PRIOR/'run/independent_results.json')
    assert checked['status']=='PASS' and checked['results_sha256']==sha(OLD/'run/results.json')
    assert checked['freeze_sha256']==sha(OLD/'freeze.json')
    assert gap['status']=='PASS' and gap['source_result_sha256']==sha(OLD/'run/results.json')
    assert gap['source_independent_sha256']==sha(OLD/'run/independent_results.json')
    assert gap['freeze_sha256']==sha(GAP/'freeze.json')
    assert prior['status']=='PASS' and prior['complete'] and prior['global_lower_bound']==31 and prior['upper_bound']==45
    assert prior['results_sha256']==sha(PRIOR/'run/results.json') and prior['freeze_sha256']==sha(PRIOR/'freeze.json')
    r=previous['record']['result'];assert r['complete'] and r['threshold_excluded'] and r['global_lower_bound']==31
    assert r['source']['original_input']==sha(OLD/'input.json') and r['source']==prior['source']
    assert saved['arrays']==checked['arrays']
    m=saved['preparation'];assert (m['n'],m['Q'],m['D'],m['P'],m['X'],m['cap'],m['incumbent'])==(16,8,6,19,9,44,45)
    assert m['M']==8**6
    for k,rec in enumerate(saved['passes'],1):
        assert rec['pass']==k and rec['array']==f'pass_{k}.u16' and rec['entries']==m['M']*m['P']
        inv=next(a for a in saved['arrays'] if a['name']==rec['array'])
        assert rec['array_sha256']==inv['sha256'] and inv['bytes']==2*rec['entries']
        assert (OLD/'run'/rec['array']).stat().st_size==inv['bytes']
        assert sha(OLD/'run'/rec['array'])==inv['sha256']
    menu=[dict(threshold=t,anchors=sum(v for k,v in gap['histogram'].items() if int(k)<=t)) for t in range(31,45)]
    for row in menu:row['admitted']=row['anchors']<=1000
    assert [r['threshold'] for r in menu if r['admitted']]==[31,32]
    paths=(OLD/'input.json',OLD/'run/results.json',OLD/'run/independent_results.json',GAP/'run/result.json',PRIOR/'run/results.json',PRIOR/'run/independent_results.json')
    binding={str(p.relative_to(HERE.parent)):sha(p) for p in paths}
    w=m['witness'];assert any(w) and sum(w[i]*int(original['G'][i][j])*w[j] for i in range(32) for j in range(32))==45
    return original,m,gap,menu,binding

def graph_check(meta,out,decoded,T,m,work,deadline):
    positive={state for state,gap in decoded.values() if gap<=T}
    ids=sorted(encode(s,m) for s in positive)
    nodes=sorted(positive|{negative(s,m) for s in positive},key=lambda s:encode(s,m))
    assert meta['threshold']==T and meta['action_bound']==math.isqrt(2*T)
    assert meta['positive']==ids and meta['nodes']==[encode(s,m) for s in nodes]
    binary,edges,digest,counts=independently_build(positive,nodes,T,m,work,deadline)
    assert meta['prefix_sha256']==digest and meta['prefix_bytes']==counts['prefixes']*PREFIX.size
    flags=[counts['both_rejections'],counts['cost_rejections']-counts['both_rejections'],
           counts['endpoint_rejections']-counts['both_rejections'],counts['retained_edges']]
    assert meta['work']==dict(actions=counts['actions'],prefixes=counts['prefixes'],retained=counts['retained_edges'],flags=flags)
    edge_record=meta['edges'];assert edge_record['file']==f'graph_{T}.edges'
    assert edge_record['bytes']==len(binary) and edge_record['sha256']==hashlib.sha256(binary).hexdigest()
    assert (out/edge_record['file']).read_bytes()==binary
    return positive,nodes,edges,counts

def macro_counts(table,nodes,edges,start,T,m,work,deadline):
    """Instrumentation only; digit recurrence independently establishes costs."""
    N=len(nodes);positions={encode(s,m):i for i,s in enumerate(nodes)}
    adj=[[] for _ in nodes]
    for u,x,length,v,cost in edges:adj[positions[u]].append((x,length,positions[v],cost))
    seen=bytearray([255])*(17*N);seen[positions[start]]=0
    counts=dict(attempts=0,length_rejects=0,first_sign_rejects=0,cost_rejects=0,updates=0,ties=0,dominated=0,processed_states=0)
    for length in range(16):
        if time.perf_counter()>deadline:raise Budget('checker counter deadline')
        for node in range(N):
            cost=table[length*N+node]
            if cost==255:continue
            assert seen[length*N+node]==cost;counts['processed_states']+=1
            for x,width,dest,extra in adj[node]:
                counts['attempts']+=1;work['macro_offers_replayed']+=1
                end=length+width
                if end>16:counts['length_rejects']+=1;continue
                if length==0 and x<0:counts['first_sign_rejects']+=1;continue
                value=cost+extra
                if value>T:counts['cost_rejects']+=1;continue
                index=end*N+dest;old=seen[index]
                if value<old:seen[index]=value;counts['updates']+=1
                elif value==old:counts['ties']+=1
                else:counts['dominated']+=1
    assert bytes(seen)==table
    return counts

def witness_check(w,start,edges,m,original):
    state=decode(start,m);xs=[];ys=[];cost=0
    for eid in w['edge_path']:
        assert 0<=eid<len(edges)
        u,x,length,v,amount=edges[eid];assert encode(state,m)==u;subtotal=0
        for j in range(length):
            xx=x if j==0 else 0;state,cc,yy=step(state,xx,m)
            xs.append(xx);ys.append(yy);cost+=cc;subtotal+=cc
        assert encode(state,m)==v and subtotal==amount
    assert state==negative(decode(start,m),m) and len(xs)==16 and xs[0]>0
    assert xs==w['x'] and ys==w['y'] and cost==w['energy']
    assert check_word(xs,ys,cost,m,original)==w['original_word']
    return cost

def main():
    begin=time.perf_counter();deadline=begin+58;out=Path(sys.argv[1])
    destination=out/'independent_results.json';assert not destination.exists()
    work=dict(digit_attempts=0,prefix_steps=0,macro_offers_replayed=0)
    reports=[];corruptions=[];lower=31;upper=45;exact=None;interrupted=None;spot_reads=0
    original,m,gap,menu,source=sources();summary=load(out/'results.json')
    wrapper=summary.get('record');record=wrapper.get('result') if wrapper and not wrapper.get('malformed') else None
    if record is None:
        checkpoint=summary.get('checkpoint')
        if checkpoint and not checkpoint.get('malformed'):record=checkpoint
    if record is None:
        report=dict(status='PARTIAL',global_lower_bound=31,upper_bound=45,minimum=None,
                    verified_starts=0,cases=[],work=work,spot_value_reads=0,corruptions_rejected=0,
                    interrupted='No readable producer result or checkpoint',source=source,
                    array_integrity_bytes_hashed=4*2*m['M']*m['P'],
                    results_sha256=sha(out/'results.json'),freeze_sha256=sha(HERE/'freeze.json'),
                    seconds=time.perf_counter()-begin)
        publish(destination,report);print(json.dumps(report));return
    assert record['source']==source and record['menu']==menu
    assert [(r['threshold'],r['anchor_count']) for r in record['cases']]==[(r['threshold'],r['anchors']) for r in menu]
    for r,expected in zip(record['cases'],menu):
        if not expected['admitted']:assert r['status']=='DECLINED_SIZE' and r['completed_starts']==0
    completed_starts=0;producer_attempts=0;scan_scope=None
    try:
        if not (out/'anchors.json').exists():raise Budget('No complete anchor acquisition')
        anchor_file=load(out/'anchors.json');Tmax=max(r['threshold'] for r in menu if r['admitted'])
        assert anchor_file['max_threshold']==Tmax
        decoded=verify_anchors(anchor_file['anchors'],m,gap['histogram'],Tmax)
        spot_reads=4*len(decoded)
        aw=anchor_file['work'];assert aw['boundary_indices']==m['M']*m['P']
        assert len(decoded)<=aw['gate_states']<=aw['boundary_indices']
        assert aw['anchors_found']==len(decoded) and aw['value_reads']==aw['boundary_indices']+3*aw['gate_states']
        scan_scope='Gate count is producer instrumentation; identities checked. Completeness uses spot values and the sealed histogram, not a second value scan.'
        if 'anchors_sha256' in record:assert record['anchors_sha256']==sha(out/'anchors.json')
        if 'anchor_union_count' in record:assert record['anchor_union_count']==len(decoded)
        for proposal,row in zip(menu,record['cases']):
            if not proposal['admitted']:continue
            T=proposal['threshold'];graph_path=out/f'graph_{T}.json'
            if not graph_path.exists():
                assert row['completed_starts']==0
                continue
            assert exact is None and lower==T
            meta=load(graph_path)
            anchors,nodes,edges,counts=graph_check(meta,out,decoded,T,m,work,deadline)
            assert len(anchors)==proposal['anchors']
            if 'graph_sha256' in row:
                assert row['graph_sha256']==sha(graph_path) and row['graph_file']==graph_path.name
                assert row['graph_work']==meta['work'] and row['nodes']==len(nodes) and row['edges']==len(edges)
            start_ids=sorted(encode(s,m) for s in anchors)
            paths=sorted(out.glob(f't{T}_s*.json'));assert len(paths)<=len(start_ids)
            case=dict(threshold=T,anchors=len(anchors),nodes=len(nodes),edges=len(edges),prefix_work=counts,starts=[])
            reports.append(case);found=None;sum_counts={}
            for ordinal,path in enumerate(paths):
                assert path.name==f't{T}_s{ordinal:04}.json'
                if time.perf_counter()>deadline:raise Budget('checker deadline')
                rec=load(path);start=start_ids[ordinal]
                assert rec['complete'] and rec['threshold']==T and rec['ordinal']==ordinal and rec['start']==start
                assert rec['terminal']==encode(negative(decode(start,m),m),m)
                assert rec['node_count']==len(nodes) and rec['graph_sha256']==sha(graph_path)
                binding=rec['table'];assert binding['file']==f't{T}_s{ordinal:04}.u8'
                table=(out/binding['file']).read_bytes()
                assert len(table)==binding['bytes']==17*len(nodes) and hashlib.sha256(table).hexdigest()==binding['sha256']
                assert all(x==255 or x<=T for x in table)
                expected,terminal,digit_work=one_digit(decode(start,m),anchors,nodes,T,m,work,deadline)
                assert table==expected and rec['terminal_cost']==terminal
                N=len(nodes);finite=[sum(x!=255 for x in table[j*N:(j+1)*N]) for j in range(17)]
                assert finite==rec['layer_finite_counts']
                actual_counts=macro_counts(table,nodes,edges,start,T,m,work,deadline)
                assert actual_counts==rec['work'];producer_attempts+=actual_counts['attempts']
                for k,v in actual_counts.items():sum_counts[k]=sum_counts.get(k,0)+v
                case['starts'].append(dict(ordinal=ordinal,start=start,terminal_cost=terminal,digit_work=digit_work,
                                           finite_anchor_counts=finite,table_sha256=binding['sha256']))
                completed_starts+=1
                if not corruptions:
                    bad=copy.deepcopy(anchor_file['anchors']);bad[0]['values'][1]+=1
                    corruptions.append(reject(lambda:verify_anchors(bad,m,gap['histogram'],Tmax)));spot_reads+=4
                    correct_edges=(out/meta['edges']['file']).read_bytes();bad_edges=bytearray(correct_edges)
                    if bad_edges:bad_edges[10]^=1
                    else:bad_edges.extend(EDGE.pack(start,1,1,start,0))
                    corruptions.append(reject(lambda:equal(bytes(bad_edges),correct_edges)))
                    bad_table=bytearray(table);bad_table[0]^=1
                    corruptions.append(reject(lambda:equal(bytes(bad_table),expected)))
                if terminal is not None:
                    assert 'witness' in rec and witness_check(rec['witness'],start,edges,m,original)==terminal
                    assert terminal==T and lower==T
                    assert ordinal==len(paths)-1
                    upper=terminal;exact=T;found=path.name
                else:assert 'witness' not in rec
            assert row['completed_starts']<=len(paths)
            if record['complete']:assert row['completed_starts']==len(paths)
            if row['completed_starts']==len(paths) and 'work' in row:assert row['work']==sum_counts
            if found:
                assert row['status']=='WITNESS' and record['witness_record']==found
                case['outcome']='EXACT';case['witness_record']=found
            elif len(paths)==len(start_ids):
                lower=T+1;case['outcome']='EXCLUDED'
                if record['complete']:assert row['status']=='EXCLUDED'
            else:
                case['outcome']='PARTIAL'
                assert row['status']!='EXCLUDED'
            if exact is not None:
                for later in record['cases']:
                    if later['threshold']>T and later['anchor_count']<=1000:assert later['status']=='NOT_NEEDED_EXACT'
        assert record['global_lower_bound']<=lower and record['upper_bound']>=upper
        if record['complete']:
            assert record['global_lower_bound']==lower and record['upper_bound']==upper
            assert (record['status']=='EXACT')==(exact is not None)
            if exact is not None:assert record['minimum']==exact
            else:assert lower==33 and 'minimum' not in record
        total=record.get('total_work',{})
        if total:
            assert producer_attempts<=total['macroedges_processed']<=total['macroedge_attempts']<=10_000_001
            assert total['macroedge_attempts']-total['macroedges_processed'] in (0,1)
            if record['complete']:assert producer_attempts==total['macroedges_processed']==total['macroedge_attempts']
    except Budget as error:
        interrupted=str(error)
    good=bool(interrupted is None and record['complete'] and wrapper and wrapper.get('process_status')=='PASS' and not summary['worker']['timed_out'])
    report=dict(status='PASS' if good else 'PARTIAL',global_lower_bound=lower,upper_bound=upper,minimum=exact,
                verified_starts=completed_starts,cases=reports,work=work,spot_value_reads=spot_reads,
                corruptions_rejected=sum(corruptions),interrupted=interrupted,acquisition_count_scope=scan_scope,
                array_integrity_bytes_hashed=4*2*m['M']*m['P'],
                results_sha256=sha(out/'results.json'),freeze_sha256=sha(HERE/'freeze.json'),source=source,
                seconds=time.perf_counter()-begin)
    publish(destination,report)
    print(json.dumps({k:report[k] for k in ('status','global_lower_bound','upper_bound','minimum','verified_starts','corruptions_rejected','seconds')}))

if __name__=='__main__':main()
