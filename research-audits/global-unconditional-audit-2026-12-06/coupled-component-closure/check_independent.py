#!/usr/bin/env python3
"""Independent component certificate and one-digit closure verifier."""
import copy
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import time

HERE=Path(__file__).resolve().parent
BATCH=HERE.parent/'coupled-sparse-closure-batch'

class Budget(Exception):pass

def load(path):return json.loads(path.read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def save(path,value):
    tmp=path.with_name(path.name+'.tmp.'+str(os.getpid()))
    with tmp.open('x') as f:
        json.dump(value,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.link(tmp,path);tmp.unlink()

def old_checker():
    spec=importlib.util.spec_from_file_location('pinned_independent_batch_checker',BATCH/'check_independent.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module

def strongly_connected(adjacency):
    """Iterative Tarjan, separate from producer Kosaraju and tree proofs."""
    n=len(adjacency);index=[-1]*n;low=[0]*n;active=[False]*n;stack=[];counter=0;parts=[]
    for root in range(n):
        if index[root]>=0:continue
        index[root]=low[root]=counter;counter+=1;stack.append(root);active[root]=True
        frames=[[root,0]]
        while frames:
            u,j=frames[-1]
            if j<len(adjacency[u]):
                v=adjacency[u][j];frames[-1][1]+=1
                if index[v]<0:
                    index[v]=low[v]=counter;counter+=1;stack.append(v);active[v]=True
                    frames.append([v,0])
                elif active[v]:low[u]=min(low[u],index[v])
            else:
                frames.pop()
                if low[u]==index[u]:
                    component=[]
                    while True:
                        v=stack.pop();active[v]=False;component.append(v)
                        if v==u:break
                    parts.append(sorted(component))
                if frames:
                    parent=frames[-1][0];low[parent]=min(low[parent],low[u])
    assert counter==n and not stack
    return sorted(parts,key=lambda a:a[0])

def components_check(record,graph,edges,m,b):
    nodes=graph['nodes'];N=len(nodes);position={u:i for i,u in enumerate(nodes)}
    assert record['nodes']==nodes and len(position)==N
    adjacency=[[] for _ in nodes];pairs=[]
    for u,x,length,v,cost in edges:
        assert x and length>0 and cost>0
        a,c=position[u],position[v];adjacency[a].append(c);pairs.append((a,c))
    parts=strongly_connected(adjacency);labels=[-1]*N
    for i,part in enumerate(parts):
        for v in part:labels[v]=i
    assert record['labels']==labels and len(record['components'])==len(parts)
    negative=[position[b.encode(b.negative(b.decode(u,m),m),m)] for u in nodes]
    assert record['node_negative']==negative
    assert all(negative[negative[i]]==i for i in range(N))
    lookup={tuple(e):i for i,e in enumerate(edges)};assert len(lookup)==len(edges)
    partners=[]
    for u,x,length,v,cost in edges:
        nu=nodes[negative[position[u]]];nv=nodes[negative[position[v]]]
        partners.append(lookup[(nu,-x,length,nv,cost)])
    assert record['edge_partner']==partners
    assert all(partners[partners[i]]==i for i in range(len(edges)))
    for key in ('out_parent_edge','out_depth','in_parent_edge','in_depth'):
        assert len(record[key])==N
    loops={u for u,v in pairs if u==v};positive=set(graph['positive']);retained=[]
    for i,(part,cert) in enumerate(zip(parts,record['components'])):
        root=part[0];negpart=labels[negative[root]]
        assert all(labels[negative[v]]==negpart for v in part)
        invariant=(negpart==i);cyclic=(len(part)>1 or root in loops)
        starts=[nodes[v] for v in part if nodes[v] in positive]
        assert cert['id']==i and cert['vertices']==part and cert['root']==root
        assert cert['negative_component']==negpart and cert['invariant']==invariant
        assert cert['cyclic']==cyclic and cert['retained']==(invariant and cyclic)
        assert cert['positive_starts']==starts
        for prefix in ('out','in'):
            parent=record[prefix+'_parent_edge'];depth=record[prefix+'_depth']
            assert parent[root]==-1 and depth[root]==0
            for v in part:
                assert type(depth[v]) is int and 0<=depth[v]<len(part)
                if v==root:continue
                eid=parent[v];assert type(eid) is int and 0<=eid<len(edges)
                a,c=pairs[eid]
                if prefix=='out':assert c==v;previous=a
                else:assert a==v;previous=c
                assert labels[previous]==i and depth[v]==depth[previous]+1
        if cert['retained']:
            assert starts
            retained.append(i)
    condensation=sorted({(labels[a],labels[c]) for a,c in pairs if labels[a]!=labels[c]})
    assert record['condensation_edges']==[list(x) for x in condensation]
    order=record['topological_order'];assert sorted(order)==list(range(len(parts)))
    ranks=[0]*len(parts)
    for rank,i in enumerate(order):ranks[i]=rank
    assert record['topological_rank']==ranks
    assert all(ranks[a]<ranks[c] for a,c in condensation)
    E=len(edges);C=len(parts)
    expected_work=dict(nodes=N,edges=E,adjacency_edges=E,negation_nodes=N,partner_sort_records=2*E,
        partner_comparisons=E,first_visits=N,first_edge_visits=E,reverse_visits=N,reverse_edge_visits=E,
        out_tree_edge_visits=E,in_tree_edge_visits=E,out_tree_links=N-C,in_tree_links=N-C,
        condensation_offers=sum(labels[a]!=labels[c] for a,c in pairs),components=C,
        retained_components=len(retained),retained_nodes=sum(len(parts[i]) for i in retained),
        retained_positive_starts=sum(len(record['components'][i]['positive_starts']) for i in retained),
        condensation_edges=len(condensation))
    assert record['work']==expected_work
    return parts,retained,partners

def digit_table(start,allowed,positive,T,m,b,work,deadline):
    """Zero steps are legal outside the chosen component as well as inside."""
    nodes=sorted(allowed,key=lambda s:b.encode(s,m));positions={s:i for i,s in enumerate(nodes)};N=len(nodes)
    table=bytearray([255])*(17*N);table[positions[start]]=0;current={start:0};X=math.isqrt(2*T)
    counters=dict(attempts=0,accepted=0,updates=0,state_layers=0,maximum_layer=1)
    for length in range(16):
        if time.perf_counter()>deadline:raise Budget('independent closure time limit')
        following={}
        for state in sorted(current):
            if length==0:choices=range(1,X+1)
            else:
                choices=[0]
                if state in allowed:
                    if state in positive:choices+=list(range(1,X+1))
                    if b.negative(state,m) in positive:choices+=list(range(-X,0))
            for x in choices:
                work['digit_attempts']+=1;counters['attempts']+=1
                if work['digit_attempts']+work['macro_offers_replayed']>10_000_000:raise Budget('independent combined closure action limit')
                if work['digit_attempts']%1024==0 and time.perf_counter()>deadline:raise Budget('independent closure time limit')
                nxt,cost,y=b.step(state,x,m);value=current[state]+cost
                if value>T:continue
                counters['accepted']+=1
                if nxt not in following or value<following[nxt]:following[nxt]=value;counters['updates']+=1
        current=following;counters['state_layers']+=len(current)
        counters['maximum_layer']=max(counters['maximum_layer'],len(current))
        for state,value in current.items():
            if state in positions:table[(length+1)*N+positions[state]]=value
    return bytes(table),current.get(b.negative(start,m)),counters

def sources(b):
    manifest=load(HERE/'freeze.json')
    for name,digest in manifest['hashes'].items():assert sha(HERE/name)==digest,name
    original,m,gap,unused_menu,unused_source=b.sources()
    previous=load(BATCH/'run/results.json');verified=load(BATCH/'run/independent_results.json')
    assert verified['status']=='PASS' and verified['global_lower_bound']==33 and verified['upper_bound']==45
    assert verified['results_sha256']==sha(BATCH/'run/results.json') and verified['freeze_sha256']==sha(BATCH/'freeze.json')
    result=previous['record']['result']
    assert result['complete'] and result['status']=='UNKNOWN' and result['global_lower_bound']==33 and result['upper_bound']==45
    assert [(r['threshold'],r['status']) for r in result['cases'][:2]]==[(31,'EXCLUDED'),(32,'EXCLUDED')]
    menu=[]
    for threshold in range(33,45):
        count=sum(v for k,v in gap['histogram'].items() if int(k)<=threshold)
        bound=2*count*math.isqrt(2*threshold)*16
        menu.append(dict(threshold=threshold,anchors=count,prefix_bound=bound,admitted=bound<=1_000_000))
    assert [r['threshold'] for r in menu if r['admitted']]==[33]
    paths=(b.OLD/'input.json',b.OLD/'run/results.json',b.OLD/'run/independent_results.json',
           b.GAP/'run/result.json',BATCH/'run/results.json',BATCH/'run/independent_results.json')
    binding={str(p.relative_to(HERE.parent)):sha(p) for p in paths}
    return original,m,gap,menu,binding

def reject(call):
    try:call()
    except (AssertionError,ValueError,KeyError,IndexError):return True
    raise AssertionError('Corruption accepted')

def equal(a,c):assert a==c

def macro_counts(table,nodes,edges,start,work,deadline):
    """Secondary counter replay; primary values come from digit_table."""
    N=len(nodes);position={u:i for i,u in enumerate(nodes)};adj=[[] for _ in nodes]
    for u,x,length,v,cost in edges:adj[position[u]].append((x,length,position[v],cost))
    seen=bytearray([255])*(17*N);seen[position[start]]=0
    counts=dict(attempts=0,length_rejects=0,first_sign_rejects=0,cost_rejects=0,updates=0,ties=0,dominated=0,processed_states=0)
    for length in range(16):
        if time.perf_counter()>deadline:raise Budget('independent counter time limit')
        for u in range(N):
            cost=table[length*N+u]
            if cost==255:continue
            assert seen[length*N+u]==cost;counts['processed_states']+=1
            for x,width,v,extra in adj[u]:
                counts['attempts']+=1;work['macro_offers_replayed']+=1
                if work['digit_attempts']+work['macro_offers_replayed']>10_000_000:raise Budget('independent combined closure action limit')
                end=length+width
                if end>16:counts['length_rejects']+=1;continue
                if length==0 and x<0:counts['first_sign_rejects']+=1;continue
                value=cost+extra
                if value>33:counts['cost_rejects']+=1;continue
                index=end*N+v;old=seen[index]
                if value<old:seen[index]=value;counts['updates']+=1
                elif value==old:counts['ties']+=1
                else:counts['dominated']+=1
    assert bytes(seen)==table
    return counts

def table_check(record,ordinal,cid,start,nodes,edges,positive,out,m,b,work,deadline,
                graph_hash,component_hash,original):
    assert record['complete'] and record['threshold']==33 and record['component']==cid
    assert record['ordinal']==ordinal and record['start']==start and record['node_count']==len(nodes)
    assert record['terminal']==b.encode(b.negative(b.decode(start,m),m),m)
    assert record['graph_sha256']==graph_hash and record['component_sha256']==component_hash
    binding=record['table'];name=f'c{cid:04}_s{ordinal:04}.u8'
    assert binding['file']==name
    data=(out/name).read_bytes();assert len(data)==binding['bytes']==17*len(nodes)
    assert hashlib.sha256(data).hexdigest()==binding['sha256']
    assert all(x==255 or x<=33 for x in data)
    states=[b.decode(u,m) for u in nodes];start_state=b.decode(start,m)
    expected,terminal,digit_counts=digit_table(start_state,set(states),positive,33,m,b,work,deadline)
    assert data==expected and record['terminal_cost']==terminal
    width=len(nodes);finite=[sum(x!=255 for x in data[j*width:(j+1)*width]) for j in range(17)]
    assert record['layer_finite_counts']==finite
    macro=macro_counts(data,nodes,edges,start,work,deadline)
    assert record['work']==macro
    if terminal is None:assert 'witness' not in record
    else:
        assert terminal==33
        assert b.witness_check(record['witness'],start,edges,m,original)==terminal
    return dict(component=cid,ordinal=ordinal,start=start,terminal_cost=terminal,
                table_bytes=len(data),table_sha256=binding['sha256'],digit_work=digit_counts,
                finite_anchor_counts=finite),macro,expected

def main():
    begin=time.perf_counter();deadline=begin+58;out=Path(sys.argv[1]);destination=out/'independent_results.json'
    assert not destination.exists()
    frozen=load(HERE/'freeze.json')
    for name,digest in frozen['hashes'].items():assert sha(HERE/name)==digest,name
    b=old_checker();original,m,gap,menu,source=sources(b)
    summary=load(out/'results.json');wrapper=summary.get('record')
    record=wrapper.get('result') if wrapper and not wrapper.get('malformed') else None
    if record is None:
        checkpoint=summary.get('checkpoint')
        if checkpoint and not checkpoint.get('malformed'):record=checkpoint
    work=dict(digit_attempts=0,prefix_steps=0,macro_offers_replayed=0)
    lower=33;upper=45;minimum=None;reports=[];corruptions=[];spot_reads=0;interrupted=None
    table_bytes=0;starts_checked=0;excluded=0;macro_attempts=0;closure_counts={};component_report=None;graph_report=None
    witness_file=None
    try:
        if record is None:raise Budget('No readable producer result or checkpoint')
        assert record['source']==source and record['menu']==menu
        if not (out/'anchors.json').exists():raise Budget('No completed anchor acquisition')
        anchors=load(out/'anchors.json');assert anchors['max_threshold']==33
        decoded=b.verify_anchors(anchors['anchors'],m,gap['histogram'],33);spot_reads=4*len(decoded)
        assert len(decoded)==menu[0]['anchors']==3585
        acquisition=anchors['work'];assert acquisition['boundary_indices']==m['M']*m['P']
        assert len(decoded)<=acquisition['gate_states']<=acquisition['boundary_indices']
        assert acquisition['anchors_found']==len(decoded)
        assert acquisition['value_reads']==acquisition['boundary_indices']+3*acquisition['gate_states']
        if 'anchors_sha256' in record:assert record['anchors_sha256']==sha(out/'anchors.json') and record['anchor_count']==len(decoded)
        if 'acquisition' in record:assert record['acquisition']==acquisition
        bad=copy.deepcopy(anchors['anchors']);bad[0]['values'][1]+=1
        corruptions.append(dict(name='anchor scalar',rejected=reject(lambda:b.verify_anchors(bad,m,gap['histogram'],33))));spot_reads+=4
        graph_path=out/'graph_33.json'
        if not graph_path.exists():raise Budget('No completed macrograph')
        graph=load(graph_path);positive,states,edges,graph_counts=b.graph_check(graph,out,decoded,33,m,work,deadline)
        graph_hash=sha(graph_path);graph_report=dict(nodes=len(states),edges=len(edges),prefix_work=graph_counts,sha256=graph_hash)
        assert graph_counts['prefixes']==menu[0]['prefix_bound']<=1_000_000
        if 'graph_sha256' in record:
            assert record['graph_sha256']==graph_hash and record['graph_file']==graph_path.name
            assert record['nodes']==len(states) and record['edges']==len(edges) and record['graph_work']==graph['work']
        component_path=out/'components.json'
        if not component_path.exists():raise Budget('No completed component certificate')
        certificate=load(component_path);assert certificate['graph_sha256']==graph_hash
        parts,retained,partners=components_check(certificate,graph,edges,m,b);component_hash=sha(component_path)
        component_report=dict(components=len(parts),retained=retained,work=certificate['work'],sha256=component_hash,
                              independent_algorithm='iterative Tarjan plus both proof trees and condensation order',
                              self_negative_nodes=sum(i==v for i,v in enumerate(certificate['node_negative'])))
        if 'components_sha256' in record:
            assert record['components_sha256']==component_hash and record['component_count']==len(parts)
            assert record['retained_components']==len(retained)
            assert record['retained_starts']==certificate['work']['retained_positive_starts']
            assert record['discarded_starts']==len(positive)-record['retained_starts']
        labels=certificate['labels'];bad=list(labels);bad[0]=len(parts)
        true_labels=[-1]*len(labels)
        for cid,part in enumerate(parts):
            for v in part:true_labels[v]=cid
        corruptions.append(dict(name='component partition',rejected=reject(lambda:equal(bad,true_labels))))
        node_positions={u:i for i,u in enumerate(graph['nodes'])};component_edges=[[] for _ in parts]
        for eid,(u,x,length,v,cost) in enumerate(edges):
            cid=labels[node_positions[u]]
            if labels[node_positions[v]]==cid:component_edges[cid].append(eid)
        allowed_local_files=set();seen_all=True
        for cid in retained:
            local_path=out/f'c{cid:04}.json'
            if not local_path.exists():seen_all=False;break
            allowed_local_files.add(local_path.name);local=load(local_path)
            nodes=[graph['nodes'][v] for v in parts[cid]];edge_ids=component_edges[cid]
            starts=certificate['components'][cid]['positive_starts'];local_edges=[edges[eid] for eid in edge_ids]
            assert local==dict(id=cid,nodes=nodes,edge_ids=edge_ids,positive_starts=starts,
                               graph_sha256=graph_hash,components_sha256=component_hash)
            local_hash=sha(local_path);paths=sorted(out.glob(f'c{cid:04}_s[0-9][0-9][0-9][0-9].json'))
            assert len(paths)<=len(starts)
            report=dict(component=cid,nodes=len(nodes),edges=len(edge_ids),positive_starts=len(starts),starts=[])
            reports.append(report);local_counts={};found=None
            for ordinal,path in enumerate(paths):
                assert path.name==f'c{cid:04}_s{ordinal:04}.json'
                if time.perf_counter()>deadline:raise Budget('independent closure time limit')
                rec=load(path);checked,counts,expected=table_check(rec,ordinal,cid,starts[ordinal],nodes,local_edges,
                    positive,out,m,b,work,deadline,graph_hash,local_hash,original)
                table_bytes+=checked['table_bytes'];assert table_bytes<=32_000_000
                starts_checked+=1;macro_attempts+=counts['attempts'];report['starts'].append(checked)
                for key,value in counts.items():
                    local_counts[key]=local_counts.get(key,0)+value;closure_counts[key]=closure_counts.get(key,0)+value
                if len(corruptions)==2:
                    bad_table=bytearray(expected);bad_table[0]^=1
                    corruptions.append(dict(name='local closure table',rejected=reject(lambda:equal(bytes(bad_table),expected))))
                if checked['terminal_cost'] is not None:
                    assert ordinal==len(paths)-1;upper=33;minimum=33;found=path.name;witness_file=found
            local_summary_path=out/f'c{cid:04}_summary.json'
            if found:
                assert local_summary_path.exists()
                assert load(local_summary_path)==dict(id=cid,status='WITNESS',completed_starts=len(paths),work=local_counts,
                    component_sha256=local_hash,witness_record=found)
                assert record['witness_record']==found
                report['outcome']='EXACT';break
            if len(paths)==len(starts):
                excluded+=1;report['outcome']='EXCLUDED'
                if local_summary_path.exists():
                    assert load(local_summary_path)==dict(id=cid,status='EXCLUDED',completed_starts=len(starts),
                                                        work=local_counts,component_sha256=local_hash)
            else:
                report['outcome']='PARTIAL';assert not local_summary_path.exists();seen_all=False;break
        assert {p.name for p in out.glob('c[0-9][0-9][0-9][0-9].json')}==allowed_local_files
        if minimum is None and excluded==len(retained):lower=34
        if len(corruptions)==2:
            if partners:
                bad=list(partners);bad[0]=len(partners)
                corruptions.append(dict(name='signed edge partner',rejected=reject(lambda:equal(bad,partners))))
            else:
                bad=list(certificate['node_negative']);bad[0]=len(bad)
                corruptions.append(dict(name='signed node partner',rejected=reject(lambda:equal(bad,certificate['node_negative']))))
        assert record['global_lower_bound']<=lower and record['upper_bound']>=upper
        assert record['completed_starts']<=starts_checked and record['completed_table_bytes']<=table_bytes
        assert record['completed_components']<=excluded and record['excluded_components']<=excluded
        if record['completed_starts']==starts_checked:assert record['closure_work']==closure_counts
        totals=record['total_work'];assert macro_attempts<=totals['macroedges_processed']<=totals['macroedge_attempts']<=10_000_001
        assert totals['macroedge_attempts']-totals['macroedges_processed'] in (0,1)
        if record['complete']:
            assert record['global_lower_bound']==lower and record['upper_bound']==upper
            assert record['completed_starts']==starts_checked and record['completed_table_bytes']==table_bytes
            assert record['completed_components']==record['excluded_components']==excluded
            assert totals['macroedge_attempts']==totals['macroedges_processed']==macro_attempts
            assert (record['status']=='EXACT')==(minimum is not None)
            if minimum is not None:assert record['minimum']==33
            else:assert seen_all and lower==34 and record['status']=='UNKNOWN'
    except (Budget,b.Budget) as error:interrupted=str(error)
    good=bool(interrupted is None and record and record['complete'] and wrapper and wrapper.get('process_status')=='PASS' and not summary['worker']['timed_out'])
    report=dict(status='PASS' if good else 'PARTIAL',global_lower_bound=lower,upper_bound=upper,minimum=minimum,
        verified_starts=starts_checked,completed_table_bytes=table_bytes,excluded_components=excluded,
        graph=graph_report,components=component_report,contexts=reports,work=work,spot_value_reads=spot_reads,
        corruptions=corruptions,corruptions_rejected=sum(x['rejected'] for x in corruptions),interrupted=interrupted,
        witness_record=witness_file,array_integrity_bytes_hashed=4*2*m['M']*m['P'],
        acquisition_scope='Complete frozen histogram plus direct scalar spots; no second numeric array scan. Gate count is producer instrumentation.',
        results_sha256=sha(out/'results.json'),freeze_sha256=sha(HERE/'freeze.json'),source=source,
        seconds=time.perf_counter()-begin)
    save(destination,report)
    print(json.dumps({k:report[k] for k in ('status','global_lower_bound','upper_bound','minimum','verified_starts','excluded_components','corruptions_rejected','seconds')}))

if __name__=='__main__':main()
