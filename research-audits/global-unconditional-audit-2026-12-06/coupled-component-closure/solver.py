import time
from core import Model,Work,Budget,acquire_sources,sha
from acquisition import anchors,graph
from components import acquire as acquire_components
from dp import adjacency,one_start
from record_io import write


def solve(out,deadline):
    started=time.perf_counter();data,p,saved,menu,bindings=acquire_sources()
    model=Model(p);work=Work(deadline);T=33
    progress=dict(status='UNKNOWN',complete=False,global_lower_bound=33,upper_bound=45,
                  stage='anchor_scan',source=bindings,menu=menu,current_start=None,
                  completed_components=0,excluded_components=0,completed_starts=0,
                  completed_table_bytes=0,closure_work={})
    last_write=[0.0]
    def checkpoint(force=False):
        now=time.perf_counter();progress['seconds']=now-started;progress['total_work']=work.data()
        if force or now-last_write[0]>=0.5:
            write(out/'checkpoint.json',progress,exclusive=False);last_write[0]=now
    checkpoint(True)
    try:
        found=anchors(saved,menu,work,progress,checkpoint,out)
        positive={a['index'] for a in found};assert len(positive)==3585
        progress.update(anchors_sha256=sha(out/'anchors.json'),anchor_count=len(found),stage='graph_acquisition')
        checkpoint(True)
        meta,edges=graph(T,positive,model,work,progress,checkpoint,out)
        graph_sha=sha(out/'graph_33.json')
        progress.update(graph_file='graph_33.json',graph_sha256=graph_sha,graph_work=meta['work'],
                        nodes=len(meta['nodes']),edges=len(edges),stage='components')
        checkpoint(True)
        certificate=acquire_components(meta,edges,model,work,progress,checkpoint,out)
        component_sha=sha(out/'components.json');labels=certificate['labels']
        position={u:i for i,u in enumerate(meta['nodes'])}
        component_edges=[[] for _ in certificate['components']]
        for eid,(u,x,length,v,cost) in enumerate(edges):
            a,b=labels[position[u]],labels[position[v]]
            if a==b:component_edges[a].append(eid)
            if eid%4096==0:work.time()
        retained=[c for c in certificate['components'] if c['retained']]
        progress.update(components_sha256=component_sha,component_count=len(certificate['components']),
                        retained_components=len(retained),retained_starts=sum(len(c['positive_starts']) for c in retained),
                        discarded_starts=len(positive)-sum(len(c['positive_starts']) for c in retained),stage='closure')
        checkpoint(True)
        for component in retained:
            work.time();cid=component['id'];nodes=[meta['nodes'][v] for v in component['vertices']]
            edge_ids=component_edges[cid];local_edges=[edges[eid] for eid in edge_ids]
            local=dict(id=cid,nodes=nodes,edge_ids=edge_ids,positive_starts=component['positive_starts'],
                       graph_sha256=graph_sha,components_sha256=component_sha)
            local_name=f'c{cid:04}.json';write(out/local_name,local);local_sha=sha(out/local_name)
            prepared=adjacency(nodes,local_edges);local_work={}
            progress.update(current_component=cid,current_component_completed_starts=0,current_start=None)
            checkpoint(True)
            for ordinal,start in enumerate(component['positive_starts']):
                work.time();table_bytes=17*len(nodes)
                if progress['completed_table_bytes']+table_bytes>32000000:
                    raise Budget('32,000,000 completed local-table byte cap')
                result=one_start(T,cid,ordinal,start,nodes,local_edges,prepared,model,data['input'],work,
                                 progress,checkpoint,out,graph_sha,local_sha)
                progress['completed_starts']+=1;progress['current_component_completed_starts']+=1
                progress['completed_table_bytes']+=result['table']['bytes']
                for key,value in result['work'].items():
                    progress['closure_work'][key]=progress['closure_work'].get(key,0)+value
                    local_work[key]=local_work.get(key,0)+value
                if result['terminal_cost'] is not None:
                    cost=result['terminal_cost'];progress['witness_record']=f'c{cid:04}_s{ordinal:04}.json'
                    progress['upper_bound']=cost
                    if cost!=T:
                        progress['status']='INCONSISTENCY';checkpoint(True);return progress
                    progress.update(status='EXACT',minimum=T,complete=True,stage='complete',current_start=None)
                    write(out/f'c{cid:04}_summary.json',dict(id=cid,status='WITNESS',completed_starts=ordinal+1,
                          work=local_work,component_sha256=local_sha,witness_record=progress['witness_record']))
                    checkpoint(True);return progress
                checkpoint()
            write(out/f'c{cid:04}_summary.json',dict(id=cid,status='EXCLUDED',completed_starts=len(component['positive_starts']),
                                                  work=local_work,component_sha256=local_sha))
            progress['completed_components']+=1;progress['excluded_components']+=1
            progress['current_start']=None;checkpoint(True)
        progress.update(global_lower_bound=34,complete=True,stage='complete',current_start=None)
        checkpoint(True);return progress
    except Budget as error:
        progress['budget']=str(error);progress['stage']='BUDGET';checkpoint(True);return progress
