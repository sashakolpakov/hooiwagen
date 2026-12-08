import time
from core import Model,Work,Budget,acquire_sources,sha
from acquisition import anchors,graph
from dp import adjacency,one_start
from record_io import write
def solve(out,deadline):
    started=time.perf_counter();data,p,saved,menu,bindings=acquire_sources();model=Model(p);work=Work(deadline)
    progress=dict(status='UNKNOWN',complete=False,global_lower_bound=31,upper_bound=45,stage='anchor_scan',source=bindings,
        menu=menu,cases=[dict(threshold=r['threshold'],anchor_count=r['anchors'],status='UNATTEMPTED' if r['admitted'] else 'DECLINED_SIZE',completed_starts=0) for r in menu],current_start=None)
    last_write=[0.0]
    def checkpoint(force=False):
        now=time.perf_counter();progress['seconds']=now-started;progress['total_work']=work.data()
        if force or now-last_write[0]>=0.5:write(out/'checkpoint.json',progress,exclusive=False);last_write[0]=now
    checkpoint(True)
    try:
        found=anchors(saved,menu,work,progress,checkpoint,out);progress['anchors_sha256']=sha(out/'anchors.json');progress['anchor_union_count']=len(found);checkpoint(True)
        for row in progress['cases']:
            if row['status']=='DECLINED_SIZE':continue
            T=row['threshold'];assert progress['global_lower_bound']==T;work.time()
            positive={a['index'] for a in found if a['gap']<=T};assert len(positive)==row['anchor_count']
            progress.update(stage='graph_acquisition',threshold=T,current_start=None);row['status']='GRAPH_IN_PROGRESS';checkpoint(True)
            meta,edges=graph(T,positive,model,work,progress,checkpoint,out);row['graph_work']=dict(meta['work']);row['graph_file']=f'graph_{T}.json';row['graph_sha256']=sha(out/row['graph_file']);row['nodes']=len(meta['nodes']);row['edges']=len(edges)
            prepared=adjacency(meta['nodes'],edges);row['status']='CLOSURE_IN_PROGRESS';row['work']={};progress['stage']='closure';checkpoint(True)
            for ordinal,start in enumerate(sorted(positive)):
                work.time();result=one_start(T,ordinal,start,meta['nodes'],edges,prepared,model,data['input'],work,progress,checkpoint,out,row['graph_sha256'])
                row['completed_starts']+=1
                for key,value in result['work'].items():row['work'][key]=row['work'].get(key,0)+value
                if result['terminal_cost'] is not None:
                    cost=result['terminal_cost'];progress['witness_record']=f't{T}_s{ordinal:04}.json';progress['upper_bound']=cost
                    if cost!=T:progress['status']='INCONSISTENCY';row['status']='INCONSISTENCY';checkpoint(True);return progress
                    progress.update(status='EXACT',minimum=T,complete=True,stage='complete',current_start=None);row['status']='WITNESS'
                    for later in progress['cases']:
                        if later['status']=='UNATTEMPTED':later['status']='NOT_NEEDED_EXACT'
                    checkpoint(True);return progress
                checkpoint(True)
            row['status']='EXCLUDED';progress['global_lower_bound']=T+1;progress['current_start']=None;checkpoint(True)
        progress.update(complete=True,stage='complete');checkpoint(True);return progress
    except Budget as error:
        progress['budget']=str(error);progress['stage']='BUDGET';checkpoint(True);return progress
