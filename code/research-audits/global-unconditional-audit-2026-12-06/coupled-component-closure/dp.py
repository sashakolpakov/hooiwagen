from core import binary,sha
from record_io import write
def adjacency(nodes,edges):
    position={u:i for i,u in enumerate(nodes)};adj=[[] for _ in nodes];converted=[]
    for eid,(u,x,length,v,cost) in enumerate(edges):
        row=(position[u],x,length,position[v],cost);converted.append(row);adj[row[0]].append(eid)
    return position,adj,converted
def reconstruct(start,path,edges,model,original,expected):
    state=model.decode(start);x=[];y=[];cost=0
    for eid in path:
        u,action,length,end,edge_cost=edges[eid];assert model.encode(state)==u;subtotal=0
        for step in range(length):
            xx=action if step==0 else 0;state,cc,yy=model.step(state,xx);x.append(xx);y.append(yy);cost+=cc;subtotal+=cc
        assert model.encode(state)==end and subtotal==edge_cost
    assert len(x)==16 and x[0]>0 and model.encode(state)==model.negative(start)
    H=model.p['H'];hx=[sum(H[(i-j)%16]*(1 if i>=j else -1)*x[j] for j in range(16)) for i in range(16)]
    assert all((a-b)%8==0 for a,b in zip(y,hx));word=x+[(a-b)//8 for a,b in zip(y,hx)]
    energy=sum(word[i]*int(original['G'][i][j])*word[j] for i in range(32) for j in range(32))
    assert any(word) and energy==cost==expected
    return dict(x=x,y=y,original_word=word,energy=energy,edge_path=path)
def one_start(T,component,ordinal,start,nodes,edges,prepared,model,original,work,progress,checkpoint,out,graph_sha,component_sha):
    position,adj,converted=prepared;N=len(nodes);s=position[start];target=position[model.negative(start)]
    layers=[{} for _ in range(17)];layers[0][s]=0;pred={}
    stats=dict(attempts=0,length_rejects=0,first_sign_rejects=0,cost_rejects=0,updates=0,ties=0,dominated=0,processed_states=0)
    progress['current_start']=dict(component=component,ordinal=ordinal,index=start,layer=0,work=stats)
    for length in range(16):
        work.time();progress['current_start']['layer']=length;checkpoint()
        for node in sorted(layers[length]):
            stats['processed_states']+=1;cost=layers[length][node]
            for eid in adj[node]:
                stats['attempts']+=1;work.offer();u,x,edge_length,v,edge_cost=converted[eid];end_length=length+edge_length
                if end_length>16:stats['length_rejects']+=1;continue
                if length==0 and x<0:stats['first_sign_rejects']+=1;continue
                value=cost+edge_cost
                if value>T:stats['cost_rejects']+=1;continue
                old=layers[end_length].get(v)
                if old is None or value<old:layers[end_length][v]=value;pred[(end_length,v)]=(eid,length,node);stats['updates']+=1
                elif value==old:stats['ties']+=1
                else:stats['dominated']+=1
    values=bytearray([255])*(17*N)
    for length,layer in enumerate(layers):
        for node,cost in layer.items():assert 0<=cost<=T;values[length*N+node]=cost
    name=f'c{component:04}_s{ordinal:04}';binding=binary(out/(name+'.u8'),values);terminal=layers[16].get(target)
    result=dict(threshold=T,component=component,ordinal=ordinal,start=start,terminal=model.negative(start),terminal_cost=terminal,node_count=N,
                layer_finite_counts=[len(row) for row in layers],work=stats,table=binding,graph_sha256=graph_sha,
                component_sha256=component_sha,complete=True)
    if terminal is not None:
        path=[];length=16;node=target
        while length:
            eid,previous,previous_node=pred[(length,node)];path.append(eid);length,node=previous,previous_node
        assert node==s;path.reverse();result['witness']=reconstruct(start,path,edges,model,original,terminal)
    write(out/(name+'.json'),result)
    return result
