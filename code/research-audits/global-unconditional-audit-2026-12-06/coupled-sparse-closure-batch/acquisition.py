from array import array
import hashlib,math,sys
from core import OLD,EDGE,PREFIX,binary
from record_io import write
def anchors(saved,menu,work,progress,checkpoint,out):
    cap=max(r['threshold'] for r in menu if r['admitted']);p=saved['preparation'];count=p['M']*p['P'];potentials=[]
    scan=dict(boundary_indices=0,gate_states=0,value_reads=0,anchors_found=0);progress['acquisition']=scan
    for meta in saved['passes']:
        raw=(OLD/'run'/meta['array']).read_bytes();assert len(raw)==2*count and hashlib.sha256(raw).hexdigest()==meta['array_sha256']
        a=array('H');assert a.itemsize==2;a.frombytes(raw)
        if sys.byteorder!='little':a.byteswap()
        potentials.append(a);work.time()
    assert len(potentials)==4;del raw
    h1,h2,h3,h4=potentials;found=[]
    for index in range(count):
        if index%65536==0:work.time();checkpoint()
        a=int(h1[index]);scan['boundary_indices']+=1;scan['value_reads']+=1
        if a>cap:continue
        scan['gate_states']+=1;scan['value_reads']+=3
        b=int(h2[index]);c=int(h3[index]);d=int(h4[index]);differences=[a,b-a,c-b,d-c];gap=max(differences)
        if gap<=cap:found.append(dict(index=index,values=[0,a,b,c,d],differences=differences,gap=gap));scan['anchors_found']+=1
    for row in menu:
        if row['admitted']:assert sum(a['gap']<=row['threshold'] for a in found)==row['anchors']
    data=dict(max_threshold=cap,work=scan,anchors=found);write(out/'anchors.json',data)
    return found
def graph(T,positive,model,work,progress,checkpoint,out):
    W=positive|{model.negative(u) for u in positive};nodes=sorted(W);X=math.isqrt(2*T)
    stats=dict(actions=0,prefixes=0,retained=0,flags=[0,0,0,0]);progress['graph_work']=stats
    digest=hashlib.sha256();edges=[]
    for u in nodes:
        for x in list(range(-X,0))+list(range(1,X+1)):
            if (x>0 and u not in positive) or (x<0 and model.negative(u) not in positive):continue
            work.time();checkpoint();stats['actions']+=1;state=model.decode(u);cost=0
            for length in range(1,17):
                state,step_cost,y=model.step(state,x if length==1 else 0);cost+=step_cost;end=model.encode(state)
                flags=int(end in W)+2*int(cost<=T);stats['prefixes']+=1;stats['flags'][flags]+=1
                digest.update(PREFIX.pack(u,x,length,end,cost,flags))
                if flags==3:edges.append((u,x,length,end,cost));stats['retained']+=1
    assert stats['actions']==2*len(positive)*X and stats['prefixes']==16*stats['actions']
    raw=b''.join(EDGE.pack(*e) for e in edges);binding=binary(out/('graph_'+str(T)+'.edges'),raw)
    metadata=dict(threshold=T,action_bound=X,positive=sorted(positive),nodes=nodes,work=stats,prefix_sha256=digest.hexdigest(),prefix_bytes=stats['prefixes']*PREFIX.size,edges=binding)
    write(out/('graph_'+str(T)+'.json'),metadata)
    return metadata,edges
