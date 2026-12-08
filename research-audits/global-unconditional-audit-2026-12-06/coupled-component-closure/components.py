"""Signed automorphism and exact iterative SCC certificates.

Iterative Kosaraju is already used in experiments/translated_prefix_shell.py.
This separate implementation records proof trees and the condensation order.
"""
from collections import deque
from core import sha
from record_io import write


def acquire(meta,edges,model,work,progress,checkpoint,out):
    nodes=meta['nodes'];N=len(nodes);E=len(edges);position={u:i for i,u in enumerate(nodes)}
    positive=set(meta['positive']);adj=[[] for _ in nodes];incoming=[[] for _ in nodes]
    stats=dict(nodes=N,edges=E,adjacency_edges=0,negation_nodes=0,partner_sort_records=2*E,
               partner_comparisons=0,first_visits=0,first_edge_visits=0,
               reverse_visits=0,reverse_edge_visits=0,out_tree_edge_visits=0,
               in_tree_edge_visits=0,out_tree_links=0,in_tree_links=0,condensation_offers=0)
    progress['component_work']=stats;ticks=[0]
    def pulse():
        ticks[0]+=1
        if ticks[0]%4096==0:work.time();checkpoint()
    ends=[]
    for eid,(u,x,length,v,cost) in enumerate(edges):
        a,b=position[u],position[v];ends.append((a,b));adj[a].append(eid);incoming[b].append(eid)
        stats['adjacency_edges']+=1;pulse()
    negative=[]
    for i,u in enumerate(nodes):
        negative.append(position[model.negative(u)]);stats['negation_nodes']+=1;pulse()
    assert all(negative[negative[i]]==i for i in range(N))
    progress['component_stage']='partner_sort';checkpoint(True);work.time()
    normal=sorted((edge,eid) for eid,edge in enumerate(edges))
    partners=sorted(((model.negative(u),-x,length,model.negative(v),cost),eid)
                    for eid,(u,x,length,v,cost) in enumerate(edges))
    work.time();edge_partner=[-1]*E
    for j,((a,eid),(b,other)) in enumerate(zip(normal,partners)):
        assert a==b and (j==0 or normal[j-1][0]!=a)
        edge_partner[eid]=other;stats['partner_comparisons']+=1;pulse()
    assert all(edge_partner[edge_partner[e]]==e for e in range(E))
    del normal,partners
    progress['component_stage']='forward_dfs';checkpoint(True)
    seen=[False]*N;finish=[]
    for root in range(N):
        if seen[root]:continue
        seen[root]=True;stats['first_visits']+=1;stack=[(root,0)]
        while stack:
            u,j=stack[-1]
            if j==len(adj[u]):finish.append(u);stack.pop();pulse();continue
            eid=adj[u][j];stack[-1]=(u,j+1);v=ends[eid][1]
            stats['first_edge_visits']+=1;pulse()
            if not seen[v]:seen[v]=True;stats['first_visits']+=1;stack.append((v,0))
    assert len(finish)==N
    progress['component_stage']='reverse_dfs';checkpoint(True)
    old_labels=[-1]*N;old_components=[]
    for root in reversed(finish):
        if old_labels[root]>=0:continue
        cid=len(old_components);vertices=[];stack=[root];old_labels[root]=cid
        while stack:
            u=stack.pop();vertices.append(u);stats['reverse_visits']+=1;pulse()
            for eid in incoming[u]:
                v=ends[eid][0];stats['reverse_edge_visits']+=1;pulse()
                if old_labels[v]<0:old_labels[v]=cid;stack.append(v)
        old_components.append(sorted(vertices))
    order=sorted(range(len(old_components)),key=lambda c:old_components[c][0])
    remap={old:new for new,old in enumerate(order)}
    labels=[remap[c] for c in old_labels];groups=[old_components[c] for c in order]
    topological_order=[remap[c] for c in range(len(groups))]
    ranks=[0]*len(groups)
    for rank,cid in enumerate(topological_order):ranks[cid]=rank
    cross=set()
    for a,b in ends:
        if labels[a]!=labels[b]:
            assert ranks[labels[a]]<ranks[labels[b]]
            cross.add((labels[a],labels[b]));stats['condensation_offers']+=1
        pulse()
    out_parent=[-1]*N;in_parent=[-1]*N;out_depth=[-1]*N;in_depth=[-1]*N
    records=[];progress['component_stage']='proof_trees';checkpoint(True)
    for cid,vertices in enumerate(groups):
        root=vertices[0]
        for backwards,parent,depth,graph,count_name,link_name in (
                (False,out_parent,out_depth,adj,'out_tree_edge_visits','out_tree_links'),
                (True,in_parent,in_depth,incoming,'in_tree_edge_visits','in_tree_links')):
            depth[root]=0;queue=deque([root]);reached=0
            while queue:
                u=queue.popleft();reached+=1;pulse()
                for eid in graph[u]:
                    v=ends[eid][0 if backwards else 1]
                    stats[count_name]+=1;pulse()
                    if labels[v]!=cid or depth[v]>=0:continue
                    depth[v]=depth[u]+1;parent[v]=eid;stats[link_name]+=1;queue.append(v)
            assert reached==len(vertices)
        partner=labels[negative[root]]
        assert all(labels[negative[v]]==partner for v in vertices)
        cyclic=len(vertices)>1 or any(ends[eid][1]==root for eid in adj[root])
        invariant=partner==cid
        records.append(dict(id=cid,vertices=vertices,root=root,negative_component=partner,
                            invariant=invariant,cyclic=cyclic,retained=invariant and cyclic,
                            positive_starts=[nodes[v] for v in vertices if nodes[v] in positive]))
    assert all(records[r['negative_component']]['negative_component']==r['id'] for r in records)
    stats.update(components=len(records),retained_components=sum(c['retained'] for c in records),
                 retained_nodes=sum(len(c['vertices']) for c in records if c['retained']),
                 retained_positive_starts=sum(len(c['positive_starts']) for c in records if c['retained']),
                 condensation_edges=len(cross))
    result=dict(graph_sha256=sha(out/'graph_33.json'),nodes=nodes,labels=labels,node_negative=negative,
                edge_partner=edge_partner,out_parent_edge=out_parent,out_depth=out_depth,
                in_parent_edge=in_parent,in_depth=in_depth,components=records,
                condensation_edges=[list(e) for e in sorted(cross)],topological_order=topological_order,
                topological_rank=ranks,work=stats)
    work.time();write(out/'components.json',result)
    return result
