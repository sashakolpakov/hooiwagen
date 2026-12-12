"""Universal binary local valuation catalog, without residue-ring enumeration."""
import hashlib,json,time
from field import Field
def input_hash(value): return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def solve(inp):
    started=time.perf_counter(); F=Field(inp['n']); t=len(inp['forms']); assert t>0
    assert all(len(q)==t and all(type(w) is int and w>0 for w in q) for q in inp['queries'])
    originals=[]; normalized=[]; contents=[]; groups=[[],[],[]]
    for i,row in enumerate(inp['forms']):
        assert all(type(x) is int for x in row['a']+row['b'])
        a,b=F.vector(row['a']),F.vector(row['b']); assert any(a) or any(b)
        originals.append((a,b)); va,vb=F.valuation(a),F.valuation(b)
        c=min(v for v in(va,vb) if v is not None); contents.append(c)
        for _ in range(c): a,b=F.divide_pi(a),F.divide_pi(b)
        assert F.residue(a) or F.residue(b)
        cls=F.residue(a) if F.residue(b) else 2
        groups[cls].append(i)
        normalized.append({'a':a,'b':b,'content':c,'coefficient_valuations':[va,vb],'root_class':cls})
    nodes=[{'id':0,'kind':'root','groups':groups}]; catalog=[]; roots={}
    stats={'digit_offers':0,'unit_inverses':0,'branching_nodes':0,'terminal_nodes':0,'calibration_rows':0,'query_comparisons':0,'query_terms':0}
    def digit(i,k):
        row=normalized[i]
        if i not in roots:
            finite=row['root_class']!=2
            denominator=row['b'] if finite else row['a']
            numerator=F.neg(row['a'] if finite else row['b'])
            inverse,pivots=F.inverse_unit(denominator); root=F.mul(numerator,inverse)
            roots[i]={'chart':'finite' if finite else 'infinity','denominator':denominator,'inverse':inverse,'root':root,'tail':root,'digits':[],'inverse_pivots':pivots}
            stats['unit_inverses']+=1
        r=roots[i]
        while len(r['digits'])<=k:
            d=F.residue(r['tail']); r['digits'].append(d); stats['digit_offers']+=1
            r['tail']=F.divide_pi(F.sub(r['tail'],[d]+[0]*(F.n-1)))
        expected=0 if row['root_class']==2 else row['root_class']
        assert r['digits'][0]==expected
        return r['digits'][k]
    def emit(node,cls,prefix):
        parameter=F.from_digits(prefix)
        x,y=(F.one,parameter) if cls!=2 else(parameter,F.one)
        vals=[]
        for a,b in originals:
            v=F.valuation(F.add(F.mul(a,x),F.mul(b,y)))
            assert v is not None; vals.append(v); stats['calibration_rows']+=1
        index=len(catalog)
        catalog.append({'source_node':node,'root_class':cls,'prefix':prefix,'x':F.integers(x),'y':F.integers(y),'valuations':vals,'primitive_valuations':[v-c for v,c in zip(vals,contents)]})
        stats['terminal_nodes']+=1
        return index
    def walk(cls,active,prefix):
        index=len(nodes); node={'id':index,'root_class':cls,'active':active,'prefix':prefix}; nodes.append(node)
        children=[[],[]]
        for i in active: children[digit(i,len(prefix))].append(i)
        node['groups']=children
        if not children[0] or not children[1]:
            empty=0 if not children[0] else 1
            node.update(kind='terminal',empty_digit=empty,catalog_index=emit(index,cls,prefix+[empty]))
        else:
            stats['branching_nodes']+=1; node['kind']='branch'
            node['children']=[walk(cls,children[d],prefix+[d]) for d in(0,1)]
        return index
    if any(not group for group in groups):
        cls=next(i for i,g in enumerate(groups) if not g)
        nodes[0].update(kind='root_empty',selected_class=cls,catalog_index=emit(0,cls,[cls if cls<2 else 0]))
    else:
        stats['branching_nodes']+=1; nodes[0]['kind']='root_split'
        nodes[0]['children']=[walk(cls,groups[cls],[cls if cls<2 else 0]) for cls in range(3)]
    assert 1<=len(catalog)<=t and stats['branching_nodes']<=t-1
    assert stats['digit_offers']<=t*(t+1)
    assert max(len(row['prefix']) for row in catalog)<=t+1
    queries=[]
    for weights in inp['queries']:
        scores=[]
        for j,item in enumerate(catalog):
            scores.append((sum(w*v for w,v in zip(weights,item['valuations'])),j))
            stats['query_comparisons']+=1; stats['query_terms']+=t
        minimum,index=min(scores); base=sum(w*c for w,c in zip(weights,contents))
        queries.append({'weights':weights,'minimum':str(minimum),'catalog_index':index,'weighted_content':str(base),'primitive_excess':str(minimum-base),'minimum_bits':minimum.bit_length()})
    root_records=[]
    for i,r in sorted(roots.items()):
        root_records.append({'row':i,'chart':r['chart'],'denominator':F.encode(r['denominator']),'inverse':F.encode(r['inverse']),'root':F.encode(r['root']),'digits':r['digits'],'final_tail':F.encode(r['tail']),'inverse_pivots':r['inverse_pivots']})
    rows=[{'a':F.integers(r['a']),'b':F.integers(r['b']),'content':r['content'],'coefficient_valuations':r['coefficient_valuations'],'root_class':r['root_class']} for r in normalized]
    stats.update(tree_nodes=len(nodes),catalog_size=len(catalog),max_prefix_length=max(len(r['prefix']) for r in catalog),field=F.work)
    return {'id':inp['id'],'input_sha256':input_hash(inp),'status':'COMPLETE','n':F.n,'rows':rows,'roots':root_records,'tree':nodes,'catalog':catalog,'queries':queries,'stats':stats,'input_coefficient_bits':sum(max(1,abs(x).bit_length()) for row in inp['forms'] for x in row['a']+row['b']),'max_input_coefficient_bits':max(max(1,abs(x).bit_length()) for row in inp['forms'] for x in row['a']+row['b']),'query_weight_bits':sum(w.bit_length() for q in inp['queries'] for w in q),'max_query_weight_bits':max(w.bit_length() for q in inp['queries'] for w in q),'seconds':time.perf_counter()-started}
