from itertools import product
import json
from pathlib import Path
import time

ROOT=Path(__file__).resolve().parent

def cases():
    return [
        ('binary-three',2,[[1,0,0],[0,1,0],[1,1,0]]),
        ('binary-four',2,[[1,0,0],[0,1,0],[1,1,0],[1,-1,0]]),
        ('binary-near-1000',2,[[1,0,0],[0,1,0],[1,1,0],[1,1+(1<<1000),0]]),
        ('binary-affine-cover',2,[[1,0],[1,1]]),
        ('ternary-projective-cover',3,[[1,0,0],[0,1,0],[1,1,0],[1,-1,0]])]

def weights(t):
    out=list(product(range(1,4),repeat=t)); huge=1<<200
    out.append((huge,)*t)
    for i in range(t):
        w=[1]*t; w[i]=huge+i; out.append(tuple(w))
    out.append(tuple(huge+i for i in range(t)))
    return out

def acquire(name,p,forms):
    start=time.perf_counter(); t=len(forms); rank=len(forms[0])-1
    alpha=[row[:-1] for row in forms]; catalog={}
    stats={'nodes':0,'residue_branches':0,'all_active_pruned':0,
           'maximum_depth':0,'maximum_constant_bits':0}
    def walk(active,constants,vals,point,depth):
        stats['nodes']+=1; stats['maximum_depth']=max(stats['maximum_depth'],depth)
        stats['maximum_constant_bits']=max(stats['maximum_constant_bits'],
            max([abs(x).bit_length() for x in constants]+[0]))
        if not active:
            catalog.setdefault(tuple(vals),list(point)); return
        assert depth<t
        for digit in product(range(p),repeat=rank):
            stats['residue_branches']+=1
            values=[b+sum(a*z for a,z in zip(alpha[i],digit))
                    for i,b in zip(active,constants)]
            keep=[j for j,v in enumerate(values) if v%p==0]
            if len(keep)==len(active):
                stats['all_active_pruned']+=1; continue
            newvals=vals.copy()
            for j in keep: newvals[active[j]]+=1
            walk([active[j] for j in keep],[values[j]//p for j in keep],newvals,
                 [x+(p**depth)*z for x,z in zip(point,digit)],depth+1)
    walk(list(range(t)),[row[-1] for row in forms],[0]*t,[0]*rank,0)
    entries=[{'valuations':list(v),'witness':x} for v,x in sorted(catalog.items())]
    queries=[]
    for w in weights(t):
        score,v=min((sum(a*b for a,b in zip(w,v)),v) for v in catalog)
        queries.append({'weights':list(w),'minimum':score,'valuations':list(v),
                        'witness':catalog[v]})
    return {'name':name,'prime':p,'forms':forms,'rank':rank,'t':t,
            'catalog':entries,'queries':queries,'stats':stats,
            'input_coefficient_bits':max(abs(c).bit_length() for row in forms for c in row),
            'maximum_weight_bits':max(x.bit_length() for w in weights(t) for x in w),
            'seconds':time.perf_counter()-start}

def main():
    start=time.perf_counter()
    result={'cases':[acquire(*case) for case in cases()],
            'constructor_seconds':time.perf_counter()-start}
    with (ROOT/'results.json').open('x') as f: json.dump(result,f,indent=2)

if __name__=='__main__': main()
