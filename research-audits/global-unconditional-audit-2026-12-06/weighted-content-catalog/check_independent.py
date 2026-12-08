import copy
from itertools import product
import json
from pathlib import Path
import time

ROOT=Path(__file__).resolve().parent

def inputs():
    return [
        ('binary-three',2,((1,0,0),(0,1,0),(1,1,0))),
        ('binary-four',2,((1,0,0),(0,1,0),(1,1,0),(1,-1,0))),
        ('binary-near-1000',2,((1,0,0),(0,1,0),(1,1,0),(1,1+2**1000,0))),
        ('binary-affine-cover',2,((1,0),(1,1))),
        ('ternary-projective-cover',3,((1,0,0),(0,1,0),(1,1,0),(1,-1,0)))]

def valuation(a,p,cap):
    e=0
    while e<cap and a%p==0: a//=p; e+=1
    return e

def profile(forms,x,p,t):
    return tuple(valuation(row[-1]+sum(row[j]*x[j] for j in range(len(x))),p,t)
                 for row in forms)

def weight_list(t):
    ans=[list(x) for x in product((1,2,3),repeat=t)]
    ans.append([2**200]*t)
    ans.extend([[2**200+i if j==i else 1 for j in range(t)] for i in range(t)])
    ans.append([2**200+i for i in range(t)])
    return ans

def check_case(rec,spec,oracle=True):
    name,p,forms=spec; t=len(forms); rank=len(forms[0])-1
    assert rec['name']==name and rec['prime']==p
    assert rec['forms']==[list(x) for x in forms]
    assert rec['rank']==rank and rec['t']==t
    assert rec['stats']['maximum_depth']<=t
    assert rec['input_coefficient_bits']==max(abs(c).bit_length() for row in forms for c in row)
    assert rec['maximum_weight_bits']==201
    cat={}
    for item in rec['catalog']:
        v=tuple(item['valuations']); x=item['witness']
        assert len(v)==t and len(x)==rank and all(0<=a<p**t for a in x)
        assert all(0<=a<t for a in v) and profile(forms,x,p,t)==v and v not in cat
        cat[v]=x
    assert cat
    all_profiles=set(); literal_count=0
    if oracle:
        for x in product(range(p**t),repeat=rank):
            all_profiles.add(profile(forms,x,p,t)); literal_count+=1
        assert set(cat)<=all_profiles
    expected=weight_list(t)
    assert [x['weights'] for x in rec['queries']]==expected
    for item,w in zip(rec['queries'],expected):
        score=min(sum(a*b for a,b in zip(w,v)) for v in cat)
        assert item['minimum']==score
        v=tuple(item['valuations']); assert v in cat
        assert item['witness']==cat[v]
        assert sum(a*b for a,b in zip(w,v))==score
        assert profile(forms,item['witness'],p,t)==v
        if oracle:
            assert min(sum(a*b for a,b in zip(w,v)) for v in all_profiles)==score
    return {'name':name,'catalog_size':len(cat),'literal_residues':literal_count,
            'literal_profiles':len(all_profiles),'weight_queries':len(expected),
            'maximum_depth':rec['stats']['maximum_depth'],
            'constructor_nodes':rec['stats']['nodes'],
            'input_coefficient_bits':rec['input_coefficient_bits']}

def main():
    start=time.perf_counter(); data=json.loads((ROOT/'results.json').read_text())
    assert len(data['cases'])==5
    records=[check_case(rec,spec) for rec,spec in zip(data['cases'],inputs())]
    corruptions=[]
    for label,edit in [
        ('minimum',lambda x:x['queries'][0].__setitem__('minimum',x['queries'][0]['minimum']+1)),
        ('witness',lambda x:x['catalog'][0].__setitem__('witness',[0]*x['rank'])),
        ('large_input',lambda x:x['forms'][3].__setitem__(1,x['forms'][3][1]+2))]:
        idx=2 if label=='large_input' else 0
        bad=copy.deepcopy(data['cases'][idx]); edit(bad)
        try: check_case(bad,inputs()[idx],oracle=False)
        except AssertionError: corruptions.append(label)
        else: raise AssertionError('accepted corruption '+label)
    out={'status':'PASS','cases':records,'corruptions_rejected':corruptions,
         'seconds':time.perf_counter()-start}
    with (ROOT/'independent_results.json').open('x') as f: json.dump(out,f,indent=2)

if __name__=='__main__': main()
