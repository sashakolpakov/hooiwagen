"""Exact structural audit; no SVP search or old solver imports. Run once."""
import hashlib, json, math, time
from pathlib import Path
from flint import fmpz_mat as Mat
HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'basis-direction-product-bank/panel.json'
def eye(n): return Mat([[int(i==j) for j in range(n)] for i in range(n)])
def block(a,b,c,d):
    return Mat([list(x)+list(y) for x,y in zip(a.tolist(),b.tolist())]
               +[list(x)+list(y) for x,y in zip(c.tolist(),d.tolist())])
def run():
    started=time.perf_counter(); raw=SOURCE.read_bytes()
    case=json.loads(raw)['cases'][3]; inp=case['input']; n=inp['n']
    g=Mat([[int(x) for x in row] for row in inp['G']])
    j=Mat([[int(x) for x in row] for row in inp['J']])
    basis=Mat([[int(x) for x in row] for row in case['U']])
    ident,zero=eye(n),Mat(n,n)
    shift=Mat([[int(i==k+1)-int(i==0 and k==n-1) for k in range(n)] for i in range(n)])
    assert j==block(shift,zero,zero,shift) and j.transpose()*g*j==g
    assert abs(basis.det())==1 and int(g[n,n])%2==0
    modulus=math.isqrt(int(g[n,n])//2)
    assert modulus>0 and 2*modulus**2==int(g[n,n])
    assert all(g[n+i,n+k]==2*modulus**2*int(i==k) for i in range(n) for k in range(n))
    hrows=[]
    for i in range(n):
        row=[]
        for k in range(n):
            entry=int(g[n+i,k]); assert entry%modulus==0
            entry=entry//modulus-int(i==k); assert entry%2==0
            row.append(entry//2)
        hrows.append(row)
    h=Mat(hrows); assert h*shift==shift*h
    chart=block(ident,zero,h,modulus*ident)
    ambient=block(3*ident+shift+shift.transpose(),ident,ident,2*ident)
    assert chart.transpose()*ambient*chart==g and j*chart==chart*j
    factors=Mat([list(row)+[0]*n for row in (ident+shift).tolist()]
                +[list(row)+list(row) for row in ident.tolist()]
                +[[0]*n+list(row) for row in ident.tolist()])
    assert factors.transpose()*factors==ambient
    rg=basis.transpose()*g*basis
    incumbent=min(int(rg[k,k]) for k in range(2*n))
    column=next(k for k in range(2*n) if rg[k,k]==incumbent)
    grid=math.gcd(*(int(g[i,k])*(1 if i==k else 2) for i in range(2*n) for k in range(i,2*n)))
    cap=(incumbent-1)//grid*grid
    determinant=int(g.det()); volume=math.isqrt(determinant)
    assert volume**2==determinant and volume==modulus**n*(2**n+1)
    # All rank-two orthogonal frames have index c>=1 and product content C=1.
    pair_num,pair_den=cap**n,2**n*volume; assert pair_num>=pair_den
    scans=[]
    for length in range(1,min(n,16),2):
        u,power=Mat(n,n),ident
        for _ in range(length): u+=power; power=shift*power
        detu=int(u.det()); assert abs(detu)==1
        v=u*h; coeffs=[int(v[i,0]) for i in range(n)]
        rebuilt,power=Mat(n,n),ident
        for coefficient in coeffs: rebuilt+=coefficient*power; power=shift*power
        assert rebuilt==v
        scans.append(dict(length=length,determinant=detu,numerator_coefficients=coeffs,
                          support=[i for i,x in enumerate(coeffs) if x],
                          degree=max((i for i,x in enumerate(coeffs) if x),default=-1)))
    recurrence=min(scans,key=lambda x:(x['length']-1+max(0,x['degree']),x['length']))
    memory=recurrence['length']-1+max(0,recurrence['degree'])
    assert recurrence['length']==7 and recurrence['degree']==4
    return dict(status='PASS',scope='Structural identities only; no minimum proof or decoder run.',
                source=str(SOURCE.relative_to(HERE.parent)),source_sha256=hashlib.sha256(raw).hexdigest(),
                source_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                case_id=inp['id'],n=n,modulus=modulus,
                recovered_graph_coefficients=[int(h[i,0]) for i in range(n)],
                three_square_factorization_verified=True,incumbent=incumbent,
                incumbent_original_word=[int(basis[i,column]) for i in range(2*n)],
                energy_grid=grid,rounded_cap=cap,determinant=str(determinant),volume=str(volume),
                universal_pair_ratio_floor=[str(pair_num),str(pair_den)],geometric_sum_trials=scans,
                selected_recurrence=recurrence,direct_residue_memory=memory,
                direct_residue_state_bound=modulus**memory,seconds=time.perf_counter()-started)
if __name__=='__main__':
    with (HERE/'result.json').open('x') as output:
        try: result=run()
        except Exception as exc: result=dict(status='FAIL',error_type=type(exc).__name__,error=str(exc))
        json.dump(result,output,indent=2); output.write('\n')
    print(json.dumps({k:result[k] for k in ('status','seconds','direct_residue_state_bound') if k in result}))
    raise SystemExit(result['status']!='PASS')
