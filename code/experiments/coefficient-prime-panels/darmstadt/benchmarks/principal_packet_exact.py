"""Independent closed multiplier-ball check by fraction-free exact Schur enumeration."""
import argparse,hashlib,itertools,json,math,re,subprocess,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
AUTH={512:'3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf',
      1024:'f9d90473ab874961eb5c6c9160c055373044f018f6365485892df66bca380440'}
def sha(b):return hashlib.sha256(b).hexdigest()
def pack(H,C):return (str(len(H))+' '+str(C)+'\n'+'\n'.join(' '.join(map(str,row))for row in H)+'\n').encode()
def walk(H,C,wall,kernel):
    proc=subprocess.run([str(kernel.resolve()),str(wall)],input=pack(H,C),capture_output=True,check=True,timeout=wall+8)
    status,nodes,count,setup,search=proc.stderr.decode().split()
    vectors=[]
    for line in proc.stdout.splitlines():
        tags=line.split();assert tags[0]==b'V' and len(tags)%2
        xs=[0]*len(H)
        for i,x in zip(tags[1::2],tags[2::2]):
            i,x=int(i),int(x);assert 0<=i<len(H) and x and not xs[i];xs[i]=x
        vectors.append(tuple(xs))
    assert int(count)==len(vectors)==len(set(vectors))
    return dict(status=status,visited=int(nodes),minorant_leaves=int(count),fraction_free_setup_seconds=float(setup),walk_seconds=float(search)),vectors
def ctrl(kernel):
    H=[[8,1,-1,2],[1,6,1,0],[-1,1,7,2],[2,0,2,8]]
    assert min(H[i][i]-sum(abs(a)for j,a in enumerate(H[i])if i!=j)for i in range(4))>=3
    S={v for v in itertools.product(range(-3,4),repeat=4)if sum(c*b*a for i,c in enumerate(v)for b,a in zip(v,H[i]))<=26}
    r,got=walk(H,26,8,kernel);assert r['status']=='complete' and S==set(got)
    return len(S)
def run(instance,source,kernel):
    start=time.monotonic();control=ctrl(kernel)
    saved=json.loads(source.read_bytes())
    n=saved["rank"];w=saved["generator"]
    assert len(w)==n and saved["official_sha256"]==AUTH[n]
    raw=instance.read_bytes()
    assert sha(raw)==AUTH[n]
    lines=raw.splitlines();P=int(re.findall(rb'-?\d+',lines[0])[0]);root=-int(re.findall(rb'-?\d+',lines[1])[0])%P
    powers=[pow(root,j,P)for j in range(n)];assert pow(root,n,P)==P-1 and sum(a*p for a,p in zip(w,powers))%P==0
    n0=n//128; sites=[i for i in range(n) if w[i]]
    assert len({i%n0 for i in sites})==1
    residue=sites[0]%n0;v=w[residue::n0]; k=len(v);assert k==128
    rows=[v]
    for _ in range(k-1):rows.append([-rows[-1][-1]]+rows[-1][:-1])
    # Direct autocorrelation Toeplitz Gram. Check an independently chosen off-diagonal.
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    a=[dot(v,b)for b in rows];G=[[a[abs(i-j)] for j in range(k)]for i in range(k)]
    assert G[41][92]==dot(rows[41],rows[92])
    A=dot(v,v);assert A==saved['generator_grade']
    C=1<<20
    H=[[(2*C*g+A)//(2*A)-(65 if i==j else 0)for j,g in enumerate(row)]for i,row in enumerate(G)]
    # Exact matrix inequality by strict diagonal dominance in the original units.
    E=[[C*g-A*h for g,h in zip(r,s)]for r,s in zip(G,H)]
    assert all(E[i][i]>sum(abs(z)for j,z in enumerate(row)if i!=j) for i,row in enumerate(E))
    reported,coeffs=walk(H,C,max(1,min(229,math.floor(232-(time.monotonic()-start)))),kernel)
    physical=set();kept=[]
    for c in coeffs:
        used=[(i,z)for i,z in enumerate(c)if z]
        assert sum(b*h*H[i][j] for i,b in used for j,h in used)<=C
        vector=tuple(sum(co*rows[i][j]for i,co in used) for j in range(k))
        grade=dot(vector,vector)
        assert grade==sum(b*h*G[i][j] for i,b in used for j,h in used)
        if grade<=A and grade>0:
            assert sum(x*y for x,y in zip(vector,powers[residue::n0]))%P==0
            physical.add(vector);kept.append((grade,c))
    if reported['status']=='complete':
        assert (0,)*k in coeffs and set(map(tuple,rows))<=physical
    first=min((g for g,_ in kept),default=None)
    vectors={x for x in physical if dot(x,x)==first}
    base={tuple(r)for r in rows}|{tuple(-x for x in r)for r in rows}
    out=dict(rank=n,physical_generator_grade=A,source_generator_sha256=sha(json.dumps(w,separators=(',',':')).encode()),official_hnf_sha256=AUTH[n],
             first_child_coordinate=residue,orthogonal_classes=n0,child_rank=k,normalized_minorant_cap=C,
             all_rounded_residual_rows_strictly_diagonally_dominant=True,control_signed_vectors_including_zero=control,**reported,
             child_nonzero_in_original_cap=len(physical),least_observed_original_grade=first,child_signed_at_minimum_observed=len(vectors),
             original_cap_equals_signed_generator_rotations=physical==base,expect_complete_if_status_is_complete=True,
             child_signed_set_sha256=sha(json.dumps(sorted(vectors),separators=(',',':')).encode()),
             full_principal_first_signed=n0*len(vectors) if reported['status']=='complete' else None,
             full_principal_minimum=first if reported['status']=='complete' else None,
             elapsed_seconds=time.monotonic()-start)
    oracle=saved['independent_gmp']
    for key in ('status','visited','minorant_leaves','full_principal_minimum','full_principal_first_signed','child_signed_set_sha256'):
        assert out[key]==oracle[key], key
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('instance',type=Path)
    parser.add_argument('source',type=Path)
    parser.add_argument('kernel',type=Path)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions')
    run(args.instance,args.source,args.kernel)
