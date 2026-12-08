"""Recompute all pair energies using squared distances in the public output frame."""
import gzip,io,json,time
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from flint import fmpz_mat
HERE=Path(__file__).resolve().parent;SRC=HERE.parents[1]/'odd-graph-block-distance/holdout-401-pairs'
DATA=HERE.parent/'rounded-gs-scramble-holdout/data'
def arr(p):return np.load(io.BytesIO(gzip.decompress(p.read_bytes())),allow_pickle=False)
def main():
    st=time.monotonic();G=arr(DATA/'20261206512401.public.npy.gz');Q=fmpz_mat(G.tolist());d=len(G)
    F=fmpz_mat(arr(SRC/'full-frame.npy.gz').tolist())
    L=np.linalg.cholesky(G);m=2**36;t=solve_triangular(L.T,np.diag(L.diagonal()),lower=False)
    q,r=np.divmod(np.rint(t*m).astype(np.int64),m);V=q+((2*r>m)|((2*r==m)&(q%2==1)))
    # Frame readings give integer Euclidean coordinates scaled by sqrt(6).
    R=F.transpose()*Q;assert R*F==6*fmpz_mat(np.eye(d,dtype=np.int64).tolist())
    B=fmpz_mat(np.column_stack((np.eye(d,dtype=np.int64),V)).tolist());Y=R*B
    A=np.array((Y.transpose()*Y).tolist(),dtype=np.int64)
    assert int(abs(A).max())<2**57 and np.all(A%6==0)
    A//=6;diag=A.diagonal();records={};hits=[];processed=0
    for i in range(2*d):
        for lo,hi,group in ([(i,d,'raw/raw'),(d,2*d,'raw/rounded')] if i<d else [(i,2*d,'rounded/rounded')]):
            for sign in (-1,1):
                costs=diag[i]+diag[lo:hi]+2*sign*A[i,lo:hi]
                assert min(costs)>=0
                low=costs[costs>0];c=records.setdefault((group,sign),dict(total=0,zero=0,minimum=None,ties=0,bounded=0))
                c['total']+=len(costs);c['zero']+=len(costs)-len(low);c['bounded']+=int(((costs>0)&(costs<=36)).sum());processed+=len(costs)
                if len(low):
                    best=int(low.min());nt=int((low==best).sum())
                    if c['minimum'] is None or best<c['minimum']:c['minimum']=best;c['ties']=nt
                    elif best==c['minimum']:c['ties']+=nt
                for jj in np.flatnonzero((costs>0)&(costs<=36)):
                    hits.append([group,sign,int(i%d+1),int((lo+jj)%d+1),int(costs[jj])])
    old=json.loads((SRC/'result.json').read_bytes())
    for g in old['groups']:
        rr=records[g['family'],g['sign']]
        assert [rr[k] for k in ('total','zero','minimum','ties','bounded')]==[g[k] for k in ('representations','zero','minimum_positive','minimum_ties','bounded')]
    assert processed==2*(2*d)*(2*d+1)//2 and hits==[['rounded/rounded',-1,847,912,18]]
    out=dict(elapsed=time.monotonic()-st,total=processed,positive_through_36=hits,zero_representations=sum(x['zero'] for x in records.values()),
            groups=[dict(family=a,sign=b,**g) for (a,b),g in records.items()],all_group_counts_and_minima_equal=True)
    with (HERE/'401-extension-audit.prices.json').open('x') as f:json.dump(out,f,indent=2)
    print(out['elapsed'],processed,hits)
if __name__=='__main__':main()
