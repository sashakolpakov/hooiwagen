"""Post hoc diagnostic on exactly three fixed 1,024-column lists."""
import gzip,io,json,time
import numpy as np
from flint import fmpz_mat
from check import BASE,HERE,SCALE,gram,put

def main():
    st=time.monotonic();base=BASE/'odd-graph-512-lll';G,_=gram(base/'public.gp.gz');D=len(G);N=D//2
    T=np.load(io.BytesIO(gzip.decompress((HERE/'written-degree-512.triangular.npy.gz').read_bytes())),allow_pickle=False)
    # Nearest integer with ties to even, performed entirely in integer arithmetic.
    quotient,rem=np.divmod(T,SCALE);rounded=quotient+((2*rem>SCALE)|((2*rem==SCALE)&((quotient%2)==1)))
    primitive=T//np.gcd.reduce(abs(T),axis=0)[None,:]
    candidates={'raw':np.eye(D,dtype=np.int64),'rounded_trial':rounded,'primitive_exact_trial':primitive}
    A=fmpz_mat(G.tolist());records={}
    for key,V in candidates.items():
        assert not np.any(np.tril(V,-1)) and np.all(np.gcd.reduce(abs(V),axis=0)==1)
        if key=='raw':ev=G.diagonal().tolist()
        else:
            B=fmpz_mat(V.tolist());AB=A*B
            ev=[int(sum((B[i,j]*AB[i,j] for i in range(j+1)),0)) for j in range(D)]
        records[key]=dict(energies=ev,least_energy=min(ev),least_energy_columns_one_based=[j+1 for j,e in enumerate(ev) if e==min(ev)],
                          first_quartile_energy=sorted(ev)[D//4-1],median_energy=sorted(ev)[D//2-1],
                          max_column_abs=int(np.max(abs(V))),proposals=D)
    # Held-out membership begins only after all three lists and all energies are fixed.
    native=json.loads(gzip.decompress((base/'sealed.json.gz').read_bytes()))
    for key,V in candidates.items():
        r=records[key];mod=(V%3).astype(np.int8)
        for i,j,sg in reversed(native['shears']):mod[j,:]=(mod[j,:]+sg*mod[i,:])%3
        hit=~np.any(mod[:N,:],axis=0);ix=np.nonzero(hit)[0]
        r['native_columns_one_based']=[int(j+1) for j in ix]
        r['native_energies']=[r['energies'][j] for j in ix]
        print(key,r['least_energy'],r['least_energy_columns_one_based'][:20],len(ix),min(r['native_energies'],default=None),r['proposals'])
    put(HERE/'posthoc-columns.json',(json.dumps({'seconds':time.monotonic()-st,'checks':records})+'\n').encode())
if __name__=='__main__':main()
