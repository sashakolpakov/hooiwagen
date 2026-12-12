"""Retrospectively archive the integral actions on three frozen Gram-only presentations."""
import gzip,hashlib,io,json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'klein-basis-overhead'))
from public_orbit_check import make_mark

def sha(b):return hashlib.sha256(b).hexdigest()
def npy(a):
    s=io.BytesIO();np.save(s,a,allow_pickle=False);return s.getvalue()
def raw(p):return gzip.decompress(p.read_bytes())
def arr(b):return np.load(io.BytesIO(b),allow_pickle=False)
def main():
    seeds=(20261206512401,20261206512402,20261206512403)
    assert all(not (HERE/'data'/f'{s}.public-J.npy.gz').exists() for s in seeds)
    result=[]
    for seed in seeds:
        start=time.monotonic()
        gram=raw(HERE/'data'/f'{seed}.public.npy.gz');G=arr(gram)
        steps=json.loads(raw(HERE/'data'/f'{seed}.sealed.json.gz'))
        J=make_mark(steps,G)
        # Undo each similarity and confirm both recovered blocks are the standard
        # negacyclic signed shift; its 512th power is -I on each integral basis vector.
        K=J.copy()
        for i,j,sg in reversed(steps):
            assert max(abs(K[:,i]).max(),abs(K[:,j]).max(),abs(K[i,:]).max(),abs(K[j,:]).max())<2**59
            K[j,:]+=sg*K[i,:];K[:,i]-=sg*K[:,j]
        n=512;A=np.roll(np.eye(n,dtype=np.int64),1,axis=0);A[0,-1]=-1
        expected=np.kron(np.eye(2,dtype=np.int64),A)
        assert np.array_equal(K,expected) and J.shape==(1024,1024)
        reference=HERE/'orbit-lifts'/f'{seed}.public-J-mod3.npy.gz'
        reduced=npy((J%3).astype(np.uint8))
        if reference.exists():assert reduced==raw(reference)
        payload=npy(J);archive=gzip.compress(payload,mtime=0)
        path=HERE/'data'/f'{seed}.public-J.npy.gz'
        with path.open('xb') as f:f.write(archive)
        assert raw(path)==payload
        result.append(dict(seed=seed,public_gram_sha256=sha(gram),path=str(path.relative_to(HERE)),
            uncompressed_npy_sha256=sha(payload),gzip_sha256=sha(archive),file_bytes=len(archive),
            mod3_npy_sha256=sha(reduced),previous_mod3_byte_equal=True if reference.exists() else None,
            int64_g_isometry_exact=True,reverse_similarity_to_standard_blocks=True,J_power_512_is_minus_I=True,
            seconds=time.monotonic()-start))
        print(seed,sha(payload),flush=True)
    record=dict(purpose='Retrospective fixture inputs; the frozen supplier used only its Gram.',
                make_mark_file_sha256=sha((HERE.parent/'klein-basis-overhead'/'public_orbit_check.py').read_bytes()),cases=result)
    with (HERE/'integral-action-archive.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
if __name__=='__main__':main()
