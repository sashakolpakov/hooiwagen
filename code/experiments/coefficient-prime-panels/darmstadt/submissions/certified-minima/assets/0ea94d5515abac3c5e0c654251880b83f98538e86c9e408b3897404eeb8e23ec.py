"""Transport the complete rank-52 certificate between both published conductors."""
import json
from pathlib import Path

from verify import actual_input, integers, sha

here = Path(__file__).resolve().parent
n = 52
p, src, src_rows, _, src_provenance = actual_input(n, 53, 0)
q, dst, dst_rows, _, dst_provenance = actual_input(n, 106, 0)
assert p == q and pow(-dst[1],53,p) == 1
k, = [r for r in range(1,53) if pow(-dst[1], r, p) == src[1]]
offset = (52*(1-k))%53
slots = [(k*i+offset)%53 for i in range(n)]
assert sorted(slots) == list(range(n))

def transport(x):
    y = [0]*n
    for i,j in enumerate(slots):
        y[j] = x[i] if j%2 == 0 else -x[i]
    return y

factor = pow(-dst[1], offset, p)
assert all((-1)**j * dst[j] % p == (factor*src[i])%p for i,j in enumerate(slots))
assert all(sum(a*b for a,b in zip(transport(row),dst))%p==0 for row in src_rows)
# Signed permutation is orthogonal, and the two verified HNFs have equal index p.
source_file = here/'closed-52-53.json'
certificate = json.loads(source_file.read_bytes())
assert certificate['provenance'] == src_provenance
published_file = here/'published-52-53.txt'
published = integers(published_file.read_bytes())
assert len(published)==n and published in (certificate['original_coefficient_word'],
                                            [-a for a in certificate['original_coefficient_word']])
assert (published[0]-sum(published[i]*src_rows[i][0] for i in range(1,n)))%p==0
x = transport(certificate['original_coefficient_word'])
mu = sum(a*a for a in x)
assert mu==certificate['certified_minimum_squared']
assert (x[0]-sum(x[j]*dst_rows[j][0] for j in range(1,n)))%p==0
print(json.dumps(dict(dimension=n,conductor=106,seed=0,provenance=dst_provenance,
                      certified_minimum_squared=mu,original_coefficient_word=x,
                      complete_signed_shell_size=certificate['complete_signed_shell_size'],
                      isometric_source='closed-52-53.json',source_receipt_sha256=sha(source_file.read_bytes()),
                      permutation_multiplier=k,permutation_offset=offset,
                      public_source_word_credit='Bal Khadka and Spyros Magliveras (2013)',
                      public_source_word_url='https://www.latticechallenge.org/ideallattice-challenge/solution.php?id=256&filename=alphasvphalloffame.txt',
                      public_source_word_sha256=sha(published_file.read_bytes()),
                      equal_index=str(p),source_program_sha256=sha(Path(__file__).read_bytes())),indent=2))
