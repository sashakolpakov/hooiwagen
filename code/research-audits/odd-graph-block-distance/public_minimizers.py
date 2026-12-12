"""Transport the 1,024 unsigned numerator axes to the archived written Gram.

The native block certificate establishes completeness. Here direct integer
Gram products verify all the transported axes and their mutual orthogonality.
"""
import gzip
import json
from hashlib import sha256
from time import monotonic

import numpy as np

from certify import BINARY, FIXTURE, N, PUBLIC_SHA, public_graph


def axes_in_written_basis():
    slope, _, _ = public_graph()
    raw = gzip.decompress((FIXTURE / "public.gp.gz").read_bytes())
    assert sha256(raw).hexdigest() == PUBLIC_SHA
    gram = np.array([np.fromstring(row.split(b"=[", 1)[1][:-2], dtype=np.int64, sep=",")
                     for row in raw.splitlines()[1:]])
    support = {k*(N//16) for k in BINARY}
    lifts = np.array([next(a for a in range(6) if a % 2 == (j in support)
                           and a % 3 == int(slope[j])) for j in range(N)])
    delta = np.arange(N)[:, None] - np.arange(N)[None, :]
    mult = lifts[delta % N]*np.where(delta >= 0, 1, -1)
    eye = np.eye(N, dtype=np.int64)
    words = np.block([[6*eye, np.zeros_like(eye)], [-mult, eye]])
    sealed = json.loads(gzip.decompress((FIXTURE / "sealed.json.gz").read_bytes()))
    for i, j, sign in sealed["shears"]:
        assert max(abs(words[j]).max(), abs(words[i]).max()) < 2**59
        words[j] -= sign*words[i]
    cap = int(abs(gram).max())*(2*N*int(abs(words).max()))**2
    assert cap < 2**63
    transport = words.T @ (gram @ words)
    assert np.array_equal(transport, 6*np.eye(2*N, dtype=np.int64))
    return words


if __name__ == "__main__":
    start = monotonic()
    w = axes_in_written_basis()
    # Canonical hash order is all positive columns first, then their negatives.
    h = sha256()
    for sign in (1, -1):
        h.update(np.asarray(sign*w.T, dtype=">i8").tobytes(order="C"))
    print(json.dumps(dict(original_dimension=w.shape[0], signed_words=2*w.shape[1],
                          mutual_gram_diagonal=6, all_off_diagonal_entries_zero=True,
                          max_written_coordinate=int(abs(w).max()),
                          signed_words_sha256=h.hexdigest()), indent=2))
    print(f"Seconds {monotonic()-start:.3f}")
