The fixed binary-unit / deterministic exact-LLL / nearest-plane proposal
has a promised rank-one nonfree input with success probability zero.
This refutes that proposal's uniform success conjecture. It does not
refute quasipolynomial quantum exact SVP by another algorithm.

Use the original degree-32 nonfree module in `nonfree_class.json`, with
metric \(q(x)=x^{\mathsf T}Gx\), scalar action \(J\),
\(\Pi=1-J\), \(K=\Pi L\), and \(C=e_1+K\).
The previously verified base certificates give
\(\lambda_1(L)^2=3\), \(\lambda_1(K)^2=4\).
Define

\[
Q(x)=q(x)+q((1+J^4)x)+q((1-J^8)x)
              +q((1+J^{10})x)+q((1+J^{12})x).
\]

Each of the four binomials is a nonzero scalar in
\(\mathbb Q(\zeta_{64})\), hence injective. Each maps \(L\)
into \(K\), because modulo \(\Pi\) it equals zero. Thus
\(Q(x)\ge3+4\cdot4=19\) for every \(x\in C\), and
\(Q(y)\ge4+4\cdot4=20\) for \(0\ne y\in K\).

The sparse witness \(v=-e_9\) satisfies \(v\in C\),
\(q(v)=3\), and all four filtered energies equal four. Therefore

\[
\boxed{\min_{x\in C}Q(x)=19<20\le\lambda_1(K,Q)^2.}
\]

This is an integral invariant metric on the same nonfree module.
In particular it satisfies exactly the required primitive kernel-gap
promise with threshold \(B=19\).

For every one of the 64 prescribed bases
\(M_s=\Pi W_sT_s\), where \(T_s\) is the output of the fixed
deterministic exact LLL routine, the entire randomized nearest-plane
support was replayed using exact rationals. There are 31 distinct
kernel bases. Every support has two or four leaves, with total mass
one, and every leaf has \(Q\)-energy at least 23. The attained
per-basis minimum energies are

\[
\{23,25,33,37,39,41,43,45,47,49,51,57,63,65,67,85\}.
\]

Hence every basis has good probability zero, and so does the full
uniform mixture. Amplitude amplification of this proposal cannot
produce a vector of energy at most 19.

`profile_cover_probe.json` stores the exact metric and all 64 generated
bases. `profile_cover_counterexample.json` stores the sparse witness,
its coset coordinates, all filter energies and the complete support
checks. Replay also verifies \(\Pi^{-1}M_s\) is an integer
unimodular matrix for every distinct basis. This independent support
verification does not use completeness of the original minimum list.
The original list was used only to discover the exposed profile.

Reconstruct the deterministic bases and targeted search with
`python3 experiments/profile_cover_probe.py`. Replay the stored
counterexample without repeating LLL with
`python3 experiments/profile_cover_probe.py --replay-counterexample`.
The underlying base minimum/kernel certificates remain the stated
dependency; no new Lean theorem is asserted.
