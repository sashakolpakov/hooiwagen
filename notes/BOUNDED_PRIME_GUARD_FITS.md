# Fit original physical witnesses with bounded one-prime guards

Let \(\delta\) be the normalized integer mismatch on one paid overflow chart, with \(|\delta|\le H\) certified by the exact two child score ranges. The original signed polynomial certificate uses the guard \(1-\delta^2\). A bounded alternative can be priced one small prime at a time. [Original signed fit](TARGETED_POLYNOMIAL_PREFIX.md)

Choose a finite set \(B\) of distinct primes with \(\prod_{\ell\in B}\ell>H\), and write
\[
      g_B(\delta)=1-\sum_{\ell\in B}\bigl(1-\mathbf1_{\ell\mid\delta}\bigr).
\]
Then \(g_B(0)=1\), and for every nonzero attainable mismatch at least one prime misses, so \(g_B(\delta)\le0\). The negative part is bounded in magnitude by \(|B|-1\). Given a paid bank, remove any prime whose deletion leaves a product above \(H\). Such a deletion can only increase the guard pointwise and preserves the certificate. Testing the primes in increasing order gives a simple deterministic policy before any fit. If \(H=0\), use the empty bank.

## Exact vector refinement and prefix prices

Fit \(v=f+\sum_{j=1}^d\delta^jP_j(f)\) against the signed objective \(\sum g_B(\delta)\|v\|^2/e\). The nuisance block of the negative objective is positive semidefinite because every nuisance term vanishes on a true record and the negative guard is nonnegative elsewhere. The Schur calculation therefore gives the optimum for the written dictionary. A positive trace or a positive angular direction gives a signed witness. The ordinary and restricted moments need score order only \(2d\), since each summand in the guard is an indicator.

For a fixed \(\ell\), label each child tape by its one additive mismatch residue. Pair only opposite residues at the written target and sum their marked moments. For each chart price the unrestricted tape and the sum of the individual prime-restricted tapes. It is never necessary to carry the product modulus. The same addition applies at a fixed physical prefix, with the residue of its attained reading determining the complementary suffix residue. Sign and degree do not change across the chosen prefix path. A strictly positive root yields an exact original word by following one positive child at each depth.

More generally, weights \(\lambda_\ell\ge0\) can replace the coefficients one if every foreign pass pattern has weighted miss sum at least one. For a fixed fitted direction the signed gain is linear in these coefficients and the individual measured missed masses. This allows adaptive selection of guards before any new fit. If every guard in a proposed menu gives a nonpositive fit in every angular direction, a convex combination of those same guards with the same dictionary still fails. Conditional guard choices use different information. [Adaptive factor credit](ADAPTIVE_RESIDUE_FACTOR_CREDIT.md)

## Native control

At \(n=16,p=47809,\omega=21588,e=8\), use raw degree one and the same population order after exact range rejection as the targeted signed replay. The physical linear dictionary has no positive direction on any of the 1,084 range survivors. The quadratic dictionary reaches a *positive trace* on the 333rd chart, with height bound 428 and the bank \(3,5,7,11\). Its exact root score is one. The original \(1-\delta^2\) fit on this fixture needed an angular direction for a positive root.

The bounded guard follows a genuine energy-eight word in 21 prefix prices. It pays 18,168 ordinary marked arc updates, 182,977 modular arc updates, 1,434 compatible modular pairs, and the 333 tested fits. The original signed replay has the same prefix count with a cheaper marker transfer on this fixture. The gain shown here is the availability of a positive trace certificate with two fewer orders of raw moments, not a timing advantage. The exact original half join audits the 32 shortest words and lower grades. [Bounded guard replay](../code/experiments/prime_guard_physical_prefix.py)
