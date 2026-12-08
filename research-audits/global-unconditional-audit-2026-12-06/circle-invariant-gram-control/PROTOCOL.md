# Frozen exact circle-invariant Gram control

This is one algebra verification, not an optimizer timing comparison. Freeze all source files and this protocol before any kernel/Gram construction. Preserve any failure. Run once under a 30-second aggregate resource cap, including independent checks; the elapsed time only documents that cap.

Use four real variables, `G=diag(1,1,4,4)`, `T=diag([[0,-1],[1,0]],[[0,-1],[1,0]])`, and `D=diag(0,0,1,1)`. The acquired quadratic polynomial `q_D=x^T G D x` has exact integer-value divisor 4. Normalize `P=q_D/4=x3^2+x4^2`. The fixed cap is B=3. Use K=2 and K=4, with the invariant column `W=P^(K/2)`.

Also use the fixed ordinary unimodular matrix

    V = [[1,1,1,1], [1,2,3,3], [1,2,2,2], [1,2,3,4]],

whose determinant is -1. Transport by `G'=V^T G V`, `T'=V^-1 T V`, `D'=V^-1 D V`, and `P'(x)=P(Vx)`. No transport or parameter is chosen after seeing results.

For each coordinate system and degree, expand independently in x and y the kernels

    canonical: (x^T G y)^K,
    corrected: ((x^T G y)^2+(x^T G T y)^2)^(K/2).

Use all ordinary degree-K monomials: coefficient matrices have sizes 10 and 35. Save the full integer matrices, W coefficient vector, rational solutions of `M u=W`, and dual pairings `W^T u`. The corrected matrix is singular; require exact solvability, and do not silently invert it or replace it by a numerical pseudoinverse. Verify both matrices are positive semidefinite and have diagonal polynomial `q(x)^K`. Verify the action, projector, content/divisor, and infinitesimal circle invariance of P and W exactly.

The predeclared canonical dual norms are 1/8 at K=2 and 1/96 at K=4. The corresponding cap products are 9/8 (fails) and 27/32 (passes). Naively squaring the degree-two dual norm gives 1/64, whose cap product 81/64 fails. The corrected dual norms are 1/16 and 1/256, with cap products 9/16 and 81/256, both passing. The ratio of corrected to canonical dual norms is `binom(K,K/2)/2^K`. All outcomes, including failed sufficient tests, are retained.

An independent checker imports no constructor. It rebuilds the canonical Gram by ordered tensor features and the corrected Gram by complex monomial features for `z1=(Vx)1+i(Vx)2` and `z2=2((Vx)3+i(Vx)4)`. For K=2s the latter feature weights are `binom(s,a) binom(s,b)` on `z1^a z2^(s-a) conjugate(z1)^b conjugate(z2)^(s-b)`. Real and imaginary coefficient outer products give an independent PSD decomposition. The checker independently solves the rational systems and verifies all pairings, transports, content and diagonal identities. It then enumerates complete energy<=3 coordinate boxes using exact inverse-Gram bounds; both full balls must contain 9 vectors and lie in ker D. It must reject changed dual norms, a changed corrected-Gram entry, and a false integer divisor.

This control demonstrates a real benefit from recomputing higher-degree dual norms and from changing the Gram representative on the same variables. The elementary inequality `q>=4P` already gives the same exclusion here. Therefore it does not establish hard-instance SVP coverage, global bank selection, or a quasipolynomial acquisition algorithm. No previous frozen panel is rerun.
