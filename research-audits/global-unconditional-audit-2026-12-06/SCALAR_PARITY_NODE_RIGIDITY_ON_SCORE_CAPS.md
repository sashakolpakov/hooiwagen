# Parity-node rigidity for scalar score-cap certificates

Analytical companion, 2026-12-09. Root proposed the finite-node consequence of the exact scalar parity closure, including the seed interval estimate. Proof auditor independently checked the norm argument, node count and constants. The scalar closure note remains unchanged. All four FULL private saved-copy reviews (root, proof auditor, Socratic peer and results auditor): PASS. All four FULL final repository-copy reviews: PASS.

## 1. A finite-node implication

Let K=Q(zeta_(2n)), R=O_K, n>=8 dyadic, and retain the canonical exact-score setting q=sum x_i^2, S=sum i x_i, L=sum 5^(i-1)x_i. The [scalar-parity closure proof](SCALAR_PARITY_CLOSURE_ON_EXACT_SCORE_FIBERS.md) shows that the actual q=B image of the COMPLETE degree<=D bank P(q,L), integral on S=s,q=B modulo an odd prime, is exactly Int_D(B+2Z,R). Here B,s are integers. This is the operative arithmetic premise; it says nothing about W-containing lifts.

Let X be any compact real reference on which the scalar reading L has interval image J. If a nonzero F in Int_D(B+2Z,R) satisfies

    sup_(x in X) (product_sigma |sigma(F)(L(x))|^2)^(1/n)<1,       (1)

then F(t)=0 at EVERY t in J intersect(B+2Z). Indeed some real reference point has L=t, while F(t) belongs to R. If F(t)!=0, its field norm is a nonzero integer, giving product_sigma |sigma(F)(t)|^2=|N_(K/Q)F(t)|^2>=1, contradicting(1). The reference point need not be an original lattice word. The scalar integer-valuedness is already known from the complete coefficient image.

In particular the separated supremum condition C_sep(F)=product_sigma(sup_(x in X)|sigma(F)(L(x))|^2)^(1/n)<1 implies(1). If J contains at least D+1 distinct parity nodes, no nonzero degree<=D polynomial can satisfy either condition. More generally every such nonzero contractive polynomial has degree at least the number of these nodes. This is an exact zero-count argument, with no Vandermonde conditioning or coefficient-height dependence.

## 2. The canonical seed has an exponentially wide reading interval

Take the seed S=s=-n,B=1. Its real affine sphere X0={q=1,S=-n} has center x_c=(-n/sum i^2)(1,2,...,n) and Euclidean radius

    R_B=sqrt(1-n^2/(sum i^2))>=1/2.                    (2)

For n>=8, sum i^2=n(n+1)(2n+1)/6>=4n^2/3, which proves the stated bound. The exact reading image is [L(x_c)-r_L,L(x_c)+r_L], where r_L=R_B times the norm of the projection of the L row to ker S.

Use the explicit direction v=n e_(n-1)-(n-1)e_n in ker S. It has norm at most sqrt(2)n and |L(v)|=5^(n-2)(4n-5). Consequently

    r_L>=R_B |L(v)|/||v||
        >=5^(n-2)(4n-5)/(2 sqrt(2)n)>=5^(n-2).          (3)

The final inequality holds for n>=8. All quantities in this calculation are written from the input chart, without an unknown minimum word or sampled center.

## 3. Proper reading caps and the degree requirement

For 0<h<=2 define the closed lower reading cap

    X_h={x in X0:L(x)<=L(x_c)-r_L+h r_L}.

Its exact L-image has length h r_L. Every closed real interval of length ell contains at least floor(ell/2) points of any fixed progression B+2Z. Therefore any NONZERO scalar image F satisfying(1), or the stronger separated condition, must obey

    deg F>=floor(h r_L/2)>=floor(h5^(n-2)/2).            (4)

The same statement holds for upper reading caps by reversing the interval. For h bounded below by an inverse polynomial in n, this lower bound is exponential in n. Thus no quasi-polynomial numerical degree scalar bank P(q,L), including all its acquired scalar tensor powers, supplies a nonzero strictly contractive image on these caps. If h is exponentially small, (4) may be weak; no claim for such caps is inferred.

The scalar reading ell=s+L/M on a fixed coarse-score fiber is an affine rescaling of L, so its corresponding normalized cap height and node-count conclusion are unchanged. This does not replace the affine score by a new energy metric or assert that a random cutoff has any particular height.

## 4. Exact scope and prior credit

The result uses the complete SCALAR source bank P(q,L) and its exact parity closure. It does not control scalar functions obtainable from W-containing lifts that cancel only after q=B, nor mixed F(L,W), conditioned sources other than those stated, arbitrary unitary ideals or caps not defined by this reading. In particular it is compatible with the separately proved known-center mixed capture examples and the energy-retaining mixed-image operation.

The operative predecessor is [SCALAR_PARITY_CLOSURE_ON_EXACT_SCORE_FIBERS](SCALAR_PARITY_CLOSURE_ON_EXACT_SCORE_FIBERS.md), whose fully reviewed private version was 70 lines through(4), SHA457ea17bc172558899a607d57619d2a172d6be3fde1f0d1e359ba1d1b0a915de. Its proof reproduces all local arithmetic used here. The finite-root-count and nonzero-integer-norm principles are elementary; no new external continuous-metric envelope is imported.

All four FULL private and final repository-copy analytical reviews, plus the exact README integration: PASS.
