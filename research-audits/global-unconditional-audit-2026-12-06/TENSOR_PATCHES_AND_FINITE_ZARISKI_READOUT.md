# From product-width tensor patches to a finite polynomial quotient

Research note, 10 December 2026. This is the direct composition of the product-width tensor-section theorem with the complete-prefix univariate reader. It specifies how an acquired approximation of the actual values yields enough equations for finite readout. The quantitative patch test and a minimum-bearing patch family remain hypotheses; a triangulation by itself is not asserted to pass them.

Let K=Q(zeta_(2n)), n>=2 dyadic, and R=Z[zeta_(2n)]. Let V_k be the full K-space of monomials X^a with 0<=a_i<=k in s variables, and put P=(k+1)^s. For a in K^s write v(a)=(a^b)_b in K^P, with the constant coordinate equal to one. The pairing of coefficients and values is the ordinary K-bilinear pairing, so <f,v(a)>=f(a).

Fix a written nonzero d in K, allowing d=1, and put w(a)=d v(a). Suppose a written full R-lattice Gamma in K^P contains w(a) for every protected tuple a. The common scalar does not alter their annihilating equations, but every metric and patch bound below is imposed on the actual integral feature w(a), not on v(a) unless d=1. In particular rho_H(w(a))=|Norm_(K/Q)(d)|^(2/n)rho_H(v(a)); denominator clearing cannot be omitted from the bound. Gamma is the actual value module used by the algorithm. Its acquisition and all denominators are charged; merely taking an unspecified span of protected values would not construct it.

## 1. A small actual section is enough

Suppose an algorithm has acquired a K-subspace S of dimension r<=k that contains all protected w(a), equivalently all v(a), since d is nonzero. Set

    W={f in V_k : <f,S>=0}.

Then codim W=r, and all protected tuples annihilate W. The univariate reader gives nonzero f_i(X_i) in W of degree at most r by finding a dependence among 1,X_i,...,X_i^r modulo W. A nonzero constant certifies that the protected set is empty. Otherwise the K-root sets of these s polynomials contain all protected tuples, and there are at most r^s<=P trial tuples. Each trial is checked against W and the original validity predicates.

In fact the algebra K[X_1,...,X_s]/(W) has dimension at most r, including multiplicities. The separate univariate equations reduce every polynomial into the original degree box, so V_k/W surjects onto this algebra. To acquire it explicitly, form A_0=K[X]/(f_1,...,f_s), of dimension at most r^s, and span the products of its monomial basis with a reduced basis of W. There are at most P^2 products. Their quotient gives the algebra and its multiplication matrices by exact linear algebra. No radicality or generic-position premise is needed.

This argument requires only a small section of the value space; it does not require a second successful coefficient-lattice search after the section has been found.

## 2. Geometric-mean retention in a canonical prefix

Let H be a written rational invariant positive Gram on Gamma. At the n/2 complex places write its local Hermitian forms H_sigma, and define

    rho_H(v)=GM_sigma H_sigma[v_sigma].

For nonzero v, rho_H(v) is exactly the squared normalized covolume of the R-line Rv. Indeed the power basis of R is orthonormal for Tr(x bar x)/n; the Fourier change of basis diagonalizes its weighted Gram with each complex local value repeated at the conjugate place. This remains true inside a nonfree ambient module.

Take the largest actual canonical prefix Z whose graded squared slopes are at most one. It contains every v in Gamma with rho_H(v)<=1. To prove this, project v to Gamma/Z in the H-metric. At every place orthogonal projection decreases its squared norm. A nonzero projected vector would therefore generate an R-line of squared scale at most one, whereas the first canonical slope of Gamma/Z is greater than one. Saturating that line only decreases its scale, giving a contradiction. Thus v belongs to Z.

Consequently, if the acquired prefix has native rank at most k, Section 1 applies to S=KZ immediately. Rank is measured on the actual returned prefix. Canonical comparisons can use exact rational Gram determinants; equality at one is included here.

## 3. A sufficient product-width condition for the rank bound

Suppose G is an invariant Gram integral on the actual Gamma. At each complex place take a subspace S_sigma of dimension r with 1<=r<P, G-orthogonal projections P_sigma,Q_sigma, and positive radii eps_sigma<=R_sigma. The local planes need not be conjugates of one K-subspace. Consider

    H_sigma[v]=(1/2)||P_sigma v||_G^2/R_sigma^2
                   +(1/2)||Q_sigma v||_G^2/eps_sigma^2.             (1)

For now assume that the resulting ordinary invariant H is rational and written. If every protected actual feature satisfies rho_H(w(a))<=1, it is retained by Section 2. It is sufficient, but not necessary, to have the two local norm bounds R_sigma and eps_sigma separately for w(a) at every place.

Put A=GM R_sigma and b=GM eps_sigma. If

    A^r b < 2^(-(r+1)/2),                                           (2)

then every actual R-submodule of Gamma of native rank q>r has squared normalized covolume greater than one in H.

Here is the determinant proof. The q smallest relative eigenvalues of H_sigma with respect to G_sigma have product at least

    2^(-q) R_sigma^(-2r) eps_sigma^(-2(q-r)).

The determinant of G on any actual ordinary sublattice is a positive integer, hence at least one. Multiplying the restricted complex determinants over the places and taking the ordinary squared normalized covolume gives the lower bound

    g_H(B)>= (1/2) A^(-2r/q) b^(-2(q-r)/q).                        (3)

Because A>=b, the right side is increasing in q. Its value at q=r+1 is greater than one by (2). Thus (3) proves the assertion for all q>r, without enumerating submodules.

If the retained canonical prefix had native rank greater than r, the product of its graded slopes, all at most one, would give its squared scale at most one. This contradicts (3). Hence its native rank is at most r. When r<=k, the finite quotient and all trial roots of Section 1 follow.

For irrational ideal patch data, use an acquired rational invariant H' with

    (1-tau)H <= H' <= H

and the certified strict margin

    (1-tau)(1/2)(A^r b)^(-2/(r+1))>1.                              (4)

The upper bound preserves retention at every place; the lower bound and (3) preserve the rank conclusion. Constructing and certifying this approximation, including the projector precision, is part of patch acquisition. One may instead supply a written rational metric with an independently proved submodule rank bound. A numerical approximation without a certified margin is not used as an exact equation.

## 4. Algorithm and price

The algorithm receives the actual Gamma, rational H or H', the feature map, and the proved retention and rank certificates. It computes one canonical filtration, takes the prefix through squared slope one, and forms its K-annihilator in the full degree box. It then acquires the univariate equations, finite quotient, and complete K-root list as in Section 1, and invokes the charged original-word reader on every surviving tag.

All linear algebra and root trials are polynomial in the written dimensions, heights and P. The canonical call has the primary fixed-rank cost

    exp(O(P^4 log^2(2n)+P^8)) beta^C.

This is expected Las Vegas cost when recognized failures of the bounded canonical call are retried. Alternatively retain a declared failure probability and charge independent repetitions across the entire finite patch bank. Every accepted filtration is correct; no useful-branch postselection is implicit.

Thus fixed P gives strict quasipolynomial time in n; polylogarithmic P gives the displayed general quasipolynomial regime. A large tensor rank is not free. Every failed patch and every original-word fiber must be counted in the outer portfolio. At least one patch must protect a genuine original minimum for this to solve exact SVP.

This supplies the precise passage suggested by local subdivision: small residuals in an acquired tensor metric force a low-rank arithmetic section, and that section forces a finite polynomial quotient. Solving its equations has no additional coefficient-versus-root uncertainty penalty. The remaining geometric question is whether an affordable input-derived family of patches satisfies the retention and rank tests for one original minimum on every target input.

## Sources

The product-height and local-width argument is developed in `research-audits/dyadic-single-row/TENSOR_SECTIONS_FROM_THE_PRODUCT_OF_LOCAL_PATCH_WIDTHS.md`. The finite quotient and reader are developed in [Complete canonical prefixes and finite polynomial readout](COMPLETE_CANONICAL_PREFIXES_AND_FINITE_POLYNOMIAL_READOUT.md), whose independently reviewed source has SHA256 `10a03abbba571aaf0c0e3708489d1d9b922ee84e41466eca5860b39108065eed`. This note writes their direct value-space composition explicitly, retaining the actual lattice, native rank, product rather than per-place bound, and separate original-word reader. No mathematical programs, tests or numerical experiments were run.
