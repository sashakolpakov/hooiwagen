# A scoped boundary for primitive product-only hypotheses

The [mixed-product value-ideal algorithm](MIXED_PRODUCT_VALUE_IDEAL_NORMALIZATION.md)
prices full normalization of one supplied product. The following exact
bound limits the continuous-bound-plus-integrality verifier for such
products. It does not cover linear combinations, known-zero conditioning,
or bounds established under additional arithmetic constraints.

Let E=Q(zeta_(2f)), with dyadic f, contain Q(i), and put m=f/2. Use the
coefficient trace normalization in which O_E has covolume one. Let L
have E-rank two and an integral unimodular physical metric q=av(h).
No free O_E-basis is assumed.

For a nonzero E-linear form ell, put I=ell(L), eta=ell H^(-T) bar(ell)^T,
and let g generate N_rel(I). Its sharp primitive norm-ray constant is

    kappa_ell=Norm_F(eta)/|g|^2,       F=E^+.

The orthogonal quotient identifies the image ideal I with metric
av(|y|^2/eta), whose covolume is Norm_E(I)/Norm_F(eta)=1/kappa_ell.
The lattice exact-sequence covolume identity therefore gives

    kappa_ell=covol(L intersect ker(ell))/covol(L).       (1)

The kernel Gram is integral positive definite, so its determinant is a
positive integer. Since covol(L)=1, kappa_ell>=1. Thus no strict
single-ray test kappa_ell B^m<1 passes at B>=1, for any sampler.

Now choose k forms and fully normalize the relative norm of their
product by its exact Gaussian value ideal. Let kappa_opt be the optimal
constant on ALL real physical vectors in

    |P(x)|^2 <= kappa_opt q(x)^(km).

At each embedding whiten the complex two-dimensional metric and choose
z uniformly on its unit sphere. For a covector of squared norm eta_j,
|ell_j(z)|^2/eta_j is uniform on [0,1]. Consequently

    E log product_j |ell_j(z)|^2 = sum_j log eta_j-k.

No independence among covectors is assumed. The maximum product is at
least exp(-k) product_j eta_j. The embedding blocks vary independently;
unit energy in each block gives q=1. Before the extra mixed value divisor,
the global constant is therefore at least

    exp(-km) product_j kappa_(ell_j) >= exp(-km).        (2)

Every odd E-prime has norm at least 2f+1, because the image of zeta_(2f)
retains exact order 2f in its residue field. When k<2f+1, the extra value
divisor in the normalization theorem is supported only at the dyadic
prime of norm two. Its exponent delta<k, so its ideal norm is at most
2^(k-1). This ideal norm divides the squared normalized product. Thus

    kappa_opt B^(km) >= (B/e)^(km)/2^(k-1),
                      1<=k<2f+1.                      (3)

If (B/e)^m>=2, no such product passes the strict integer-gap test even
with an optimal continuous Gram correction. A rational sufficient regime
is m>=8 and B>=3: e<11/4 and 12^8>2*11^8 imply (3/e)^8>2. This is zero
success for the declared verifier, not merely small sampler mass.

For an E-invariant perturbation

    M(1-epsilon)q <= q' <= M(1+epsilon)q,

the value ideals remain unchanged. The new optimal constant is at least
the old one divided by [M(1+epsilon)]^(km), while the new minimum is at
least M(1-epsilon)mu(q). At the actual minimum threshold, (3) therefore
holds with B replaced by mu(q)*(1-epsilon)/(1+epsilon). Small
priority-preserving isolation alone does not repair this product verifier.

This does NOT obstruct a below-minimum threshold where (3) is less than
one. Sparse linear combinations can cancel large values and are outside
the argument, as are zero-lock Schur quotients, candidate-only integrality,
and arithmetic-constrained bounds. Products with k>=2f+1 can gain other
small-prime divisors and are also outside (3). High degree need not mean
large circuits: no circuit-size or quantum lower bound is asserted.

No experiment was run and no frozen artifact was modified.
