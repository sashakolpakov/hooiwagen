# Independent check of compact contraction and composition

The algebra in [COMPACT_TENSOR_GRAM_AND_COMPOSITION.md](COMPACT_TENSOR_GRAM_AND_COMPOSITION.md)
and the contraction formulas in [GLOBAL_NORM_TENSOR_KERNEL.md](GLOBAL_NORM_TENSOR_KERNEL.md)
check with their stated scope. The proposed positive-weight norm orbit has
the additional [middle-component cap](NORM_MIDDLE_COMPONENT_CAP.md); the fact
that its polynomials vanish at x=0 and t=0 does not remove every common-block
obstruction. That cap is specific to the inherited Gram and does not apply
to every Veronese correction.

## Exact normalizations and costs

The dual pairing of products of k covectors is the permanent of their pairings
divided by k!. With target multiplicities beta the coefficient formula has
prefactor prod(beta_j!)/k!. The control G=I, P=xy gives 1/2, matching the
inherited Gram diag(1,2,1). Exponent truncation remains exact with signed
coefficients because exponents only increase under the remaining factors.

For K=C^T H^-1 C=V D V^T, V need not be orthonormal: whitening gives
H^-1/2 C=Q D^1/2 V^T with orthonormal Q. Hence the signed correction test
H+C R C^T>=0 is equivalent to D^-1+V^T R V>=0 on the rank of K.
This is an exact small test for supplied columns, not a generic implicit-PSD
oracle. The eight-square triangle formula expands to the displayed Gram.

The same-variable composition identity is exact: multiplying each local
power-difference by the other geometric sums produces (q−sum a_i)D.
Telescoping makes D−D0 SOS. Positive doubling recurrences store geometric
sums and normalization factors compactly; expanded constants may still have
bit length proportional to the numerical degree. Equality-ideal terms may
be carried through the same SOS multipliers.

In the global norm kernel, normalized trace supplies the scalar n and
conjugating column embeddings gives a diagonal matrix plus a rank-one update.
Choosing j update entries leaves j! matchings and gives the j-th coefficient
of the norm polynomial, with prefactor d0²/n!. At n=2, alpha=lambda=U=V=1,
the direct polynomial (x+t)²+y² has squared dual norm5, agreeing with the formula.

For r explicitly written norm factors, choosing j unmatched rows and columns
in each embedding block gives the two E_j coefficients and (r−j)! remaining
matchings. The globally unmatched J rows and columns give J! matchings. This
proves the product formula including A=0 factors representing t^n. Norm
polynomials may be evaluated through rational multiplication-matrix
determinants at rn+1 points and interpolation. Coefficient and factorial bit
lengths are polynomial in n, explicit r, and written heights, not necessarily
in log r for an exponentially long implicit list.

Orbit-determinant oddness follows from local rank-one freeness at the
ramified prime, including nonprincipal ideals. The public anchor's index
need not be one or odd. Products of s different three-term norm combinations
incur the stated 3^s expansion unless another contraction is supplied.

## Generic odd-product kernels contain arbitrary permanents

This exact reduction fits the native canonical free rank-one input. Let M be
any k-by-k integer matrix. Choose a power of two D>=max(4,k+2), G=I_D and the
standard negacyclic J. The nonzero coset C modulo (I−J)Z^D is the set whose
coefficient sum is odd. Every covector with all coefficients odd is odd on C.

With indices 0,...,D−1 and 1 denoting the all-ones vector, put

    a_i = 1 + 2e_i − 2e_(D−1),             0<=i<k.

For column j define

    (v_j)_i = M_ij − D/4,                  0<=i<k,
    (v_j)_k = −sum_(i<k)(v_j)_i,
    (v_j)_h = 0                            otherwise,
    b_j = 1 + 2v_j.

The coordinate k differs from D−1. All a_i and b_j are odd covectors; sum v_j=0
and (v_j)_(D−1)=0. Their exact pairings are

    a_i^T G^-1 b_j = D + 4(v_j)_i = 4M_ij.

Thus the valid odd-product kernel of prod_i(a_i x) and prod_j(b_j x) is

                         4^k permanent(M)/k!.

The transformation and recovery factor have polynomial written size. A
generic exact kernel operation on unrestricted odd factor lists therefore
evaluates arbitrary integer permanents. The repeated-type and global-norm
formulas exploit genuine additional structure.

This is not a circuit-size lower bound, a quantum lower bound, or an SVP
hardness result. This canonical input itself has minimum one and easy
alternative certificates. The reduction only prevents silently replacing
the priced structured contractions by an unpriced generic operation.

## Final review of the deterministic norm correction

The assembled [norm correction theorem](NORM_POLYNOMIAL_GRAM_CORRECTION.md)
has been independently checked through its rational descent and stated costs.
The trace-dual identity b=e^T T_b^-1 e has no missing field-degree factor.
The balanced AM–GM recurrence, signed rational beta with beta²=detG,
relative Q(i) norm, and the explicit alpha=3+sqrt(2) quartic identities all
have the stated normalizations. The first AM–GM certificate already proves
q^(n/2)−beta P0 at degree n; its square and the augmented metric construction
give the displayed higher-degree identities.

The matrix-SOS descent is exact: products use the field multiplication map
L(A tensor B)L^T, and only the final rational output is traced via Tr(TA)/m.
This preserves cross terms and avoids multiplying traces. Positive leaves,
matrix sums, Kronecker products and constant congruences give a syntactic
positivity proof. Rational matrix entries remain shared arithmetic circuits;
there is no expanded polynomial coefficient list or generic implicit-PSD
oracle. Explicit constants and matrix dimensions have the stated polynomial
bit bounds. This is a rational matrix proof language, not an unproved
equal-size conversion to scalar square lists.

The additional Fourier-mode and restricted rotating-null preflights also
check. In particular, the latter bound is valid even for distinct null
parameters z_u, since its necessary restrictions depend only on their sum.
The precise Gaussian distinction is recorded in the middle-component note:
one AB−C² pencil has maximum weight3+sqrt(3/2) at lambda1; weight16 uses
broader local Gram freedom. These statements are compatible with the
deterministic AM–GM correction, which removes the inherited loss and recovers
the existing determinant floor.

This is a final mathematical sign-off, not a new general-compiler execution
or a uniform exact-minimum certificate. No further experiment was needed.
