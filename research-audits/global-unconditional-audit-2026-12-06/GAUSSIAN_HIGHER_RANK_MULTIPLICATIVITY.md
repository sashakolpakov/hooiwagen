# Gaussian factors through rank four: values, acquisition, and composition

This is a mathematical/source audit, with no optimizer execution or modification of frozen records. The binary result extends unconditionally to **every positive Gaussian Hermitian factor of complex rank at most four**, with arbitrary metric and coefficient height. This concerns the minimum value and acquisition of one shortest tensor. It does not say every shortest tensor splits, and it does not extend to every fixed Gaussian rank.

The general tensor-rank determinant estimate is prior work: Coulangeon, *Tensor products of hermitian lattices*, Acta Arithmetica 92 (2000), Proposition 3.2 and Lemma 3.3, pp.120–121. The paper also studies splitting criteria. The argument below states explicitly the condition needed at **every possible tensor rank**, and separates non-strict value multiplicativity from strict splitting. [Primary paper](https://www.impan.pl/shop/en/publication/transaction/download/product/111835), [publisher record](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/92/2/111835/tensor-products-of-hermitian-lattices).

## Normalization and the sufficient criterion

Use `q_H(z)=conjugate(z)^T H z` on `Z[i]^t`. Write

    gamma_G(t) = sup_H mu(H)/(det H)^(1/t).

If `G_R` is its ordinary real Gram in coordinates `(Re z1,Im z1,...)`, then

    det G_R = (det H)^2,
    mu(G_R) = mu(H).

Consequently the ordinary real Hermite invariant is exactly

    mu(G_R)/(det G_R)^(1/(2t)) = mu(H)/(det H)^(1/t),

and `gamma_G(t) <= gamma_(2t)`, with **no extra factor of two**. This uses the physical energy `Re h(z,z)=h(z,z)`; papers using an unnormalized field trace must be rescaled before comparing individual minima and determinants.

Let `A,L` be positive Gaussian Hermitian lattices, and let a nonzero tensor `w` have field rank `t`. Since `Z[i]` is a PID, Smith reduction of its integral coefficient matrix gives a decomposition

    w = sum_(j=1)^t x_j tensor y_j

with both lists Gaussian-linearly independent and integral in their respective lattices. Let `X,Y` be their rank-t Gaussian spans, with Hermitian Grams `H_X,H_Y`. Under our convention,

    q(w) = Tr(H_X H_Y^T)
         >= t (det H_X det H_Y)^(1/t)
         >= t/gamma_G(t)^2 * mu(A)*mu(L).             (1)

Here `H_Y^T=conjugate(H_Y)` is still positive Hermitian. The first inequality applies arithmetic–geometric mean to the positive eigenvalues of `H_X^(1/2) H_Y^T H_X^(1/2)`. The second uses `mu(X)>=mu(A)` and `mu(Y)>=mu(L)`.

Thus if `rank_Gaussian A<=r` and

    gamma_G(t)^2 <= t for every 2<=t<=r,              (2)

then

    mu(A tensor_(Z[i]) L) = mu(A)*mu(L)              (3)

for every positive Gaussian `L`, of any rank. A tensor of two shortest vectors supplies the upper bound and one witness. If every inequality in (2) is strict, every shortest tensor has field rank one. Non-strict inequalities establish (3) without that stronger conclusion. One cannot replace the condition on every intermediate tensor rank by a condition only at the largest rank.

## Source-verified constants and the proved range

The following classical **real** Hermite constants already suffice; their exact values are listed in Neumaier, *Bounding basis reduction properties*, Appendix, Table 1. [Primary published paper, p.21 of the PDF](https://d-nb.info/1116242443/34#page=21).

| Gaussian tensor rank t | Sufficient upper bound for gamma_G(t) | Square versus t |
|---|---:|---:|
| 1 | 1, directly | 1 |
| 2 | `gamma_4=sqrt(2)` | 2, equality |
| 3 | `gamma_6=(64/3)^(1/6)` | `(64/3)^(1/3)<3`, since `64<81` |
| 4 | `gamma_8=2` | 4, equality |

Therefore every factor of complex rank 1, 2, 3, or 4 satisfies (3). No integrality, unimodularity, diagonal metric, or bounded coefficient height is required for the metric itself.

There is also a sharper Gaussian rank-three value: the optimal six-dimensional Gaussian lattice is `D6`, so `gamma_G(3)=2^(2/3)`. Vance records this in Section 5, p.12, and records that `E8` has a Gaussian structure. Neither refinement is necessary for the rank-four theorem. [Vance, *A Mordell inequality for lattices over maximal orders*](https://arxiv.org/pdf/0810.2336#page=12).

The bounds verified here do not establish (2) at `t=5`. For example, Neumaier's directed-rounding table gives `log_2 gamma_10 <= 1.179`; this allows a bound larger than `sqrt(5)`, since `1.179>7/6` and `2^(7/6)>sqrt(5)` follows from `128>125`. Vance's Gaussian Mordell inequality with `gamma_G(4)=2` gives `gamma_G(5)<=2^(4/3)`, also too large. This is a limitation of these bounds, not a counterexample at rank five or a claim that no better theorem exists. This audit does not settle ranks 5 through 11 and does not rely on recent unreviewed claims about additional exact real Hermite constants.

## Splitting is false already for binary factors

Take integral Hermitian matrices

    H = [[2, 1+i], [1-i, 2]],
    K = [[2, -1+i], [-1-i, 2]].

Both are positive definite with determinant 2. Their energies on Gaussian integer vectors are positive even integers; the first basis vector has energy 2. Thus both minima are exactly 2 without an enumeration.

For `w=e1 tensor f1+e2 tensor f2`, the coefficient matrix is the identity, so its field rank is two. Nevertheless

    q_(H tensor K)(w)
      = 4+4+2 Re((1+i)(-1+i)) = 4
      = mu(H)*mu(K).

The binary value theorem proves this is a shortest tensor. It is not decomposable. This is a concrete reason to avoid an E-type or full-shell splitting claim, even when both input Hermitian forms are integral. The same example embeds into factor ranks three and four by adjoining sufficiently long orthogonal Gaussian directions.

## No theorem for all fixed Gaussian ranks

The Leech lattice admits a Gaussian structure, explicitly used in Coulangeon's Section 4.1; Vance's Table 1 also records its Hurwitz structure, which in particular supplies a Gaussian structure. Use the standard physical normalization of the even unimodular Leech lattice: real rank 24, minimum 4, and real Gram determinant 1. Its Gaussian rank is 12 and its Hermitian determinant is 1. [Coulangeon, Section 4.1](https://www.impan.pl/shop/en/publication/transaction/download/product/111835), [Vance, Table 1](https://arxiv.org/pdf/0810.2336#page=8).

Let its Hermitian Gram be `H`, and take the second factor with Gram

    K = conjugate(H^(-1)).

Gaussian Hermitian duality agrees here with ordinary real duality: if all real pairings are integral, pairings against `i` times every lattice vector show that the imaginary pairings are integral too. Ordinary unimodularity therefore makes the Hermitian dual isometric to the original Gaussian lattice. Conjugation does not change its minimum. Hence both factors have minimum 4.

The integral identity coefficient tensor has field rank 12 and energy

    Tr(H K^T) = Tr(H H^(-1)) = 12 < 4*4.

Thus universal minimum multiplicativity fails at fixed Gaussian factor rank 12. This also explains the failed numerical condition there: `gamma_G(12)=4` from the Gaussian Leech lattice and the exact real constant `gamma_24=4`, so its square is 16>12. Appending sufficiently long orthogonal directions to the first factor gives failures for every larger factor rank. No claim about the first failing rank is made.

## Input-only solving at any fixed factor rank

For **any fixed** Gaussian factor rank `r`, regardless of whether the multiplicativity criterion holds, exact factor SVP is polynomial in the written coefficient height. A concrete conservative route uses the rational real Gram in dimension `d=2r`, exact LLL reduction with parameter 3/4, and exact sphere enumeration.

For a fully LLL-reduced basis, its squared Gram–Schmidt lengths satisfy

    d_j >= (1/2)d_(j-1) >= 2^(-(j-1)) d_1.

The first vector gives incumbent `B=d_1`. In backwards sphere enumeration the coordinate interval at level j has radius at most `sqrt(B/d_j)<=2^((j-1)/2)`. Thus the tree has `2^O(d^2)` nodes, independent of the numerical energy or determinant. At fixed d this is a constant; exact LLL, rational centers, endpoint comparisons, and transport back to the original basis have polynomial written bit cost. Clearing the rational Gram denominator supports the usual integer-potential bit analysis without constructing an irrational Cholesky basis. The same record supplies a finite exact optimality certificate. This is a pricing argument, not a new solver theorem or a performance claim for higher rank.

For practical scale, a safe per-level number of integer choices is `floor(sqrt(2^(j+1)))+1`. With no symmetry or extra pruning, this gives at most 29,160 leaves and 42,889 total tree nodes for complex rank three; for complex rank four it gives 11,401,560 leaves and 16,769,623 nodes. These are coarse analytic ceilings, not measured runtimes. They explain why a fixed-rank polynomial-bit theorem alone does not justify calling the higher-rank implementation fast or as small as the binary 52-candidate certificate.

For an input `(G,J)` in real dimension `2r`, factor SVP can be solved directly from G. If a Gaussian module basis is also needed, choose a rational orbit chart by ordinary linear algebra, clear the inverse denominator, and Gaussian-HNF reduce the resulting `r by 2r` generators. Apply all column operations to the original integral vectors through J. This extends the binary acquisition argument in fixed dimensions, and exact integrality/unimodularity and `JB=BJ0` checks certify the result. No supplied short vector or factor minimum is required.

Only rank two has the specialized implemented/reviewed `<=52` completion in [the frozen binary experiment](gaussian-binary-reduction/README.md). No new higher-rank implementation or timing is asserted here.

## Repeated small factors and the cost of readout

Suppose an actual input is accompanied by a verified Gaussian module isometry

    L_input ~= A_1 tensor ... tensor A_k tensor L_0,
    rank_Gaussian A_j <= 4.

Repeated application of (3), with the entire remaining product as the arbitrary second factor, gives

    mu(L_input) = (product_j mu(A_j))*mu(L_0).

Local exact minima and witnesses, plus this composition rule, form a certificate whose additional arithmetic proof size is polynomial in the written factor descriptions and k. Numerator/denominator bit lengths of the minimum product, and bit lengths of individual tensor-witness coordinates, grow by at most sums of the corresponding local bit lengths. There is no search over all factor-witness combinations: choose one shortest vector in each factor. If `L_0` is absent, or its minimum and a witness are independently certified, this solves the supplied decomposed input. An unknown base minimum remains unknown.

The decomposition must be a metric-preserving **integral module isomorphism**, not just a field-linear equivalence or a determinant identity. For explicit Gaussian factors, construct the complex Hermitian Kronecker product first, then realify it: its real rank is twice the product of the complex ranks. Taking the real Kronecker product of all realified factors gives the wrong dimension. For an explicit ordinary coordinate map B, check its integral unimodularity, the action intertwining, and

    B^T G_input B = Realify(H_1 tensor ... tensor H_k tensor H_0).

Those matrix checks have polynomial bit cost in the explicit input and map sizes. A factored shortest vector has a compact Kronecker description, but producing its full N Gaussian coordinates costs at least Omega(N); applying a dense original-coordinate map may cost O(N^2) arithmetic operations. This readout and the written isometry cannot be hidden behind a compact proof DAG.

There is also a priced reverse witness reduction, without assuming every minimum splits. Given **any** shortest `w` in `A tensor L`, with `rank A=r<=4`, write it in a verified Gaussian basis of A as `w=sum_j e_j tensor x_j`. Let `N=sum_j Z[i] x_j`, an actual sublattice of L of real rank at most 8. Since `w` belongs to `A tensor N`,

    mu(A)*mu(N) = mu(A tensor N) <= q(w)
                = mu(A)*mu(L).

The inclusion `N subset L` supplies the reverse inequality, so `mu(N)=mu(L)`. Compute an exact ordinary basis of N from the at most eight vectors `x_j,Jx_j` by integer HNF, form its induced rational Gram, and solve its fixed-dimensional SVP by the procedure above. This returns a base shortest vector even for the nonsplit binary example. The HNF/readout cost is polynomial in the explicit ambient inputs and the written tensor witness; it is not an unpriced search in L. For a verified chain of small factors, repeat this step to peel them one at a time.

The extension therefore adds unrestricted-metric **small Gaussian factors** and arbitrarily long verified products of them. It supplies no theorem that an arbitrary cyclotomic/module-lattice input has such a product decomposition, no general polynomial-time acquisition of one, and no reduction of an unresolved arbitrary base SVP. The original global quasipolynomial target remains unresolved.

Independent proof review by the proof-audit agent confirmed the determinant normalization, the condition at every intermediate rank, both counterexamples and their conjugations, and the fixed-dimensional LLL enumeration pricing. No optimizer was executed for this note.
