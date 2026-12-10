# Original-reading disjunctions and exact low-rank reference moments

Analytical composition, 10 December 2026. The source audit and moment derivation are by the results auditor; root independently proposed the formal low-rank Wick contraction and full homogeneous evaluation bound. The geometric comparisons and two-reading disjunction are credited below. The theorem acquires minimum-containing references and their exact dense-character mean Grams; it does NOT guarantee a useful short coefficient or a passing decoder gate.

## 1. Actual original sources and cuts before choosing a winner

Let K=Q(zeta_(2n)), with dyadic n>=4, m=n/2, and let I be a canonical unitary fractional ideal, I*bar(I)=R. Use the actual written integer basis of I, positive rational Gram G for q0(x)=Tr(x*bar(x))/n, and the written mark. A rational power-basis chart identifies K tensor R with R^n and q0 with the ordinary sum of coordinate squares. This chart is acquired from the input and its written height is charged. It need not be an integer basis of I. Let B>0 be a written rational cap known to contain an original minimum. For canonical inputs the existing bound mu(I)<=n permits B=n; an acquired incumbent can improve it. All arithmetic below also charges log numerator(B) and log denominator(B).

The source [tensor tube certificates from the original gram](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/TENSOR_TUBE_CERTIFICATES_FROM_THE_ORIGINAL_GRAM.md) proves that every original minimum satisfies q(Tx)-q(x)>=0 for every tested injective integer lattice map T. In particular T=1+b*ell is unimodular if b is an actual integer lattice vector, ell is an integer-valued dual reading, and ell(b)=0. The matrix T^t G T-G has ordinary rank at most two. These are paid nonradial comparisons before any winning word is known. No oracle separating all such inequalities is used.

For a stronger branch-specific cut, take two independent rational linear readings, orthogonalize them in the dual G metric, and rescale by rational powers of two so their dual lengths lie in [1,2). Write the resulting readings as ell_1,ell_2. Given a numerical positive integer M, try both orders and all a=j/M, -M<=j<=M, and put

    Q_a(x)=(ell_2(x)-a ell_1(x))^2
                         -M^(-2)(ell_1(x)^2+ell_2(x)^2).       (1)

EVERY real x belongs to at least one branch Q_a(x)<=0: put the larger absolute reading first and round their ratio to the nearest grid point; the both-zero case passes every branch. The error is at most 1/(2M), stronger than required in (1). This is the exact disjunction proved in [continuous tensor sectors on unitary ideals](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/CONTINUOUS_TENSOR_SECTORS_ON_UNITARY_IDEALS.md). Clearing the written denominators gives an actual integer-coefficient quadratic inequality in the original integer coordinates; no actual-value image or occupied label must be acquired. That source proves that M=ceil(4 sqrt(n+1)) removes its explicit positive-definite relaxed profiles. It does not prove that every surviving branch is useful.

Make k such tests. There are at most [2(2M+1)]^k branches, including all empty branches; their union contains every original minimum. Rational Gram--Schmidt on up to 2k independent input readings gives polynomial bit cost and height in the original written input and k. Choosing these readings from an acquired basis among at most n^{O(k)} trials is also a paid portfolio. If fewer independent readings are available, use only the available pairs. In particular k=O(log n) and polynomial numerical M give strict exp(O(log^2 n)) branch cost. A basis of bounded actual integer readings is already supplied by [polynomial affine models from reading prefixes](POLYNOMIAL_AFFINE_MODELS_FROM_READING_PREFIXES.md), so bounded actual coordinates are not a novelty claimed here.

## 2. Low-rank ellipsoids retaining the branch's original minima

In a branch choose written rational lambda_i>=0 and form

    A=G+sum_i lambda_i Q_i,           A>0.                     (2)

Here Q_i denotes its matrix in the original basis. Positivity is checked by exact rational elimination; a failed check discards only this proposed reference, not the branch. Every branch minimum has x^t A x<=q0(x)<=B. The rank of A-G is at most 2k. One may add tested universal comparison cuts with the opposite sign, A=G-sum lambda(T^tGT-G), keeping the same verified positivity and rank accounting. Only branch cuts actually used in the positive matrix are needed for the containment implication.

There is an explicit positive choice for the disjunctions. Orthogonalize all 2k readings in the dual metric before pairing them; different pairs then occupy mutually orthogonal two-dimensional dual planes. In the physical q0 coordinates, Q_i >= -(4/M^2) Id on its plane. Thus lambda_i=M^2/8 gives A>=G/2. The positive-direction eigenvalue may grow with M; no uniform bound on the quality of the resulting coefficient bank follows. This construction is an unconditional acquired portfolio of anisotropic references, not an acquired list of their actual lattice points.

Transform (2) into rational physical power-basis coordinates. Write its matrix there as A0=Id+E, with rank E=r<=2k and A0>0. Rational matrix operations produce

    A0^(-1)=Id+U C U^t,                                     (3)

where U is n-by-r of full column rank and C is rational symmetric. No square roots are needed. For example use a basis for the image of A0^(-1)-Id and solve for C. The rational heights of U,C are polynomial in n and the written height of A0. C may be indefinite; no probability distribution with covariance C will be assumed.

## 3. Exact contractions in r formal variables

Supply P distinct Galois monomials M_j(x), all homogeneous of the same numerical physical degree T, with their nonnegative exponent vectors and written K coefficients. The dense binary bank Y^(h-j)(tau Y)^j is an example, with P=h+1 and T=h*m*(m+1)/2 for the ramp Y. Conjugate taps are allowed. Choose one representative sigma_i from each complex-conjugate embedding pair, and put z_i=sigma_i(x). A Galois monomial is then z^alpha*bar(z)^beta with total degree T. A pair of columns has degree 2T. No expansion into all physical monomials of n variables is supplied or required.

For X with ordinary real Gaussian covariance Id in physical power coordinates, these complex coordinates are independent circular Gaussians with E[z_i*bar(z_j)]=n delta_ij and E[z_i*z_j]=0. This follows directly from the cyclotomic Fourier sums. Set u_i(xi)=sigma_i(U xi), a linear form in r FORMAL real variables; bar(u_i) means coefficientwise complex conjugation. Base contraction of a pair monomial with exponents alpha_i,beta_i therefore yields the polynomial

    P_(alpha,beta)(xi)=product_i sum_{j=0}^{min(alpha_i,beta_i)}
       binom(alpha_i,j) binom(beta_i,j) j! n^j
       u_i(xi)^(alpha_i-j) bar(u_i(xi))^(beta_i-j).             (4)

Its total degree is at most 2T. Apply the formal centered Gaussian functional W_C, defined by the generating series exp(t^t C t/2), to (4). This gives the exact Gaussian moment for covariance Id+U C U^t=A0^(-1). Proof: the generating functions multiply as exp(t^t t/2) exp(t^t U C U^t t/2). All coefficients involved have finite degree, so the identity holds algebraically even for indefinite C. This is a formal Wick calculation, not conditioning on an imaginary or signed probability law. The final covariance is positive by the exact check in (2).

The number of retained formal monomials is S=binom(2T+r,r). Build (4) by ordinary truncated polynomial multiplication in those r variables. Powers of linear forms, all binomial and factorial factors, and all intermediate arrays have polynomial arithmetic cost in n,T,S. To contract an array, compute W_C(xi^gamma) by the recurrence

    W_C(xi^gamma)=sum_j (gamma_j-delta_ij) C_ij
                         W_C(xi^(gamma-e_i-e_j))              (5)

for any i with gamma_i>0, omitting invalid terms, with W_C(1)=1 and odd moments zero. This uses at most S states and O(rS) arithmetic operations once the array is present. All failed, zero and identity pairings are included. For r=0 this is just the independent-embedding contraction. Algebraic coefficients are represented in the original cyclotomic field (degree n); no independent compositum of embedding values is introduced. The final rational traces are computed exactly.

For a known ordinary basis of an acquired R-valued coefficient lattice Gamma, compute H(F)=E_(sigma_A,B) q0(F(x)), where sigma_A,B is the image of uniform sphere measure under sqrt(B) A0^(-1/2). This measure is a reference, not the unknown distribution of minimum words. Homogeneity and radial Gaussian integration give each degree-2T pairing by multiplying its Gaussian pairing from (4)--(5) by

    B^T / product_{j=0}^{T-1}(n+2j).                           (6)

Taking the normalized sum over output embeddings gives q0(F); it costs a polynomial additional number of pairings. No square root is computed. Physical polynomial identities form exactly the nullspace of this homogeneous mean Gram: a homogeneous polynomial vanishing on the entire positive ellipsoid sphere vanishes everywhere. If needed, quotient that rational identity space with its actual integer lattice and retain explicit lifts. For the homogeneous dense two-variable bank the previously proved nonidentity property applies.

All pairings, the basis transport, and the exact Gram cost poly(n,P,T,S,d,beta+1), for ordinary coefficient dimension d and written input height beta INCLUDING the acquired Gamma basis, chart, B and chosen weights. The exponent of beta is absolute; expanding degree 2T raises coefficient height by O(T) times input height, plus factorial and dimension terms, rather than exponentiating beta. No 2^beta residue enumeration is used. Numerical T, all output entries and the full S arrays are paid. For P,T quasipolynomial in n and r=O(log n), S is quasipolynomial, so the construction is general QP in n times a fixed polynomial in original input height, provided Gamma was acquired with that bound. For polynomial P,T the displayed moment cost is strict exp(O(log^2 n)).

## 4. A valid evaluation constant, with no automatic passing claim

Let D_T=binom(n+T-1,T). The full degree-T real homogeneous polynomial space restricted to the unit sphere has this dimension and positive mean Gram. Its reproducing kernel has constant diagonal D_T by orthogonal invariance and trace. Transporting the sphere by any positive A0 and rescaling by B therefore gives, for every real homogeneous scalar polynomial f of degree T,

    sup_(x^t A0 x<=B) f(x)^2 <= D_T E_(sigma_A,B) f(x)^2.     (7)

The same holds for a complex polynomial by complexification, and summing the inequalities for the real output components gives sup q0(F(x))<=D_T H(F). Thus kappa=D_T is a paid valid constant for the selected bank, even though it may be very loose. Only its binary representation is needed; log D_T=O(n log(n+T)) suffices. There is no assumed exact high-degree maximization oracle.

Keep Gamma as the whole-source R-valued coefficient lattice, or any explicitly verified sublattice of it. Every branch minimum remains in its domain. Its integrality acquisition is unchanged by the new reference. In particular the [deterministic whole-source character theorem](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md) supplies the declared dense bank with its numerical-degree and original-height costs. We do NOT assert that exact affine slices, finite global shells, or arbitrary conditioned dense images have thereby been acquired.

The existing primal interface applies verbatim to the computed H: let a be the rational gcd of its lattice-basis Gram entries. If kappa*a<1 and the ordinary unit-shell list for H/a contains a nonzero coefficient, that coefficient gives an R-valued zero equation on all original source points in the reference. A useful dense homogeneous binary equation has the already paid finite Gaussian-line original reader. Both the inequality and nonempty useful coefficient shell must actually be established; this note proves neither uniformly. An automatically passing full-grid label bank does not substitute for those conditions, because it returns every grid address and leaves original fibers unresolved.

## 5. What this replaces, and what remains to prove

The new composition is a paid nonradial reference calculation: finitely many ORIGINAL-reading disjunctions retain all minima, low-rank ellipsoids contain their branches, and exact high-degree dense moments are computed with a small number of formal covariance variables. It can be tested with the same actual Gamma without enumerating occupied labels or solving an affine minimum first. The moment and containment statements are unconditional on the displayed written inputs. The missing global statement is that an affordable input-generated portfolio of readings, branches and weights yields a useful passing coefficient on at least one minimum-bearing branch. No blanket failure or success for arbitrary such metrics follows from full-sphere results.

The original Hopf/projection interface already has a paid original reader, but on canonical high-minimum ideals its zero-offset Gaussian-line test retains a minimum only on an already minimum-containing acquired line. Affine offset coverage remains a distinct supplier. Likewise, fixing k=O(log n) actual bounded readings gives a QP portfolio covering all minima, but automatic high-degree dense-character acquisition on those additive slices is not supplied by the multiplicative whole-source theorem; ONE-Q charges its full downward-closed dictionary. The present reference construction avoids that additional acquisition premise by leaving the arithmetic source unchanged.

Recent complementary-filter source maps do give a polynomial bank with both arms at grade at most m*mu, but their canonical filter-cap references retain every flat phase point at q0=B: for a Littlewood filter F of length m, av|F|^2=m, so q0(Fx)=mB whenever all |sigma x|^2=B. Thus those caps do not remove the already proved flat-torus obstruction for the specified dense bank. This observation concerns these caps, not all later joint source constraints or coherent processors.

Source scope: fresh FULL reads of [tensor tube certificates from the original gram](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/TENSOR_TUBE_CERTIFICATES_FROM_THE_ORIGINAL_GRAM.md) (SHA c8aa1e482555a1be5912a31b16abbcaf23934c96ced571befd11f57963802b0b) and [continuous tensor sectors on unitary ideals](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/CONTINUOUS_TENSOR_SECTORS_ON_UNITARY_IDEALS.md) (6a649fcf601b2cc3fd117a63739d62011e99acdff2d31d141301076c0e34c763). Their true-on-minima cuts and two-reading branch proof are antecedents, not claimed new here. The original working-source review was made at checkout HEAD 018e6750f488065a70b419d98a147d79ddb16cae. The linked immutable commit 14019e6114ef769821193e09c6d6cb74a077aed5 was subsequently verified to contain the same exact source bytes; this does not retroactively assert their earlier remote publication.

Moment antecedents: [spherical maxdet gram correction](SPHERICAL_MAXDET_GRAM_CORRECTION.md) (768da20d0f8cec191b83f0013707a1ed083ffde049a34e79ec000e7639d8a052), freshly read inverse-moment/exact-moment sections, and [global ball nonholomorphic power acquisition](GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md) (a4a646ffa59c67cbfe4032d619877fb2f4b46ae956e4749933339bcac7f03693), freshly read reproducing-bound/compact-moment sections, in the published global audit. They already price full local-variable moment DP and independent-embedding contractions. The present calculation adds the declared sparse dictionary with an ordinary cross-embedding rank-r covariance correction; it is not a claim that generic high-degree moments are easy.

Other retained contracts: published [polynomial affine models from reading prefixes](POLYNOMIAL_AFFINE_MODELS_FROM_READING_PREFIXES.md) SHA0393ab24a140d4105824b133de5f713d6967845f89e6c6cd35d8656efe08a0cb (fresh FULL read); [projection aware hopf batching and affine offset scope](PROJECTION_AWARE_HOPF_BATCHING_AND_AFFINE_OFFSET_SCOPE.md) SHAe3b927e98d3cce175ba6dbe660cb8fed73600e097e0ccb81067537c3694517ac (fresh FULL read); [primal integral content and single field equation readout](PRIMAL_INTEGRAL_CONTENT_AND_SINGLE_FIELD_EQUATION_READOUT.md) SHAc399b2cf1493b69d96f08da6ab98ab8f5df1c467eaff9bb0a6bb1e78d149dc24 (retained FULL proof and publication-delta review). These published dependencies are pinned at commit 44c852137ba7f1fff5c8a1d73934d0e709e54cb7. New external [two complementary readings with a short binary address](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/TWO_COMPLEMENTARY_READINGS_WITH_A_SHORT_BINARY_ADDRESS.md) SHA479134e3a7779be7478ee9c9b3f9b12ae04668dee54e1b7f5ca2d0ce8b6d8258 was read in the operative cap/readout sections; no fresh certification of all its imported family antecedents is claimed.

Reviewed private precursor of this note: SHA256 `44e0fd3a9307c48e9b684877260c2f7ee146a451fea357f5a019090df8c16ce6`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
