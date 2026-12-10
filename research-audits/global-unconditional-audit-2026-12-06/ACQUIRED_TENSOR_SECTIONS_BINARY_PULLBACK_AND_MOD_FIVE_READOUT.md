# Acquired tensor sections, exact binary equations, and a dense mod-five reader

Analytical composition, 10 December 2026. No mathematical execution is claimed. This gives a constructive finite matrix operation on acquired, original-minimum-retaining tensor sections. The image-rank test is exact and is not asserted to pass uniformly. It also supplies an input-derived dense operator family with uniformly small multiplier kernels; it does not require the operator to be a Galois recharting or a bounded-support recurrence.

## 1. Original chart and the mod-five operator family

Let n=2m>=8 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], E=Q(i), and sigma(zeta)=zeta^5. The original integral unimodular lattice has a written orthogonal Gaussian action. Acquire an actual Z[i]-basis and identify its words with z in Z[i]^m and then y=fz in R, where f=(1,zeta,...,zeta^(m-1)). Keep the inverse chart P^(-1):R->L. The ORIGINAL metric is q(z)=z*H z with H positive Hermitian over Z[i] and det H=1. All original coordinates are retained. This is the actual Gaussian-chart acquisition of the pinned packed-bank predecessor, not a free ideal chart or a change of physical metric.

Write S0 for the Gaussian matrix of sigma in this power basis, and put varpi=2+i. Every Gaussian-integral matrix

    A=S0+varpi B,  B in Mat_m(Z[i]),                         (1)

satisfies dim_E ker(A-M_lambda)<=1 for EVERY lambda in K, where M_lambda denotes field multiplication. In particular A is invertible over E. To prove this, the prime varpi is unramified and inert in K/E, with residue extension F_(5^m)/F_5: 5 has order m modulo 2n and fixes i. Sigma reduces to Frobenius x->x^5. If the local kernel of A-M_lambda is nonzero, multiply a nonzero vector by a power of varpi to make it a unit in O_(K,P). This is possible because the relative ramification index is one. Its equation implies lambda is integral at P. The O_(E,varpi)-kernel is saturated, so reduction injects into the kernel of x^5-lambda_bar*x on F_(5^m). That kernel has dimension at most one over F_5: the ratio of two nonzero solutions is fixed by Frobenius. Thus the local, and hence global, E-kernel has dimension at most one. For lambda=0 the residual map is invertible, proving the assertion about A itself.

Here is one fully input-derived choice. Reduce S0 H^(-1) entrywise modulo varpi to representatives {0,1,-1,i,-i}, obtaining T, and set

    A=T H.                                                  (2)

Because H^(-1) is Gaussian integral, A satisfies (1). This computation has polynomial original-bit cost. It permits dense, full-rank dependence on the input Gram. If B0=max_j H_jj, every row of A, measured in the dual form H^(-1), has squared length at most m^2 B0: rows of H have lengths sqrt(H_jj), and the coefficients in T have absolute value at most one. The optional short Gaussian basis in the packed-bank predecessor makes B0 polynomial in n after its explicitly charged quantum preprocessing. Without that preprocessing the written B0 is retained. None of these steps uses an original minimum.

The two K-linear forms f and fA on K^m are independent. Otherwise A=M_lambda as E-linear maps on K, contradicting (1) for m>1. Thus their homogeneous binary monomials are formally independent. The real original sphere and its mean metric are not used to establish the equation below.

## 2. An exact finite tensor-section test

Fix numerical h>=1. Work in V_h=Sym^h_K(K^m), with pure tensors z^(tensor h). Define the K-linear contraction

    Phi_A:V_h -> K^(h+1),
    Phi_A(z^(tensor h))_j = (fz)^(h-j)(fAz)^j, 0<=j<=h.      (3)

For a symmetrized product sym(w_1 tensor ... tensor w_h), where sym means the average of all permutations, its j-th image is

    binom(h,j)^(-1) [Z^j] prod_(l=1)^h (fw_l+Z fAw_l).       (4)

This fixes the tensor normalization. Multiplicity-encoded factors can be powered and multiplied as univariate polynomials. Written sums of such products are contracted by linearity. More general section formats are permitted only with a separately verified exact contraction algorithm; an arbitrary arithmetic circuit is not granted a polynomial identity test. Numerical h, all written products, their multiplicities, and generator coefficients are charged.

Suppose a branch has acquired K-subspaces U_1,...,U_s of V_h and has proved that the SAME original minimum x has its coordinate tensor z(x)^(tensor h) in every U_i. More generally, the operation preserves any specified common set of original words. Compute their exact image spaces V_i=Phi_A(U_i), and

    W=intersection_i V_i.                                   (5)

The target binary value lies in W. If rank_K W<h+1, solve the finite linear equations c^t W=0 for any nonzero c in K^(h+1). This gives a nonzero formal homogeneous polynomial

    F_c(X,Y)=sum_(j=0)^h c_j X^(h-j)Y^j,
    F_c(y,Ay)=0                                               (6)

on every retained original target. It is not a global polynomial identity, by the independence of f,fA in Section1. Intersecting the image spaces is a sufficient operation: it is NOT claimed to equal the image of the intersection of the U_i. If the available views retain different targets, their image intersection has no such coverage guarantee; use a separately proved common-target branch or keep them as separate alternatives.

All tests in (5)-(6) are exact number-field linear algebra on h+1 rows. A single section of dimension at most h is an immediate passing case. Several larger sections may also pass by their image overlap. The test supplies a finite-degree Zariski equation directly from acquired tensor sections; it uses neither infinitely many target points nor an oracle for the actual capped value module.

One positive rational integer clears all c_j into R. The resulting polynomial is R-valued on the WHOLE source y in R, because A(R) subset R. Thus the equation already has an actual integral coefficient representative; no coefficient saturation or metric rescaling is needed. If the complete coefficient module is desired, the additive-translation theorem acquires it from the two additive readings y,Ay with downward closure binom(h+2,2), actual value spans and their finite dual. This optional whole-source acquisition does not replace the target-retention proof or the rank test.

## 3. Complete original-word recovery and prices

For y!=0, equation (6) implies p(Ay/y)=0, where p(T)=F_c(1,T) is a nonzero polynomial of degree at most h. Factor p over K and process EVERY root lambda in K. Compute ker_E(A-M_lambda), pull it back through the original chart, and intersect with the original integer lattice using rational equations and integer normal forms. Each resulting section has ordinary rank at most two by (1). Exact rank-two SVP in its ORIGINAL restricted Gram therefore finds its least nonzero word; zero sections and failed roots are charged. Taking the least of all these grades recovers an original minimum whenever the branch retained one. There is no obligation to solve an exact higher grade inside a section: a shorter section word is an equally valid original word. If the target is a minimum, no section word can be shorter than it.

The case of constant nonzero p yields no roots and is an explicit empty branch. There is no missing X=0 nonzero-word case because the field element y=P(x) vanishes only at x=0. A supplied finite portfolio of branches retains an original minimum if at least one branch has the common-target property and passes its rank test. All failed branches, tested degrees and operators are included in the total price. No promise is made that a rank test succeeds merely because the original lattice is unimodular.

Let beta be the original input height plus explicitly written section/operator data. With N_fact written tensor-product factors and N_gen section generators, formulas (4)-(5) use poly(n,h,N_fact,N_gen) field operations, besides the explicitly supplied cost of acquiring the sections. Their rational heights are bounded by a polynomial in these numerical quantities times a fixed polynomial in the original beta: product heights add, and elimination uses minors of the one original contraction matrix. Rebuild each matrix from the original data rather than iterating height bounds. Polynomial factorization over K, all h root trials, saturated original intersections and rank-two reduction have expected polynomial bit cost in n,h and the written coefficient height. Randomness in standard field factorization is separately charged; the tensor contraction and nullspaces are deterministic.

Consequently a quasipolynomial-size, quasipolynomial-numerical-degree section portfolio with these charged formats gives a quasipolynomial equation/readout processor and a fixed absolute exponent on original height. Quantum work is only the explicitly invoked section or short-basis acquisition; this exact pullback itself is classical. No complete root-value list on an exponentially large finite field is requested.

## 4. Prior credit and the next measured input

The exact same-word tensor-span and asymmetric line-readout principle is already explicit in [MIXED_TENSOR_LINE_PREPARATION](../../MIXED_TENSOR_LINE_PREPARATION.md), SHA256 0bd0696ad5f8af4ead73c1c2465345793475e92915691f3a61c153a40b97aa07, freshly FULL read. It also proves a Segre-component dimension criterion at a stated fixed-factor cost. This note does not import an unpriced growing-parameter decomposition of those components.

An existing concrete Zariski supplier is [SUBGROUP_UNIT_TAGS_FROM_ACQUIRED_SPARSE_PACKETS](SUBGROUP_UNIT_TAGS_FROM_ACQUIRED_SPARSE_PACKETS.md), SHA256 510b1b578ff287fc71ceb567e1624986fac66692ed9a5cc6b79d348806960a64, freshly FULL read. Its acquired minimum-covering v-parameter spaces produce v+1 rational tag coordinates of common degree delta=3v+4. The finite inequality binom(d+v,v)>binom(delta*d+v-1,v-1) gives a nonzero relation by an exact matrix kernel, with all source scaling and original readout priced. Thus finite-degree dependence is already constructive on that recognized family; no new family coverage is claimed here.

The actual Gaussian chart, whole-source two-reading acquisition, moment conventions and original homogeneous binary readout are retained from [PACKED_GAUSSIAN_COORDINATE_BINARY_BANKS_AND_ORIGINAL_SPHERE_READOUT](PACKED_GAUSSIAN_COORDINATE_BINARY_BANKS_AND_ORIGINAL_SPHERE_READOUT.md), reviewed private precursor SHA256 1bcf7298070ce631fe5917d9d1e238224758bf9f59f167fbdaea547199ebb112, previously FULL reviewed. Its full-sphere coefficient bounds are not hypotheses of (5)-(6). The direct whole-affine acquisition contract is [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), SHA256 1a5e2c5077ecf398fe552067ff15f17c2377adc7e68ec3b6b49ecee2112d3811, retained FULL coverage. Original basis acquisition retains the predecessor's primary 1.4(a) contract, not a new Gaussian basis theorem.

The new explicit pieces are the full-rank congruence family (1), its Gram-derived choice (2), and their composition with the finite image/intersection test (5). The next concrete input is a measured, acquired tensor-section portfolio whose contracted images have rank at most h while retaining an original minimum, or a proved quantitative approximation-to-exact-section operation supplying it. That supplier is not silently inferred from Zariski density, from a small geometric patch, or from the existence of a finite target set.

Reviewed private precursor: SHA256 `613ed854d27e9ca661d14548bab595aae41ba229615fd4d14db9b9617e2ed18e`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed precursors; linked published versions retain their recorded proof scope.
