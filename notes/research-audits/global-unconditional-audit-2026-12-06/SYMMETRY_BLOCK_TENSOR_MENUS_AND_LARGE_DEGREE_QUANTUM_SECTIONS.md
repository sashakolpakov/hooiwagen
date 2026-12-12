# Symmetry blocks preserve tensor-menu retention at larger degree

Constructive companion, 10 December 2026. This extends the separately frozen local-root-menu processor to degree h=O(n polylog n), using small coordinate blocks of the ACTUAL projected value modules. It preserves the original word and its metric, charges the exact index glue, and obtains a readable binary equation from any passing block. No mathematical execution is claimed. It does not assert that an affordable minimum-covering menu passes on every input.

## 1. Original source, actual values and verified menu symmetry

Use the Gaussian chart of the pinned menu companion: original ordinary rank N=2d>=4, any positive rational Gaussian-invariant Gram H, and a written or acquired Z[i]-basis. Let n be the least dyadic integer at least max(N,8), m=n/2, K=Q(zeta_(2n)), R=Z[zeta], E=Q(i), and F=K^+. Pad the d Gaussian coordinates to the first d coordinates of R=Z[i]^m and retain the exact original inverse. Put y=f z_pad, f=(1,zeta,...,zeta^(m-1)), and take A=sigma_5. Nothing here requires the original metric, padded source or original cap to be invariant under multiplication of y by zeta.

For numerical h>=1 take the binary orbit-SUM tensor coordinates Phi_h(y)=(y^(h-j)(sigma_5 y)^j)_(j=0)^h. The ambient lattice Lambda=direct_sum R E_j has local squared metric sum_j binom(h,j)|v_j|^2, where E_j is the SUM of distinct ordered tensor words. Its normalized trace Gram is integral. Acquire the actual value module Gamma=span_R{Phi_h(y):y in the original padded source} by the whole-affine additive-translation theorem with two readings and closure binom(h+2,2), followed by actual R-span/HNF. The source readings are independent, so Gamma has full K-rank P=h+1. No saturation or coefficient dual replaces it. Its ordinary index I=[Lambda:Gamma] is acquired, with polynomial cost in numerical h,n,N and the original written height.

The formal rotation y->zeta y induces

    Trot E_j = zeta^(h+4j) E_j.

Its distinct eigenvalues are indexed exactly by j modulo m. This is a coordinate operator, not an assumption that the original source is rotation invariant. Write V_b=span_K{E_j:j congruent b mod m}, Lambda_b=Lambda intersect V_b, P_b=dim_K V_b, and pr_b for its coordinate projection. Each nonempty block has P_b<=ceil((h+1)/m).

Supply an exact square-free menu polynomial p(t)=Q(t^m) with Q in K[t], deg Q=q0>=1 and Q(0)!=0. Set k=l+1>=1 and h>=m q0 k. As in the menu companion, define W=p_hom^k K[X,Y]_(h-m q0 k) and S=Ann(W). Then S is Trot-stable: slope rotation t->zeta^4 t fixes t^m, and homogeneous scaling only multiplies the ideal generator by a scalar. The orbit-SUM metric is diagonal, so S and its orthogonal projector split over the V_b. Write S_b=S intersect V_b and r_b=dim_K S_b. Multiplication by p_hom^k preserves b and lowers its block dimension by q0 k, so

    P_b=floor((h-b)/m)+1,    r_b=q0 k,    sum_b r_b=m q0 k.       (1)

Here 0<=b<m and h>=m q0 k ensures every block is nonempty and P_b>=r_b. Some blocks can have P_b=r_b. The symmetry is checked exactly; it is not automatic for arbitrary menu polynomials or for a dense operator A different from sigma_5.

The finite root-menu coverage and error certificates remain paid inputs. One can construct Q by paired-conjugate coefficient approximation on compressed menus, then certify the roots of Q(t^m) at the required precision. Alternatively an exact Q with certified local root discs is supplied. Square-freeness, nonzero constant term, algebraic root separation and precision are charged in n,m q0 and the written coefficient height. Polynomial-time number-field root isolation to written precision is sufficient; an independent root choice at every embedding is never enumerated. Arbitrary menus cannot be replaced by orbit-closed ones without rechecking coverage and error.

## 2. Projected value modules and the exact cost of glue

Acquire Gamma_b=pr_b Gamma as an ACTUAL integral R-submodule of Lambda_b by projecting the acquired generators and HNF. It contains every target block, whether or not Gamma is Trot-stable. Do not replace this value projection by Gamma intersect V_b: the latter need not contain the target projection. Define

    I_b=[Lambda_b:Gamma_b],  Gamma_split=direct_sum_b Gamma_b,
    J=[Gamma_split:Gamma].

All indices are finite and exactly acquired, and

    I = J product_b I_b.                                      (2)

There is no enumeration of J or I_b. HNF measures their binary values. If a separately acquired finite-source module is used instead, its acquisition must be paid; a deficient K-span already supplies an equation and is handled before this full-rank case.

For the whole padded Gaussian source there is an explicit arithmetic gain. Put pi=1-zeta. Since sigma_5 is the identity on R/pi=F_2, every Phi_h(y) has all coordinates equal modulo pi. The source contains y=1, so the image of Gamma_b in Lambda_b/pi Lambda_b is exactly the diagonal F_2 line. Equivalently Lambda_b/(Gamma_b+pi Lambda_b) has size 2^(P_b-1). Therefore

    2^(P_b-1) divides I_b.                                    (3)

This is an actual value-module containment, not a gain inferred from a coefficient metric. Use the computed I_b in the tests below; (3) is only an elementary certified factor. For the fixed full padded chart these indices depend on that source and h, not on the anisotropic original H. The metric and local menus still depend on the input.

## 3. Blockwise canonical prefixes retain the same original words

Choose totally positive u,v in F and form the field Hermitian metric Hcap equal to the orbit-SUM metric divided by 2u on S and by 2v on its orthogonal complement. It splits over V_b. Suppose every protected original word has

    product_(sigma complex reps) Hcap_sigma(Phi_h(y)_sigma)<=1.

This is exactly the product-retention condition of the menu companion; no worst-place bound or normalized input state is required. Since coordinate blocks are locally orthogonal, each projected target has local energy at most the full target. Hence its product of local Hcap_b energies is also at most one. When y!=0, both y and sigma_5 y are nonzero, so every nonempty target block is nonzero.

Put C_b=product_(j congruent b mod m) binom(h,j). The ordinary COVOLUME, rather than squared Gram determinant, is

    det(Gamma_b,Hcap_b)= I_b C_b^m /
        [2^(m P_b) Norm_(F/Q)(u^r_b v^(P_b-r_b))].             (4)

The baseline covolume is C_b^m, the actual lattice contributes I_b, and the local complex determinant contributes the displayed scalings. Multiplying (4) over b gives det(Gamma,Hcap)/J. Thus a full-lattice determinant test cannot silently be transferred to the blocks: the sufficient split test uses I/J, or one tests (4) for each block directly. If the product of block covolumes exceeds one, at least one block exceeds one.

On any block compute the primary canonical filtration and its prefix of graded normalized determinants at most one. If this prefix is proper, it contains every product-bounded target block. Indeed a surviving nonzero target in the quotient generates a cyclic R-module whose covolume is the product of its local squared norms. K-linear orthogonal projection decreases each factor, contradicting the quotient's minimum normalized determinant being greater than one. In particular (4)>1 guarantees a proper prefix. Even when this sufficient determinant test fails, an actually computed proper prefix is an accepted result. The metric is used at its original rational scale, with no integral rescaling.

A nonzero K-linear annihilator of the proper prefix is a nonzero homogeneous binary polynomial F(X,Y) of degree h supported on this block. It vanishes on every protected word. Ordinary denominator clearing gives a whole-source integral polynomial if desired. Factor F(1,t), process every root lambda in K, and solve sigma_5 y=lambda y. Each nonzero solution space has dimension at most one over E, since Fix(sigma_5)=E. Intersect with the actual padded source and invert the original chart; exact original SVP in every resulting section has ordinary rank at most two. All roots, zero intersections and false proposals are charged. A protected original minimum is therefore recovered by comparing the returned nonzero original words.

## 4. A separately optimized, explicit inequality in each block

Let A_inc be the first d columns of the Gaussian matrix of sigma_5 and choose the rational positive bound T0=tr(H^(-1)(I_d+A_inc* A_inc)). It satisfies I_d+A_inc* A_inc<=T0 H. For the original cap B>0, Fourier orthogonality and AM--GM give product_sigma a_sigma<=(T0 B)^(m h), where a_sigma=(|sigma y|^2+|sigma(sigma_5 y)|^2)^h is the full local tensor amplitude. Write A0=(T0 B)^h.

Suppose the certified menu/root error is represented by totally positive w in F as in the companion, and put t_tail=binom(h,k) w^k. The full tensor's squared distance to S is at most t_tail,sigma a_sigma. Orthogonal block projection bounds both its block amplitude and its block residual by these same full quantities. For 0<r_b<P_b choose the block's weights separately:

    u_b=A0 P_b/(2r_b),    v_b=t_tail A0 P_b/[2(P_b-r_b)].

The local block Hcap_b energy is at most a_sigma(1/u_b+t_tail,sigma/v_b,sigma)/2=a_sigma/A0. Its product is therefore at most one. Substitution into (4) gives the exact sufficient test

    (T0 B)^(m h P_b) P_b^(m P_b) Norm_(F/Q)(t_tail)^(P_b-r_b)
      < I_b C_b^m r_b^(m r_b)(P_b-r_b)^(m(P_b-r_b)).             (5)

This uses the acquired I_b, including (3), and the degree-h binomial weights in C_b. The global dimension factors of the unsplit test have not been retained artificially. If r_b=P_b, use the uniform block metric with u_b=A0/2; its product bound still holds, and the determinant test is A0^(m P_b)<I_b C_b^m. No division by P_b-r_b is made in that case. Positive rational powers and field norms are compared exactly, with all binary lengths charged. Passing is measured, not inferred merely from the block dimensions.

## 5. Degree, acquisition and quantum cost

The ordinary algebraic tasks are polynomial in the two-reading closure O(h^2), n, N, numerical h and the written field/menu/metric heights. They include actual Gamma and every projection, J, all block Grams and nullspaces, exact root factorization of degree at most h, and original rank-two completions. HNF, field arithmetic and original-coordinate transports have a fixed polynomial exponent on original height. No ideal factorization, index-sized coset list or m-fold address product is required.

There are at most m canonical-filtration calls, each at ring degree n and ring rank p<=ceil((h+1)/m), with primary cost exp(O((p^2 log(2n)+p^4)^2)) beta'^C. Recognized-failure repetitions and the whole finite menu/parameter portfolio are charged. Therefore h=O(n polylog n), written quasipolynomial precision, and a quasipolynomial acquired portfolio give general quasipolynomial total cost. This improves the permitted numerical degree relative to a single rank-(h+1) call. It does not turn a larger unrestricted h into a quasipolynomial claim.

The positive output is an exact, original-minimum-retaining equation whenever a supplied certified menu and one measured block section pass. The next numerical task is to acquire such menus and evaluate (5) with the actual I_b on the input. Neither cheap block rank nor local geometric proximity alone certifies that inequality. The symmetry condition is a restriction on the finite section/metric, not a restriction forcing the original physical cap to be spherical in packed coordinates.

## 6. Exact inherited scope

The menu predecessor is [LOCAL_ROOT_MENUS_AND_GLOBAL_BINARY_TENSOR_EQUATIONS](LOCAL_ROOT_MENUS_AND_GLOBAL_BINARY_TENSOR_EQUATIONS.md), reviewed private precursor SHA256 65ae3f12ec0d80152f29a0b9f174b22190c33e2b8cc2779d093c4f02acaca297. The canonical product-prefix proof and primary cost are also in [QUANTITATIVE_TENSOR_PATCHES_AND_EXACT_ARITHMETIC_SECTIONS](QUANTITATIVE_TENSOR_PATCHES_AND_EXACT_ARITHMETIC_SECTIONS.md), reviewed private precursor SHA256 7bbde3181034bc119c3353147472b807f724800ed0e8eeb74ad72b65b2639f59. Their exact reader is [ACQUIRED_TENSOR_SECTIONS_BINARY_PULLBACK_AND_MOD_FIVE_READOUT](ACQUIRED_TENSOR_SECTIONS_BINARY_PULLBACK_AND_MOD_FIVE_READOUT.md), reviewed private precursor SHA256 613ed854d27e9ca661d14548bab595aae41ba229615fd4d14db9b9617e2ed18e. Those bodies were read in full and remain unchanged. The [additive value acquisition](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md) and primary Definition9.3/Corollary9.9/Lemma11.5 retain the precise source coverage recorded there; no new full audit of the primary sampler is asserted.

Root proposed the symmetry budget and the actual projected-module glue correction; the proof auditor independently checked them. The block-rank formula, separate normalization (5), padded-source extension and residue factor (3) were independently challenged before saving. This companion extends the separately published tensor-section notes without changing their proofs.

Reviewed private precursor: SHA256 `54110bcaacf0b60cff949d29662c35a132b42507eb685dd5a93bcd7a751691b5`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed precursors; linked published versions retain their recorded proof scope.
