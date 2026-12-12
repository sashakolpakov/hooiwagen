# Rational orbit menus and exact optimization of a full-cap block reference

Constructive companion, 10 December 2026. This supplies a universal rational root menu and an exact, automatically acquired two-weight test for the actual symmetry-block value lattice. The test uses the true block residual on the complex projective line, not its factorial-moment upper bound. It decides the declared sufficient determinant gate without a supplied weight, parameter box or numerical margin. A passing block yields an equation retaining every original word in the cap and the already paid original reader. Feasibility on every input is not asserted. No mathematical program or numerical fixture is used.

## 1. Actual source, symmetry blocks and an acquired universal menu

Use the source and exact acquisition of the pinned symmetry companion. The original ordinary rank is N=2d>=4, an actual Gaussian basis identifies the source with Z[i]^d, and its squared metric is z*Hz for a positive rational Hermitian H. Set n to the least dyadic integer >=max(N,8), m=n/2, K=Q(zeta_(2n)), R=Z[zeta], and pad the d coordinates into R=Z[i]^m. Put y=sum_(j<d) z_j zeta^j and A=sigma_5. The original inverse chart and metric are retained; original rotation invariance is not assumed. The original cap is z*Hz<=B for a written rational B>0.

For numerical h>=1 acquire Gamma=span_R{Phi_h(y)}, where Phi_h(y)_j=y^(h-j)(Ay)^j, by the exact two-additive-reading theorem with downward closure binom(h+2,2). For each coordinate block V_b={j:0<=j<=h, j congruent b mod m}, acquire Gamma_b=pr_b Gamma, its actual index I_b=[R^(P_b):Gamma_b], and the integer C_b=product_(j in V_b) binom(h,j). These are projections of actual values, not intersections or saturations. The local raw metric is H_b=diag_(j in V_b) binom(h,j). Every nonzero original y has a nonzero value in each nonempty block. The exact projected-index and glue accounting of the predecessor applies unchanged.

Here is one root menu with no root-approximation oracle. Choose integers q0,k>=1 and h>=m q0 k, and set

    r_a=(2a-1)/(2q0-2a+1),  1<=a<=q0,
    p(t)=product_a (t^m-r_a^m) in Q[t],
    S=Ann(p_hom^k K[X,Y]_(h-m q0 k)).                         (1)

The roots are the distinct nonzero elements r_a zeta^(4j), 0<=j<m. Thus p is square-free and exactly orbit-closed. It is fixed by every field embedding as a polynomial; individual roots may be permuted. As in the predecessor, S splits into rational block subspaces S_b, with

    P_b=floor((h-b)/m)+1,  r_b=dim_K S_b=q0 k<=P_b.

All coefficients and all block projectors are acquired by rational arithmetic. Each r_a has O(log(q0+1)) bits; the expanded coefficients of p have O(m q0 log(q0+1)+q0 log(q0+1)) bits before harmless polynomial bookkeeping. Numerical m,q0,k,h and the expanded output are charged.

The menu covers every complex projective direction. Write a finite slope as rho exp(i theta), and its latitude as phi=arctan rho in [0,pi/2]. Under s=rho/(1+rho), the derivative of arctan(s/(1-s)) is at most 2. The r_a correspond to the midpoints s_a=(2a-1)/(2q0), so a nearest radial latitude differs by at most 1/q0, including the two limiting poles. A nearest m-th-root phase differs by at most pi/m. The chordal distance between two slopes of latitudes phi,psi and phases theta,alpha satisfies

    chi^2=sin^2(phi-psi)+sin(2phi)sin(2psi)sin^2((theta-alpha)/2).

Consequently the squared covering radius is at most min(1,q0^(-2)+4m^(-2)). This is one common menu at all embeddings; no Cartesian tuple of root choices is enumerated. The dimension requirement h>=m q0 k is charged. A complete projective cover by itself does not establish a passing arithmetic gate.

## 2. The true block residual and the physical amplitude bound

The remaining construction works for any acquired square-free rational p(t)=Q(t^m), Q(0)!=0, with the same dimensions, not just (1). Compute the H_b-orthogonal projector Pi_b onto S_b. For w=(X,Y) in C^2 with |X|^2+|Y|^2=1 define the block vector v_b(w)=(X^(h-j)Y^j)_(j in V_b), and

    a_b(w)=||Pi_b v_b(w)||_(H_b)^2,
    b_b(w)=||(1-Pi_b)v_b(w)||_(H_b)^2.                        (2)

These are exactly acquired rational real polynomials of degree 2h in the four real coordinates of X,Y. They satisfy 0<=a_b,b_b and a_b+b_b<=1, since the complete orbit-SUM tensor has norm (|X|^2+|Y|^2)^h=1. Rational matrix inversion gives Pi_b and its written height; expanded polynomials in four variables have polynomial numerical-h size. No sampling or transcendental comparison is used to determine (2). In particular this avoids charging a residual bigger than the whole block: any coarse replacement binom(h,k)delta^(2k) must first be clipped by 1, while (2) is already the actual residual.

Let A_inc be the first d columns of the Gaussian-coordinate matrix of sigma_5 and acquire

    T0=tr(H^(-1)(I_d+A_inc* A_inc)),  A0=(T0 B)^h>0.

The positive-matrix trace bound gives I_d+A_inc* A_inc<=T0 H. For the m complex embeddings write s_sigma=|sigma y|^2+|sigma(Ay)|^2 and A_sigma=s_sigma^h. Fourier orthogonality gives (1/m)sum_sigma s_sigma<=T0 B on the original cap, and hence

    product_sigma A_sigma<=A0^m.                             (3)

This is a physical bound derived from the submitted metric. No per-site amplitude enumeration is needed. For y!=0 all s_sigma are positive; its normalized local pair supplies a point w_sigma in (2).

## 3. Exact feasibility and polynomial-bit rational weights

Fix a block and abbreviate P=P_b, r=r_b, I=I_b, C=C_b. Decide the following exact statement:

    exists lambda>0, mu>0 such that
      for every w in C^2 with ||w||^2=1,
          lambda a_b(w)+b_b(w)<=lambda mu,
      I C^m>(A0 mu)^(mP) lambda^(m(P-r)).                    (4)

The convention lambda^0=1 handles r=P, when b_b is identically zero. There is no division by P-r. Formula (4) optimizes the declared two-scale family against the TRUE normalized block directions; it does not optimize all Hermitian references or all possible original-source correlations.

Clear all rational coefficient denominators by positive integers and write the sphere condition as an implication. There are four quantified real sphere coordinates and two free weight coordinates, a constant number of polynomial atoms, and degree O(h): mP<=h+m and h>=m. The integer coefficient bits are polynomial in numerical n,h, the acquired projector/index heights, and the original written height. In particular forming (T0 B)^(h mP) costs polynomial bits in h and the written bits of T0,B, not the numerical size of B. Let tau be the actually computed maximum integer coefficient bit length after clearing denominators.

Apply real quantifier elimination to the four sphere variables. With this fixed variable count it produces an equivalent formula in lambda,mu in (h+1)^O(1) tau^O(1) bit operations, with polynomial output size, degree and coefficient height. This is the fixed-variable specialization of the degree/height statement in Basu's Theorem 2.18, also stated as Safey El Din--Zhi Theorem 2.7. The decision and real algebraic sampling are exact. [Basu, real quantifier elimination](https://www.math.purdue.edu/~sbasu/raag_survey2011_final.pdf) · [Safey El Din--Zhi, Section 2.2](https://arxiv.org/pdf/0910.2973v1)

Every nonempty feasible set in (4) contains an open subset. At a feasible (lambda,mu), increase mu slightly; the strict determinant inequality persists by continuity. The universal inequality becomes strict with a uniform positive gap, because the sphere is compact. This gap and lambda>0 persist throughout a neighborhood. Thus the quantifier-free feasible set has a full-dimensional open part even if the original witness lay on the maximum constraint. The open-subset rational-point routine of Safey El Din--Zhi Proposition 2.5 and Corollary 2.6 then returns rational positive lambda,mu with (h+1)^O(1) tau bits and polynomial bit cost. Its strict-subset routine does not require convexity. No parameter box or externally supplied gap is assumed. Verify the returned pair exactly by the quantifier-free formula and rational determinant comparison. [Exact rational-point contract](https://arxiv.org/pdf/0910.2973v1)

If (4) is false, the answer is precisely failure of this strict full-covolume sufficient test in this common rational two-weight family with amplitude bound (3). It is not a test for every proper canonical prefix, every local metric, every menu or the existence of an original short vector.

## 4. Full-cap retention, actual arithmetic and original readout

For returned rational weights put u=A0 mu/2 and v=lambda u. On Gamma_b use the rational field-Hermitian metric Hcap that divides H_b by 2u on S_b and by 2v on its orthogonal complement. At a nonzero original cap word its local squared energy is

    Hcap_sigma(pr_b Phi_h(y))
      = A_sigma [a_b(w_sigma)+b_b(w_sigma)/lambda]/(A0 mu)
      <= A_sigma/A0.

The product over the complex embeddings is <=1 by (3). Its exact ordinary covolume is

    det(Gamma_b,Hcap)
       = I C^m / [(A0 mu)^(mP) lambda^(m(P-r))] >1.           (5)

The actual index I enters without a columnwise relaxation. The primary canonical prefix of graded normalized determinants <=1 is therefore proper and contains every projected original cap word, by the product-orbit retention theorem. A nonzero K-linear annihilator gives a nonzero homogeneous binary equation F(y,sigma_5 y)=0 of degree h. Every nonzero cap word is retained. Factor F(1,t), process all at most h K-roots, intersect each multiplier line with the actual padded source, and optimize the original metric in the resulting ordinary-rank-at-most-two lattice. All roots and false intersections are paid. If the original minimum is <=B, the smallest resulting nonzero original word is a true minimum. Returned original words can be checked against B; no reference-coordinate point is substituted for an original word.

One may also acquire a product-retaining metric even if (4) is false: lambda=mu=1 works for the universal energy condition, since a_b+b_b<=1. Compute its actual canonical prefix if desired, or test any other paid finite family of product-retaining weights. An actually proper prefix is accepted with the same readout even when (5) is <=1. No optimization theorem for this larger proper-prefix acceptance condition is claimed by (4).

All ordinary acquisition is polynomial in numerical n,h,N and the written heights, with an absolute polynomial exponent on original input height. At most m blocks are needed for one acquired menu. Each canonical-filtration call has ring rank P<=ceil((h+1)/m) and cost exp(O((P^2 log(2n)+P^4)^2)) beta'^C, with recognized-failure repetitions charged. Consequently h=O(n polylog n), a quasipolynomial written menu/degree portfolio, and the predecessor's paid original transports give general quasipolynomial total cost. The finite real-algebraic optimization does not add a growing exponent on original height. It acquires the best strict determinant feasibility within (4), rather than merely checking a guessed weight. It does not establish that one such block must pass on all inputs.

## 5. Physical covering and cyclic coupling: exact scope

The universal menu (1) covers the whole projective line, so this processor needs no supplied minimum-bearing root address. Its cost includes the q0 rings and the resulting h and block ranks. For comparison, any q0 radial rings covering the entire projective line with chordal radius delta must satisfy delta>=sin(pi/(4q0))>=1/(2q0), since their latitude intervals of radius arcsin(delta) must cover [0,pi/2]. This elementary radial-count bound refers only to that full-line ring cover. It is not a lower bound for an input-correlated menu or a different reference. In particular no limitation is deduced by treating a coarse residual bound greater than one as an actual residual.

True cyclic ratios t_sigma=sigma(sigma_5 y)/sigma y obey product_sigma t_sigma=1, and their amplitudes in (3) share adjacent profile entries. The present proof already retains their product amplitude through Fourier orthogonality and AM--GM; it does not enumerate unrelated local addresses. Its exact maximum in (4) is still a uniform one-direction bound and may ignore further cyclic correlations. A separately acquired finite correlated cover or a certified cyclic transfer bound can replace that upper bound after its own cost and retention are proved. No automatic improvement from the telescoping identity alone is used here.

## 6. Credits and exact inherited dependencies

Root proposed direct constant-variable weight feasibility and its strict rational-witness completion. The proof auditor supplies the rational radial menu and true block-residual formulation. This composes the existing real-algebraic reference optimizer with the actual projected-value symmetry processor; it is separate from the peer's finite-DAG convex metric optimizer.

The frozen symmetry source is [symmetry-block processor](SYMMETRY_BLOCK_TENSOR_MENUS_AND_LARGE_DEGREE_QUANTUM_SECTIONS.md) (reviewed private source), SHA256 54110bcaacf0b60cff949d29662c35a132b42507eb685dd5a93bcd7a751691b5, freshly read in full for this companion. Its exact dependencies remain: core [quantitative tensor patches](QUANTITATIVE_TENSOR_PATCHES_AND_EXACT_ARITHMETIC_SECTIONS.md) (reviewed private source), SHA256 7bbde3181034bc119c3353147472b807f724800ed0e8eeb74ad72b65b2639f59; menu [local root menus](LOCAL_ROOT_MENUS_AND_GLOBAL_BINARY_TENSOR_EQUATIONS.md) (reviewed private source), SHA256 65ae3f12ec0d80152f29a0b9f174b22190c33e2b8cc2779d093c4f02acaca297; bridge [binary pullback and mod-five reader](ACQUIRED_TENSOR_SECTIONS_BINARY_PULLBACK_AND_MOD_FIVE_READOUT.md) (reviewed private source), SHA256 613ed854d27e9ca661d14548bab595aae41ba229615fd4d14db9b9617e2ed18e. Those proofs and their additive-acquisition, primary 9.9/11.5 and reader contracts retain the prior FULL/delta review scope; they are not represented as newly re-proved here.

The earlier real-algebraic reference proof is [real-algebraic reference optimizer](REAL_ALGEBRAIC_QUADRATIC_REFERENCE_OPTIMIZATION_AND_DETERMINANT_EQUATIONS.md) (reviewed private source); its Section 3 was refreshed for the strict rational-witness contract. Basu survey Theorem 2.18 and Safey El Din--Zhi Propositions 2.5, Corollary 2.6 and Theorem 2.7 were freshly read directly for this proof. Only their operative algorithm contracts are imported, not a fresh certification of their complete algorithmic proofs. All existing frozen and published files remain unchanged.

Reviewed private source: SHA256 `3dc3bab2efd091eac5cc94e415e721dce43e7884ac81f89553bd4cbaf407d948`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed source bodies; linked published copies retain their recorded proof scope.
