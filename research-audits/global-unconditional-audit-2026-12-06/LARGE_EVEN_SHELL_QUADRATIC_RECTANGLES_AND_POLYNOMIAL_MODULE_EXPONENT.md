# Actual quadratic shell witnesses with a polynomial module exponent

Analytical theorem, 10 December 2026. This is a constructive extension of the acquired large-grade four-square completion, for the WHOLE original shell at sufficiently large EVEN grades. Root proposed same-grade rectangles; the proof auditor derived the bounded integral exponent; the Socratic peer independently checked the Laplacian, Newton and local-completion steps. No mathematical program, test, build, numerical fixture or publication change is used.

## 1. Input and the actual output

Let L have an actual integral basis b_1,...,b_D, D>=16, with integral positive Gram G, det G=1, and lengths at most a written B0>=1. Coordinates below are in this actual basis, so q(x)=x^t Gx. A Gaussian mark is unnecessary once the basis is supplied. Its separately paid acquisition on the marked inputs is inherited from the source below. Write S_D(Z) for integral symmetric matrices and use the full quadratic feature vector

    Phi(x)=(1,x,xx^t),   V_g=span_Z{Phi(x):x in L, q(x)=g},
    C_g={(a,l,A) in Z direct-sum Z^D direct-sum S_D(Z):tr(GA)=g a}.       (1)

Only one copy of each symmetric entry is stored. Thus these are the constant, linear and quadratic monomials with no artificial division by two. C_g is an exactly acquired saturated integer kernel. There is a computed threshold G_rect <= (2D B0)^O(1) such that at every even integer g>=G_rect one acquires polynomially many ACTUAL grade-g words whose value module E_g satisfies

    1536D C_g subset E_g subset V_g subset C_g.                         (2)

The algorithm returns the words and an HNF basis of their actual values. The expected bit cost is (2D B0)^O(1) poly(beta,log(2+g)), with a fixed exponent on original written height beta. In particular (2) is a polynomial NUMERICAL exponent bound, not merely a polynomial bound on the bits of a possibly exponential index. It does not yet identify V_g inside C_g: exact acquisition reduces to its image modulo 1536D.

## 2. A paid perpendicular completion

Supply at most two rational directions in L with polynomial numerical coordinates and lengths in 2D B0. Put K=L intersect their rational perpendicular. It is saturated of codimension s<=2. Constant-order minors of the at most two pairing equations give a short full independent kernel list; saturation and the inherited centered prefix conversion give an actual basis of K with polynomial numerical lengths. At every prime p its reduction has dimension D-s in the nonsingular reduction of L. Hence the restricted bilinear rank is at least D-2s>=D-4.

At two the unimodular Jordan part therefore has rank at least12. As in the source, extract at most seven bounded-coordinate vectors spanning a two-adically unimodular block representing every EVEN two-adic grade. If that unit part is even, take blocks until rank at least five. If it is odd, first split a unit line and take at least five unimodular complementary dimensions. Rational two-adic isotropy in dimension at least five gives a primitive isotropic e, and unimodularity gives v with <e,v>=1. Varying v+t e represents one entire parity class; in the odd case the separate unit line toggles parity. The selected columns can be acquired modulo eight and lifted with bounded coefficients in the short K-basis.

Choose seven short independent words in K perpendicular to these reserved vectors. The available dimension is at least D-2-7>=7. The source's four fixed-dimensional rational-isotropy searches give four mutually perpendicular integral axes e_1,...,e_4 in K of a common squared norm s0>0, perpendicular to the reserved block. Their numerical sizes are polynomial in 2D B0. Put T=L intersect span(the original directions,e_1,...,e_4)^perp. This is saturated of codimension at most six and has a polynomial-length actual basis by the same bounded-row construction.

At every odd prime its Gram has rank at least D-12>=4, so it contains a nonsingular ternary subspace modulo p. That subspace represents every residue regularly, and its lifted three coordinates represent every target modulo p^v. At two T contains the reserved block. Factor only the numerical s0 by trial division. In at most three coordinates at each odd prime power and at most seven at two, find a correction z in T with q(z)=Gtarget mod s0 for any EVEN Gtarget. CRT in the one acquired T-basis and centered coefficients modulo s0 bound q(z) by a computed polynomial threshold. Four-square completion of (Gtarget-q(z))/s0 then gives x0 in K of norm Gtarget at every even target above that threshold. All intermediate integer bases and local searches have their numerical sizes charged. The final potentially binary-large four-square call has the source's unconditional expected polynomial-bit contract; the returned word is verified exactly.

This proves an acquired uniform large-even-grade completion in every one of the polynomially many perpendicular spaces used below. It is not a completion in an arbitrary fixed nonzero affine address. In such an address, even the exact equations <x0,v>=<x0,w>=0 can be inconsistent; scaling v,w does not remove that obstruction.

## 3. Rectangles and the integral trace-zero module

For u=e_j a coordinate basis vector and v an integer vector with nonnegative coordinates and total sum at most3, set

    w=q(v)u-<v,u>v,
    M(v,u)=v w^t+w v^t
          =q(v)(v u^t+u v^t)-2<v,u>vv^t.                              (3)

Then <v,w>=0 and tr(GM)=0. The zero matrix needs no witness. All other v,w have polynomial numerical lengths. Complete x0 perpendicular to v,w at target g-4q(v)-4q(w), using Section2. Choosing the common threshold large enough makes every such target positive, even and large enough. The four words x0+2epsilon v+2delta w, epsilon,delta in {1,-1}, are actual grade-g words. Their signed feature sum with weight epsilon delta is exactly (0,0,16M(v,u)). Neither the constant nor the linear feature survives, and the unknown completion x0 cancels completely.

Let Delta_G=sum_(a,b)(G^-1)_(ab) partial_a partial_b in the variable v. Since G is unimodular, all these coefficients are integers. Direct differentiation gives

    Delta_G M(v,u)=2D(vu^t+uv^t)-4<v,u>G^-1.                         (4)

Every matrix coefficient on the right is an integer combination of cubic monomial coefficients of M. Summing the coefficient of v_i for u=e_j against the entries A_ij of an arbitrary symmetric integral A gives 4D A-4tr(GA)G^-1. Consequently 4D times every integral trace-zero A lies in that cubic coefficient module.

Multivariate degree-three Newton interpolation uses just the nodes v>=0, |v|_1<=3. Each Newton difference is an integer combination of their values. On expanding the Newton polynomials into ordinary monomials, every denominator divides6. Hence six times the cubic coefficient module is contained in the module of the displayed M-values. The actual rectangles therefore prove

    (0,0,384D A) in E_g whenever A in S_D(Z), tr(GA)=0.              (5)

There are D binomial(D+3,3) candidate pairs (v,u), so the number of actual rectangle words is polynomial in D. Formula (5) concerns the unsaturated value module, not just its rational span.

## 4. Linear directions and the complete exponent

For each basis vector e_i complete z_i perpendicular to e_i with q(z_i)=g-4q(e_i). Both z_i+2e_i and z_i-2e_i have norm g. Their feature difference has linear component4e_i and quadratic component4(z_i e_i^t+e_i z_i^t), whose G-trace is zero. Put N0=384D. Multiplying this difference by N0 and subtracting the available trace-zero matrix from (5) gives (0,4N0 e_i,0) in E_g. Add one actual grade-g word x_* supplied by the same completion with no prescribed perpendicular directions.

For (a,l,A) in C_g, subtract a Phi(x_*). The resulting constant coordinate is zero, its linear coordinate is integral, and its matrix coordinate has trace zero. Multiplication by4N0 allows both parts to be supplied by the preceding generators. This proves (2), and also proves that the exact rational identity space of the acquired shell is precisely the span of q-g among polynomials of degree at most two. No pointwise occupation or interpolation assumption is used to certify that identity space.

C_g is saturated in the ambient feature lattice, so C_g intersect (1536D times the ambient lattice) equals1536D C_g. Therefore the exact finite residue module V_g mod1536D, together with (2), would determine V_g by ordinary HNF preimage. The present theorem supplies the polynomial modulus and actual witnesses; its acquisition as a full residue module is a separate next step. It does not invoke an actual-point oracle for arbitrary residues.

## 5. Scope, heights and inherited contracts

The threshold is the maximum of polynomially many measured completion thresholds plus the explicit norm offsets. The original basis, pairing equations, bounded-order minors, reserved vectors and four-axis searches determine every quantity. Saturated-basis computations are reset in the original coordinate lattice. Actual final word coordinates have polynomial bits in D, original beta and log(2+g), by the original Gram eigenvalue bound. Degree-two evaluation and HNF therefore retain a fixed original-height exponent. No numerical index of an original lattice is enumerated.

The source is the complete [CONSTRUCTING_AN_ACTUAL_WORD_AT_LARGE_GRADES_IN_EVERY_GAUSSIAN_ADDRESS.md](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/CONSTRUCTING_AN_ACTUAL_WORD_AT_LARGE_GRADES_IN_EVERY_GAUSSIAN_ADDRESS.md), pinned at the exact reviewed SHA256 `353bea28e88ebfd8d687ce6708ae8d8539633d6b8e9439d836175d29f6c941aa`, freshly read in full. Its short-basis conversion, fixed-dimensional Cassels/Meyer searches and unconditional final four-square algorithm are inherited with the root's recorded primary-statement scope (private audit provenance: `/tmp/large-grade-gaussian-address-root-review-20261210.md`); those primary proofs are not freshly recertified here. The current theorem checks the new codimension-six rank budget, the all-even local completion, and the exact integral rectangle exponent. Existing additive-translation/Newton and exact-shell HNF arithmetic are prior operations; this does not claim their first discovery.

The whole even shell is the stated source. No primitive nonzero Gaussian address, first-grade threshold, all-degree value module, supplied minimum, or all-input exact-SVP algorithm follows. The theorem is a positive finite-shell quadratic arithmetic result at an acquired sufficiently large grade.

Reviewed private precursor: SHA256 `88a926b6742d127e0f47c58cf2895547a618135c328dc6f4bf7361c1e2315b36`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked publication copies may include their recorded metadata changes.
