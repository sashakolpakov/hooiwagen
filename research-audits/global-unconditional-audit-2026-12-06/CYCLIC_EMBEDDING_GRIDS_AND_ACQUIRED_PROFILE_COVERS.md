# Cyclic embedding grids and an acquired profile cover

Constructive companion, 10 December 2026. This supplies an actual finite graph to the profile-metric optimizer from the submitted Gaussian chart and cap. It retains adjacent embedding coordinates and a global energy score without enumerating their Cartesian product. Its reference is an explicit Euclidean relaxation of the original cap; the separate native fixed-rank construction can retain the original local Hermitian metric. A passing section test is measured, not assumed. No mathematical execution is claimed.

## 1. Actual chart and normalization

Use an original Gaussian source Z[i]^d with positive rational Hermitian H, original cap z*Hz<=B, and the padded cyclotomic chart of the pinned symmetry processor. Thus n=2m is dyadic, d<=m, y=sum_(j<d) z_j zeta^j, and A=sigma_5. Enumerate the m complex embeddings fixing Q(i) in sigma_5 order and write y_a for their values, with a modulo m. Fourier orthogonality gives sum_a |y_a|^2=m||z||^2. Acquire the positive rational number

    R0=m B tr(H^(-1)).                                      (1)

Every original cap word has w_a=y_a/sqrt(R0) satisfying sum_a|w_a|^2<=1. This normalization is used to describe real variables; no irrational coefficient is introduced below, because a squared homogeneous degree-h tensor energy scales by the rational R0^h. The actual source, original metric, value lattice Gamma, projected value lattices Gamma_b and original root reader remain those of the symmetry processor.

Fix a nonempty coordinate block, or the whole degree-h binary bank. At site a fix ONE written rational G0-orthogonal projector Pi_a, where G0 is the binomial orbit-SUM metric on that bank. It is the same projector for every edge at this site. For v(w,w')=(w^(h-j)(w')^j)_j define the rational nonnegative polynomials

    A_a(w,w')=R0^h ||Pi_a v(w,w')||_(G0)^2,
    B_a(w,w')=R0^h ||(1-Pi_a)v(w,w')||_(G0)^2.                (2)

They have degree 2h in four real variables and A_a+B_a<=R0^h(|w|^2+|w'|^2)^h. Their expanded size is polynomial in numerical h and the written projector height. No root ratio or division by w is used, so zero and very small embeddings cause no chart singularity.

## 2. A finite graph covering every original cap word

Choose numerical integers L,Q>=1. Partition [-1,1]^2 into V=(2L)^2 closed rational rectangles of side 1/L; boundaries may be assigned by a fixed rule. For a rectangle D let

    c(D)=floor(Q min_(w in D)|w|^2).

The minimum is elementary rational arithmetic, attained at the coordinatewise nearest point to zero. For every actual normalized cap tuple choose rectangles D_a containing w_a. Then sum_a c(D_a)<=Q.

For each possible initial rectangle D_0 form a length-m layered graph. A state records the initial rectangle, the current rectangle D_a and accumulated integer score s in {0,...,Q}. A transition at site a to D_(a+1) adds c(D_a), discarding scores above Q. After the last transition require D_m=D_0. The accepted paths are exactly the cyclic rectangle sequences with the stated score bound. There are O(m V^2(Q+1)) states and O(m V^3(Q+1)) edges. These are numerical costs, not logarithmic costs in L,Q. Every original cap word is represented by at least one accepted path; no shell word, root address or unknown minimum is supplied.

For every site and rectangle pair compute rational upper bounds a_e,b_e for the respective maxima of (2) on D_a times D_(a+1), each with absolute overestimate at most a written rational tau>0. The domain has four real variables, and the polynomial degree is 2h. Fixed-variable real quantifier elimination and bisection acquire these bounds in polynomial numerical h, coefficient height and log(1/tau) bit cost. The initial upper bound is (4R0)^h. Identically zero polynomials can be recognized and assigned zero. There are only O(m V^2) distinct local optimizations; copies of an edge for different initial states or scores reuse the bounds. Algebraic maximizers are not required as output.

The resulting rational graph and edge bounds meet the exact input contract of the profile-metric optimizer. Longest-path separation fixes only the initial state, not a sequence of m choices. The graph preserves cyclic adjacency and a global amplitude budget. Bounds on different edges are allowed to be attained at inconsistent points inside a shared rectangle: they remain certified upper bounds on every represented actual tuple. This is a controlled relaxation, not an assertion that every path is a physical word.

## 3. Refinement has an explicit finite price

Here is a completeness statement for this particular relaxed reference. Fix positive written coefficients c_a,d_a and let E_a=c_a A_a+d_a B_a. Suppose the continuous normalized ball satisfies

    max_(sum |w_a|^2<=1) product_a E_a(w_a,w_(a+1))<=1-eta,  (3)

where 0<eta<=1 is rational. Put U=(4R0)^h, M0=max(1,all c_a,all d_a), K0=M0 U, and

    delta0=eta/[4m(K0+1)^(m-1)].

It suffices to take Q>=8h m^2/eta, L>=max(1,8M0 h U/delta0), and tau<=delta0/(4M0), with integer ceilings where necessary. Then every accepted graph path obeys product_a(c_a a_e+d_a b_e)<=1-eta/2.

To prove this, choose in each path rectangle its minimum-norm point v_a. The score condition gives sum|v_a|^2<=1+m/Q. Total homogeneity of the product gives product E_a(v_a,v_(a+1))<=(1+m/Q)^(hm)(1-eta). On the four-real-coordinate square the derivative norm of each squared projected tensor energy is at most hU: the tensor derivative is bounded by h||w||^(h-1), and ||w||<=2. A rectangle-pair has diameter 2/L. Thus c_a a_e+d_a b_e is at most E_a(v_a,v_(a+1))+epsilon, where epsilon=2M0(2hU/L+tau)<=delta0<=1. Each E_a is at most K0. Expanding a product, the total additive overestimate is at most m epsilon(K0+1)^(m-1)<=eta/4. Also (1+m/Q)^(hm)<=exp(eta/8)<=1+eta/4. These inequalities prove the claimed slack.

This is a finite refinement theorem, not a free small-mesh assertion. The required numerical L or Q can be large. Their logarithms, the bound coefficients and tau have polynomial written heights, but the graph has polynomial NUMERICAL L,Q size. A quasipolynomial graph follows only for the chosen numerical mesh/score portfolio within that budget. Equation (3) concerns the explicit ball relaxation; it is not inferred from a metric valid only on the smaller original ellipsoid.

## 4. Composition and exact scope

Apply the bounded strict-margin profile optimizer to this acquired graph and the actual value lattice. It searches the fixed site projectors' two-scale metrics, obtains an exact field-Hermitian metric with product retention and positive actual covolume whenever its written box/margin promise holds, and then the existing canonical-section and original-reader processor applies. Its actual index and projection glue are retained. No count, sampling distribution or attained-shell span is needed to acquire this graph.

The new supply here is a finite original-cap cover, including all local energy certificates. It does not establish that the optimized covolume exceeds one. The continuous relaxation, finite mesh price, tested weight family and quantum ring-rank price remain explicit. The native fixed-rank refinement is separate precisely because it can replace the Euclidean relaxation by the original sitewise metric.

Root requested an acquired correlated cover; the proof auditor supplied the cyclic rectangle and integer-score construction; this note adds its exact acquisition and refinement accounting. The frozen profile optimizer is [profile dag metric optimization and exact tensor equations](PROFILE_DAG_METRIC_OPTIMIZATION_AND_EXACT_TENSOR_EQUATIONS.md) (reviewed private source), SHA256 a88129d79487c79bd42be9d4b01c601894cb9dd1a8c21f78f6aa3ae99fbb54d1. The symmetry/value/readout source is [symmetry-block processor](SYMMETRY_BLOCK_TENSOR_MENUS_AND_LARGE_DEGREE_QUANTUM_SECTIONS.md) (reviewed private source), SHA256 54110bcaacf0b60cff949d29662c35a132b42507eb685dd5a93bcd7a751691b5. Fixed-variable real algebraic maximization uses the freshly checked contracts in [universal orbit menus and exact block reference optimization](UNIVERSAL_ORBIT_MENUS_AND_EXACT_BLOCK_REFERENCE_OPTIMIZATION.md) (reviewed private source), SHA256 3dc3bab2efd091eac5cc94e415e721dce43e7884ac81f89553bd4cbaf407d948, Section3, with the same precise Basu/Safey--Zhi source scope. Frozen predecessors are unchanged.

Reviewed private source: SHA256 `51885d38c2d67e7a7492b8b33ef2dc70913644fe51dc2941e1b80a0c10a6f879`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed source bodies; linked published copies retain their recorded proof scope.
