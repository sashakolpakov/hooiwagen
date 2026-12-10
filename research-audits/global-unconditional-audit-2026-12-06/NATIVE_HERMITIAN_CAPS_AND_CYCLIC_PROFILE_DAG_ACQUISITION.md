# Native Hermitian caps and cyclic profile DAG acquisition

Constructive companion, 10 December 2026. For fixed module rank this acquires a correlated finite cover of the ORIGINAL Hermitian cap, together with all local tensor-energy bounds. It supplies the graph required by the profile-metric optimizer without a shell oracle or a minimum-bearing address. The original metric is not replaced by a uniform sphere. A passing determinant or proper-section test remains measured. No mathematical program or numerical replay is used.

## 1. Original source and a readable field packing

Let K=Q(zeta_(2n)), n=2m>=8 dyadic, R=Z[zeta], E=Q(i). The input is a full projective R-module L contained in K^r, given by its actual ordinary basis, and a written positive definite K-Hermitian matrix H. Here r is fixed. The original squared metric and cap are

    q(x)=(1/m) sum_(a=0)^(m-1) x_a* H_a x_a,   q(x)<=B,     (1)

where a indexes the embeddings sigma_5^a fixing E and B>0 is rational. Ordinary Gram data and its original coordinate transports are retained. Unimodularity is not required. This native fixed-rank hypothesis is substantive: a general growing-rank Gaussian Hermitian matrix is not silently treated as a fixed-rank K-Hermitian form.

Let r' be the least dyadic integer >=r, put n'=r'n, m'=r'm, and K'=Q(eta_(2n')) with eta^r'=zeta. Acquire a positive integer d clearing the denominators of every coordinate of the actual basis of L and define

    y=d sum_(j=0)^(r-1) eta^j x_j in R'=Z[eta],  A=sigma_5.  (2)

The powers 1,eta,...,eta^(r'-1) are a K-basis, so this packing is injective and its inverse on the actual image is exact. The source image need not be R'-stable. Its ordinary basis is written, and the two maps y,Ay are additive. The degree-h binary value lattice Gamma=span_(R'){(y^(h-j)(Ay)^j)_(0<=j<=h):x in L} is acquired by the existing exact additive-translation theorem with downward closure binom(h+2,2). This is the actual R'-span, not a substituted free coefficient lattice. Its basis and all denominators have polynomial numerical n,h and original-bit cost, with an exponent allowed to depend on fixed r.

Gamma has full R'-rank h+1. Indeed, a polynomial identity on the full ordinary source would hold on K^r. Restricting to the first coordinate gives a homogeneous identity in x,sigma_5 x for all x in K. Their ratios have infinitely many values, so a nonzero binary polynomial cannot vanish identically. The same argument applies to every nonempty coordinate block. Acquire actual projected lattices Gamma_b, their indices and projection glue by HNF as in the symmetry processor.

A supplied nonzero homogeneous equation F(y,Ay)=0 has at most h K'-ratios Ay/y. For each root lambda, ker_E(sigma_5-M_lambda) has E-dimension at most one; intersect it with the actual packed ordinary source and optimize the ORIGINAL metric there. Its ordinary rank is at most two. All roots, false intersections, transport heights and exact small-rank searches are paid. A nonzero recovered y gives a unique original x. This uses no global R'-basis for L.

## 2. Rational local preconditioning retains the exact cap

At each base site acquire an invertible rational complex matrix C_a such that

    P_a=C_a^(-*) H_a C_a^(-1),   (1/2)I<=P_a<=2I.

One can approximate a Cholesky factor to sufficient relative precision and then verify both matrix inequalities exactly at the chosen real algebraic embedding. Rational approximation heights and verification costs are polynomial in the written field degree and original height for fixed r. Positive eigenvalue lower bounds follow from the nonzero algebraic determinants and their written heights; no numerical condition-number assumption is made. Conjugate sites use conjugate matrices. No algebraic square-root extension is kept in the output.

Choose a positive dyadic rational s with 2<=s^2/(mB)<=8, and write x_a=s C_a^(-1)t_a. Define the exact local quadratic score

    e_a(t)=(s^2/(mB)) t*P_a t,   I<=e_a<=16I.               (3)

Equation (1) becomes q(x)/B=sum_a e_a(t_a). Thus every original cap word gives t_a in [-1,1]^(2r), and its total score is <=1. This is an equality with the original metric. The independent rational C_a do not need to descend from one field matrix: they are only coordinates used to certify the finite cover. The final tensor metric is separately descended by the optimizer.

All real coefficients of (3), and of the tensor polynomials below, lie in the real subfield of K'. Individual C_a and s are rational complex/rational, so uncontrolled composita of sitewise algebraic square roots do not occur. A fixed-variable real-algebraic query can encode that coefficient field with one real primitive variable, its minimal polynomial and a rational isolating interval. This adds one variable and polynomial field degree, rather than one variable per coefficient or embedding.

## 3. Exact cyclic score graph

Choose numerical integers L0,Q>=1. At each base site use the V=(2L0)^(2r) closed cubes of side 1/L0 in [-1,1]^(2r). Acquire

    c_a(D)=floor(Q min_(t in D) e_a(t))

exactly by constant-variable real-algebraic comparisons. For example, binary search for the largest integer j with e_a(t)>=j/Q throughout D, using 0<=e_a<=32r on the cube. This handles exact equality at a threshold; approximate floors are not substituted. All actual cap tuples satisfy sum_a c_a(D_a)<=Q.

Fix an initial cube and build a length-m cyclic layered graph. The state stores that initial cube, the current cube and score 0,...,Q. A transition at site a adds c_a(D_a); after the last transition its next cube must equal the initial cube. There are O(m V^2(Q+1)) states and O(m V^3(Q+1)) edges. Every original cap word is represented. No Cartesian product of m local addresses is listed.

The relaxation shrinks under refinement. Any points chosen in the cubes of an accepted path satisfy

    sum_a e_a(t_a)<=1+m/Q+64rm/L0.                           (4)

Indeed each cube minimum is less than (c_a+1)/Q. The gradient norm of (3) on the cube is at most 32sqrt(2r), and a cube diameter is sqrt(2r)/L0. This gives the displayed oscillation. In particular the graph relaxes only the original local-energy constraint by a written amount. It is not a substitute spherical metric. Vertices or paths still need not be actual lattice words.

## 4. All extended-site tensor energies are local edge polynomials

Label the m' embeddings of K' fixing E by alpha=(a,t)=sigma_5^(a+tm), 0<=a<m and 0<=t<r'. At a nonclosing base edge, sigma_5 sends (a,t) to (a+1,t). At the closing edge it sends (m-1,t) to (0,t+1 mod r'). Consequently each extended-site pair (y_alpha,(Ay)_alpha) is a known complex linear function of only the two adjacent base-site vectors t_a,t_(a+1), through (2) and the rational coordinates in Section2.

Fix a nonempty coordinate block of the binary bank over K', or the whole bank. Fix one written rational complex orthogonal projector at each extended site, always the same projector for every edge at that site. Its baseline is the binomial orbit-SUM metric. The parallel and perpendicular squared energies of the actual binary tag are nonnegative real polynomials of degree 2h in 4r real variables. Their coefficients have polynomial numerical n',h and original height. Acquire rational upper bounds on their maxima over each adjacent cube pair to any written absolute tolerance tau>0. Fixed-variable quantifier elimination plus bisection has polynomial numerical n',h, written heights and log(1/tau) cost for fixed r. Coefficientwise absolute sums give explicit finite rational initial bounds. There are O(m' V^2) distinct local queries.

To use the FROZEN two-term profile optimizer literally, replace each base transition by a chain of r' subedges. Its intermediate states remember the two selected cubes and score and make no fresh choice. The subedges carry the r' extended-site bounds and their distinct weight pairs. Charge the base score exactly once. The graph now has m' local-energy factors per path, with only a fixed-r' enlargement of its size. This avoids treating a product of r' two-term energies as a single two-term expression. Actual cap tuples retain every factor and hence their complete product over all complex embeddings.

For a FIXED rational metric one may additionally bound the product of all r' local energies directly on the same adjacent cube pair. That polynomial has degree 2hr' in 4r variables, so the same fixed-rank real-algebraic routine prices this tighter edge certificate. This is a separate fixed-metric verification improvement; it is not assumed as an unproved separation oracle for the frozen optimizer.

## 5. Finite refinement, measured success and cost

There is also a finite completeness statement for any fixed strict product-retaining metric on the original cap. Suppose its product of all m' local tag energies is <=1-eta on the ENTIRE REAL cap q<=B, not only its lattice words, with rational eta in (0,1]. From the written polynomials acquire rational uniform upper bounds for the local energies and, separately, for the derivatives of EACH WEIGHTED parallel piece and EACH WEIGHTED perpendicular piece on the cube. Choose in every path cube an actual minimizer of e_a for the argument, not as an algorithmic lattice witness. Their total energy is <=1+m/Q. Homogeneity scales the product by at most (1+m/Q)^(hm'). Thus Q>=8h m'm/eta controls this enlargement. Sum those two pieces' individual derivative bounds times cube diameter and their weighted edge-maximization tolerance contributions to bound each factor's remaining error. Combined-energy derivatives may instead be used for the direct combined fixed-metric verification option of Section4. If each factor error is at most eta/[4m'(U+1)^(m'-1)] for a uniform upper bound U on the fixed metric's local energies, the product error is <=eta/4. Choosing L0 and tau from these explicit derivative bounds then leaves a strict graph margin. All parameter bit lengths are polynomial in the displayed data, but their NUMERICAL values determine graph size. No quasipolynomial refinement bound is inferred merely from continuity or small bit length.

Compose the acquired rational graph with the profile-metric optimizer on the ACTUAL projected value lattice. Its written log-box/margin contract remains explicit. Whenever it returns a product-retaining rational metric with positive actual covolume, the proper canonical prefix and the complete reader in Section1 produce an original minimum, provided B retains that minimum. Actual proper-prefix acceptance remains available separately. A rational metric's graph certificate can also be checked directly, independently of how the metric was obtained.

For fixed r, all ordinary graph/edge acquisition costs are polynomial in numerical n',h,L0,Q and the written heights/tolerances, with fixed polynomial exponent on original input height. The actual two-reading value acquisition has the same fixed-height contract. In the symmetry-block version the block rank is at most ceil((h+1)/m'); h=O(n' polylog n') therefore has the previously paid quasipolynomial primary calls. A quasipolynomial numerical mesh/score/degree portfolio has quasipolynomial total size. The sufficient determinant gap and existence of a passing affordable portfolio are NOT supplied by this graph theorem.

## 6. Credits and exact composition scope

Root proposed packing fixed native rank into a fixed-degree cyclotomic extension and retaining the original local Hermitian energy. The proof auditor checked rational local preconditioning, edge labels and the literal subedge interface. The basic cyclic supplier is [cyclic embedding grids and acquired profile covers](CYCLIC_EMBEDDING_GRIDS_AND_ACQUIRED_PROFILE_COVERS.md) (reviewed private source), SHA256 51885d38c2d67e7a7492b8b33ef2dc70913644fe51dc2941e1b80a0c10a6f879. The frozen optimizer is [profile dag metric optimization and exact tensor equations](PROFILE_DAG_METRIC_OPTIMIZATION_AND_EXACT_TENSOR_EQUATIONS.md) (reviewed private source), SHA256 a88129d79487c79bd42be9d4b01c601894cb9dd1a8c21f78f6aa3ae99fbb54d1. Actual value acquisition, projected glue, marked metrics and complete roots use the FULL-reviewed [symmetry source](SYMMETRY_BLOCK_TENSOR_MENUS_AND_LARGE_DEGREE_QUANTUM_SECTIONS.md) (reviewed private SHA54110bca) and [bridge](ACQUIRED_TENSOR_SECTIONS_BINARY_PULLBACK_AND_MOD_FIVE_READOUT.md) (reviewed private SHA613ed854). Fixed-variable real-algebraic operations use the narrow, freshly checked Basu/Safey--Zhi contracts in [rational-menu companion](UNIVERSAL_ORBIT_MENUS_AND_EXACT_BLOCK_REFERENCE_OPTIMIZATION.md), reviewed private SHA256 3dc3bab2efd091eac5cc94e415e721dce43e7884ac81f89553bd4cbaf407d948. No new theorem about uniform feasibility, finite-shell counting or state preparation is imported.

Reviewed private source: SHA256 `112c34a94fe082e11583815599e10e6e3b500036f90b4d9ccbf60407e8fd78e7`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed source bodies; linked published copies retain their recorded proof scope.
