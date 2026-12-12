# Scope of joint row certificates and Hermitian covariance tests

The sufficient joint-row certificate in [JOINT_ROW_CERTIFICATE](../dyadic-single-row/JOINT_ROW_CERTIFICATE.md) is valid. Its own proved ceiling prevents it from covering arbitrary graph inputs with shallow cells, regardless of how rows are discovered. The integral Hermitian covariance proposal encounters a separate global factorization obstruction. Neither statement is a lower bound for exact Boolean Sherali–Adams applied to the original integer equations.

## A polynomial exact LP for a specified row portfolio

Fix a cell, k primitive field rows, their exactly computed nonzero image prices d_i, and the eligible proportionality groups. Put A_i=r_iᵀr_i and D=2n. The full weight condition I−sum_i c_i A_i positive semidefinite is a linear matrix inequality, not generally a linear program. Even the constant rows (1,0) and (1,1) give the two-by-two condition

    1−c_1−2c_2+c_1 c_2 ≥ 0,

along with the principal-minor conditions. Its feasible boundary is curved. The copies in the coefficient basis do not remove this distinction.

There is a directly usable polynomial-size rational LP for a sufficient subset. Introduce c_i≥0, symmetric auxiliaries z_ab≥0 for a<b, and a lower bound beta. Require

    z_ab ≥  sum_i c_i (A_i)_ab,
    z_ab ≥ −sum_i c_i (A_i)_ab,
    1−sum_i c_i (A_i)_aa ≥ sum_{b≠a} z_ab,
    beta ≤ sum_{i outside G} c_i d_i   for every eligible group G.

Include the empty group; in the unconditional cell all row groups are eligible. The first three inequalities make I−sum_i c_i A_i symmetric diagonally dominant with nonnegative diagonal, hence positive semidefinite. The last inequalities are exactly the row certificate's vanishing-group deduction. An optimal beta greater than the incumbent squared energy minus one certifies that cell by integrality. The LP has polynomially many rows and variables in D+k and rational data of polynomial bit length. Exact rational LP therefore finds and verifies the best certificate in this explicitly restricted family in polynomial time. This is a sufficient algorithm for a supplied finite portfolio, not a theorem that the portfolio or the diagonal-dominance restriction always suffices.

A numerical SDP may propose stronger rational weights, which can be checked by exact rational symmetric elimination. A floating feasible status alone is insufficient. Exact feasibility for a general linear matrix inequality should not be silently priced as ordinary LP.

## Why arbitrary row discovery does not restore coverage

For a primitive row r_i=(a_i,b_i), its graph image is (a_i+b_iH,Q)=pi^{e_i}R. With u_i=floor(e_i/n), each coordinate functional of 2^{-u_i}r_i belongs to the Euclidean dual L#. Therefore

    ||r_i||_HS² ≥ n 4^{u_i} μ(L#),
    sum_i c_i ||r_i||_HS² ≤ 2n.

The dyadic grid supplies d_i≤4^{u_i+1} on the full lattice and d_i≤n 4^{s+u_i} on every stated depth-s cell. Combining the inequalities, even before deducting a vanishing group, gives

    B_L ≤ 8 / μ(L#),
    B_cell ≤ 2n 4^s / μ(L#).

These bounds do not depend on the number of rows, their coefficient heights, their discovery method, or a different portfolio being chosen on every cell. The orthogonal conjugate rotation identifies QL# with L, so μ(L#)=μ(L)/Q². On the verified four-line family, μ(L)=3Q²/8. Every unconditional certificate is consequently at most 64/3, and every depth-s certificate is at most (16/3)n4^s. For Q proportional to n, a bounded-depth portfolio cannot prove the true minimum of order n², even if all first-track parity cells or all primitive pi-valuation cells are available. Depth at least log_2(Q/sqrt(n))−O(1) is necessary for this particular certificate class. That necessary depth does not itself force a specific enumeration algorithm, but explicitly listing the complete depth-s residue partition has 2^{sn} cells.

This is an obstruction to the certificates' expressive power. Exact SA used merely to discover these rows or weights cannot defeat it. SA applied to simultaneous exact projected-word choices would define a stronger certificate system, whose degree and size would need separate proofs.

For a fixed congruence exponent, searching arbitrary coefficient rows also has an unpriced lattice optimization step. At the full-Q image level, the unconstrained row module {(a,b):a+Hb=0 mod Q} is isometric to the original graph by (a,b)↦(b,−a). With isotropic quadratic pricing, its exact nonzero optimum is the original graph minimum up to the known Hilbert–Schmidt factor n. Imposing row primitivity changes that optimization problem, so this observation is not an equivalence or hardness proof for primitive-row discovery. It does show why generic exact optimization over all row candidates is not automatically a cheap column-pricing oracle. LLL-generated finite portfolios remain legitimate heuristics with exact final verification.

## Hermitian tensors retain a separate global obstruction

The rank threshold in [HERMITIAN_COVARIANCE_GAP](../dyadic-single-row/HERMITIAN_COVARIANCE_GAP.md) checks out. For a field-rank-two tensor C=GMG† that is positive semidefinite at all embeddings, det(M) is a nonzero totally positive algebraic integer. Trace versus determinant and AM–GM imply av tr(C)≥2Q. Equality forces C=QI. When 4 divides Q and H=1 mod 2R, the inverse image has bottom-right entry (1+H Hbar)/Q, whose constant coefficient is 2 mod 4 before division, so the endpoint tensor is not integral. Below this threshold, rank one is necessary; it is not sufficient for global word factorization.

For U=A/Abar with U Ubar=R, I=mU, and the compiled line w=(1,rho), the tensor C_0=m²ww† has local word factors at every rational prime. A local generator b of A gives z=b/bbar, which generates U locally and satisfies z zbar=1. Thus mwz belongs to the local graph and factors C_0. These local factors establish integrality of the tensor in the graph chart. They do not provide a single global graph word.

Indeed a global factor v with vv†=C_0 would necessarily have v=mws with s in U and s sbar=1. Its coefficient norm is one. In particular this cannot happen when μ(U)>1; for a nonprincipal U it would also contradict (s)=U, since both ideals have norm one. The compiler's quantitative gap places C_0 strictly below the genuine graph minimum on the supplied examples. Providing the rational field factor mw and its saturated line does not eliminate the remaining unary ideal optimization.

Consequently integral Hermitian PSD tensors, field rank one, and compatible factorability at every finite prime and infinity still do not constitute an exact global SVP relaxation. The many false tensors on one common line additionally obstruct listing all such tensors by trace. This does not rule out processing their common line or grouping them implicitly.

There is no automatic transfer to Boolean SA. Local factors over p-adic completions need not assemble into a positive distribution, or low-degree pseudomoments, on the finite binary coefficient variables. A hierarchy lower bound for that exact encoding requires an explicit moment construction or a degree-preserving reduction. Conversely, the tiny exact SA refutation already audited provides no uniform theorem overcoming these global ideal-class obstructions.
