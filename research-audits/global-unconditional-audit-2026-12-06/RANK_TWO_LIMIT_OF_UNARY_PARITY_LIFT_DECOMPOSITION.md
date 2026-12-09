# A rank-two limit of the unary parity-lift decomposition test

Analytical audit note, 9 December 2026. The example and its scope were independently checked with the root reviewer. No mathematical execution. This is a counterexample to a particular extension of the unary stopping test, not to polynomial decomposition or minimum selection in higher rank. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS.

## 1. The unary antecedent and the tested extension

The external [unary decomposition note](https://github.com/sashakolpakov/hooiwagen/blob/df181a81d4b4a8c57b41499d9b58014b8df476f2/research-audits/dyadic-single-row/DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md) is pinned at commit df181a81d4b4a8c57b41499d9b58014b8df476f2, 99 lines, SHA256 18479ea95918c2eb75946a6fd61cdda43b5ce68ae9861f22c1047a439913c98d. The historical 91-line snapshot was fully read at SHA256 b28d29cc500c82d244c4a84b76993b895efa13fc7f575410a1758184b6439fb7. Its complete ordinary-decomposition section, from "Cost for shortest-vector search" to the next heading, is byte-identical in the published copy. This records the reviewed unary core, not a FULL review of the published 99-line note or its added all-conductor and closest-vector scope. Its unary ordinary-decomposition argument uses transitivity of the mark on the ordinary indecomposable factors. A proper decomposition therefore supplies an isometric involution S anticommuting with the mark J, with integral projectors (1+S)/2 and (1-S)/2. In a field chart this is S=c tau, where tau(zeta)=-zeta.

The prescribed-generator call in that unary argument is exactly [Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2): the quotient ideal C=I/(tau I) and totally positive v=(tau alpha)/alpha must satisfy C bar(C)=(v), after which the deterministic algorithm decides whether C=(c), c bar(c)=v. Root multiples exhaust its solutions; subsequent involution and projector tests are essential. Theorem 1.3 and the ideal-lattice/final algorithm interfaces in Sections 9 and 18 were reopened directly. None of that theorem is asserted for arbitrary-rank hermitian matrices.

The extension tested here would declare a rank-r source ordinarily indecomposable whenever it has no tau-semilinear integral isometry with the required parity projectors. Even allowing EVERY tau-semilinear integral isometry, that stopping implication fails for r=2.

## 2. An explicit original-metric source

Let n>=4 be a power of two, K=Q(zeta), zeta=zeta_(2n), R=Z[zeta], and q_0 the squared Euclidean norm in the ordinary power basis. Put

    alpha=3+zeta+zeta^-1,   q_alpha(x)=Tr(alpha x bar(x))/n,
    L=R direct-sum R,      q(x,y)=q_alpha(x)+10 q_alpha(y),
    J(x,y)=(zeta x,zeta y), tau(zeta)=-zeta.                 (1)

Every real conjugate of alpha is strictly greater than one, so (1) is positive and J is an integral isometry. In the original coefficient basis, the first Gram is 3 Id+J_0+J_0^T, where J_0 is the signed cyclic shift. The second Gram is ten times the first. All entries are bounded by 30 and the ordinary dimension is 2n.

The exact identity

    q_alpha(x)=q_0(x)+q_0((1+zeta)x)                         (2)

shows that its entire minimum shell is {+/-zeta^j:0<=j<n}, of squared energy 3. Indeed a nonzero (1+zeta)x has even coefficient sum modulo two, so its coefficient squared norm is at least 2. If q_0(x)>=2, (2) gives q_alpha(x)>=4. If q_0(x)=1, x is a signed monomial and the two distinct terms of (1+zeta)x have squared norm 2.

Each unary factor in (1) is ordinarily indecomposable. In an orthogonal decomposition, any minimum must lie in a single factor. Thus each coefficient basis vector lies in one factor; the nonzero neighboring inner products force all of them into the same factor, since the signed cycle graph is connected. Consequently L has exactly the displayed two ordinary indecomposable factors, with minima 3 and 30. In particular, the rational span of its words of energy at most 3 is exactly K direct-sum 0.

## 3. No tau-semilinear integral isometry exists

First, the ideals (alpha) and (tau alpha) are coprime nonunit ideals of R. They are nonunit because all conjugates of alpha and of tau alpha are greater than one, so their positive integer norms exceed one. A common prime ideal would contain their sum 6 and their difference 2(zeta+zeta^-1), hence lie over 2 or 3. The unique dyadic prime is excluded because alpha reduces to 1 there. At an odd prime over 3, a common divisor would give zeta+zeta^-1=0 and therefore zeta^2=-1. Reduction of zeta at an odd prime retains its order 2n, since the conductor is a power of two; this contradicts 2n>=8.

Suppose S were a tau-semilinear integral isometry of L. It preserves the set of words of energy at most 3 and therefore its rational span K direct-sum 0. Its restriction is c tau for some nonzero c in K. It preserves the actual first-track lattice R, so cR=R and c is a unit. Isometry of the first-track metric gives

    alpha c bar(c)=tau alpha.                              (3)

Taking principal ideals in (3) forces (alpha)=(tau alpha), contradicting the preceding coprimality. Thus L admits NO tau-semilinear integral isometry, whether or not involution and projector conditions are imposed.

The two obvious projectors onto its actual factors are integral, orthogonal and K-linear: they commute with J. Their existence is fully consistent with the absence of an anticommuting parity lift. Unary transitivity has failed: the two indecomposable factors form two length-one mark orbits.

## 4. Cost and constructive scope

The entire family is written with polynomial size in n and bounded Gram entries. Its stated minima, integrality and failure of the parity test have elementary proofs above; no enumeration or arithmetic experiment is used. Arbitrary written unimodular coordinate changes preserve these assertions, and transporting the Gram and mark has polynomial cost in their written size. The example does not hide a difficult minimum: an original shortest word is explicitly (1,0).

This identifies a necessary additional interface for a higher-rank decomposition strategy: the algorithm must also discover integral self-adjoint K-linear projectors separating distinct mark orbits, or otherwise separate those orbits. Testing only tau-semilinear parity lifts cannot certify indecomposability in that setting. It does not show that this extra interface is hard.

There is an immediate positive conditional extension. If an integral original-metric orthogonal decomposition into at most r unary marked tracks is already acquired, apply the unary decomposition algorithm to each track, solve one terminal factor of each track by ordinary exact SVP, and compare the resulting original minimum energies. If their terminal dimensions are b_i, charge sum_i 2^O(b_i) poly(beta), not polynomial time for unrestricted b_i. Integral cumulative orthogonal projectors have original-coordinate columns bounded by sqrt(G_ii Tr(G^-1)); their image HNF bases and refreshed charts therefore have polynomial height in the original input. This preserves the fixed original-height exponent for fixed r. Acquisition of those tracks, and small terminal factor dimension on arbitrary inputs, are separate requirements.

Author scope check: the counterexample concerns the literal no-parity-lift stopping test. It neither refutes the unary theorem nor supplies a general higher-rank obstruction, a hardness reduction, or a failure of unrestricted Gram-dependent minimum selection.

Full analytical coverage through (3), Sections 1--4. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS.
