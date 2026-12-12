# What one ordinary row can expose at a linear minimum

Let \(L=L^\#\) be integral, unimodular and marked of fixed native rank, with ordinary dimension \(d=rn\). Fix \(A,\rho,C>0\), take a primitive ordinary dual row represented physically by \(u\in L\), and put \(U=\|u\|^2\le A d^2\). Work on inputs with \(\mu=\lambda_1(L)^2\ge\rho d\). These bounds include the lengths guaranteed for the independent integral dual rows in the standard marked short-frame preprocessing at determinant one. The conclusions below hold for sufficiently large \(d\) depending only on \(A,\rho,C\). The algorithm can use the measured ranks and indices directly.

Write \(H=L\cap u^\perp\). Then \(D=\det\operatorname{Gram}(H)=U\), and \(H^\#=\operatorname{pr}_{u^\perp}L\). For general saturated \(S=L\cap V\) one has \(\operatorname{pr}_V L=S^\#\) by extending an integer functional from the primitive section and identifying \(L=L^\#\). The two complementary sections have the same covolume since volume multiplication applied to the projection gives \(\operatorname{covol}(L)=1\).

If \(v_1,\ldots,v_h\in H^\#\) are independent of squared length at most \(c\), lift them to \(L\) and adjoin \(u\). By perpendicular projection and Hadamard, the squared covolume of their span's saturated original section is at most \(Uc^h\). Its squared minimum is at least \(\mu\); Hermite's cube bound gives
\[
                      (\mu/(h+1))^{h+1}\le U c^h.
\]
In particular every nonzero \(v\in H^\#\) satisfies \(\|v\|^2\ge \mu^2/(4U)\). At any fixed \(c\), all such projected vectors through the cap span at most one ordinary dimension, by taking \(h=2\). The same Gram determinant argument applies successively to projected lifts in a flag of subspaces, with \(c^h\) replaced by the product of the squared Gram–Schmidt lengths.

Apply the [determinant-halving procedure](GAUSSIAN_APPROXIMATION_ON_UNMARKED_INTEGRAL_SECTIONS_AND_ORDINARY_SCORE_FIBERS.md) to \(H\), retaining kernel \(K\). A first cut, if present, is uniquely determined up to sign. A second cut would give an original three-dimensional normal section of Gram determinant at most \(U/4\). Indeed each kernel is saturated in \(L\), and every cut more than halves its Gram determinant, also that of its orthogonal section. The lower bound \((\mu/3)^3\) excludes this event. If one cut occurs, the lattice \(Q=H/K\) has spacing \(1/\|v\|\), so every attained affine score and every rational target has quotient closest squared cost
\[
                     \delta_Q^2\le \frac1{4\|v\|^2}\le U/\mu^2.
\]
If no cut occurs the correction is zero. Consequently the integral correction to the real floor from this particular [high-cap test](EXACT_AFFINE_SECTIONS_AT_A_LARGE_ORIGINAL_COST.md) is bounded independently of the degree on these sources. The actual affine fiber can have a larger minimum. In fact, after one cut \(v\), adjoining a lift of any nonzero \(w\in K^\#=\operatorname{pr}_{K}L\) gives a three-dimensional original normal section of determinant at most \(U\|v\|^2\|w\|^2\). Thus \(\|w\|^2\ge(\mu/3)^3/(U\|v\|^2)>2\mu^3/(27U)\). For large \(d\) its fixed through-\(C\) list consists of zero alone.

There is also an original-word computation common to all score symbols. Let \(N=K^\perp\) in the full source. List \(K^\#\) through squared cap \(C\) at zero by at most \(U\) original complete affine-ball calls. Set
\[
              N^+=N+\operatorname{span}_{\mathbb Q}\{v\in K^\#:\|v\|^2\le C\}.
\]
Each listed vector is a projection of an original word. Starting from \(\mathbb Q u\), the possible cut first adds one direction with squared perpendicular length less than \(1/2\). A lift of an independent short projected vector then adds a direction with squared perpendicular length at most \(C\); projection away from earlier added directions only decreases this length. The first three-dimensional span obtainable this way would therefore have an original section of squared covolume at most \(U\max(1,C)^2\), less than \((\mu/3)^3\) in the stated range. It follows that \(\dim N^+\le2\). Its actual rational basis, original lattice intersection, and an exact shortest word of that intersection are computable. The search uses one binary SVP at the end and does not need to know \(\mu\).

For a homogeneous original search let \(x\) be a first, impose the ordinary reading \(\langle u,x\rangle=a\), and use a cap \(B\ge\mu\). Write \(m_a=a^2/U\) for the real floor and \(\delta_a^2\) for the closest squared quotient cost after subtracting any integral offset of this attained fiber. Orthogonal decomposition gives
\[
               \|\operatorname{pr}_Kx\|^2\le B-m_a-\delta_a^2.
\]
Thus if the high-cap test passes for the score of any first, that first lies in \(N^+\). Exact SVP in \(L\cap N^+\) returns an original first in that case. It also succeeds whenever \(N^+\) contains a first for another reason. Only actual candidates and their original costs are returned without the coverage premise. The construction covers all scores of this row jointly; it does not force a first into such a plane for an arbitrary source. The rank-two conclusion uses the physical row length bound \(U=O(d^2)\); adaptive longer rows require their own determinant estimates.

If all passing shortest-word labels are needed, list all shortest vectors in the final plane. One closest representative in each coset modulo three times the plane lattice suffices at its nonzero minimum: two different firsts in the same coset would yield a shorter nonzero vector after division by three. Retain the representatives at the measured binary minimum. When the plane contains an original first, these are precisely the original firsts in the plane and include all the successful scores. In dimension two there are at most six such oriented vectors by the elementary angle bound of \(60\) degrees. The global conclusion remains conditional on the plane containing a first.
