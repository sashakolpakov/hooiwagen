# Separating a full marked family of endomorphism comparisons

One rational covariance query can test infinitely many integral endomorphisms of a written marked lattice. The parameter can have as many ordinary coordinates as the source. An invertible semilinear term also makes the source problems on the kernels of singular comparisons affordable. These kernels yield actual source words during separation. [Original covariance sectors](TENSOR_TUBE_CERTIFICATES_FROM_THE_ORIGINAL_GRAM.md) · [Earlier short Galois endomorphisms](SPARSE_GALOIS_ENDOMORPHISMS_AND_RANK_ONE_READOUT.md)

Let \(L\) have Gram \(G\) and fixed rank \(r\) over \(R=\mathbb Z[\zeta_{2n}]\), in a written integral basis of dimension \(D=nr\). Write \(q(x)=x^tGx,\ s=s_1(L)\) in squared units. From the first canonical term obtain a rational \(s_0\) with \(s/2\le s_0\le s\), and take a rational \(B\ge\mu(L)\) with \(B=O(Ds)\), using \(\mu(L)\le Ds\).

## The parameter metric at a covariance

Let \(A\) be a parameter lattice of fixed ring rank. Give an additive family of integral maps \(S_a:L\to L\), linear in the parameter, with \(S_{\zeta a}=J S_a\), where \(J\) is the source mark. Require that \(S_a\) be injective for every nonzero \(a\). Explicit families on every input are given below. For a symmetric real matrix \(U\) put
\[
       H_U[a]=\operatorname{tr}(S_a^t G S_a U),\qquad C(U)=\operatorname{tr}(GU).
\]
Compute its matrix by polarization. It is linear in \(U\) and invariant under the parameter mark. For \(U=xx^t,\ 0\ne x\in L\), the parameter lattice with this Gram embeds isometrically into \(L\) by \(a\mapsto S_a x\). Its first squared normalized determinant is at least \(s\). The ordinary first canonical term of a marked lattice is marked by uniqueness. [First scales and arbitrary-target decoding](HN_DECODING_INDEX.md)

At a rational query \(U_0\succeq0\), \(H_0=H_{U_0}\) is positive semidefinite. If singular, compute a nonzero integral null vector \(a\). Return the violated linear inequality \(H_U[a]\ge s_0\). Otherwise compute its first canonical submodule \(V\). In an integral basis of \(V\) of ordinary rank \(j\), put \(d_0=\det(H_{0,V})/s_0^j\). If \(d_0<1\), return the rational linear inequality
\[
       \operatorname{tr}\bigl(H_{0,V}^{-1}H_{U,V}\bigr)\ \ge\ j+1-d_0.
\]
Every genuine \(H_{U,V}\) has determinant at least \(s_0^j\). AM–GM on its relative eigenvalues gives trace at least \(j d_0^{-1/j}\ge j+1-d_0\), while the query has trace \(j\). In the remaining case \(s_1(A,H_0)\ge s_0\).

## A complete affine comparison at that query

Choose an integral map \(T_0:L\to L\), fixed \(\gamma>1\), and an integer \(M\) with \(M^2s_0>\gamma^2 B\). Consider every \(T_a=T_0+M S_a\) in that offset family. For \(C(U_0)\le B\), its query cost is
\[
   \operatorname{tr}(T_a^t G T_a U_0)=M^2 H_0[a-t]+\Delta,\qquad
   t=-H_0^{-1}b/M,\qquad
   \Delta=\operatorname{tr}(T_0^tG T_0 U_0)-b^t H_0^{-1}b ,
\]
where \(b_i=\operatorname{tr}(S_{e_i}^t G T_0 U_0)\) in the parameter basis. The Schur residual \(\Delta\) is nonnegative since \(U_0\succeq0\). Run the marked arbitrary-target list on \(A\) at \(t\) and keep exactly the points through \((C(U_0)-\Delta)/M^2\) in squared distance. A negative threshold gives the empty list. A smaller \(M\), including one, also works at a query where the actual threshold fits the decoder's squared radius \(s_1(A,H_0)/\gamma^2\). All square-completion data have polynomial bit length. [Shifted list and failure contract](HN_DECODING_INDEX.md)

For every cheaper injective \(T_a\) the linear inequality \(\operatorname{tr}(T_a^tG T_a U)\ge C(U)\) holds at every shortest-word square and is violated at the query. The list prices exact separation for the whole specified family after testing the parameter scale. Each extra offset is a separate trial.

## Recovering genuine words on singular comparisons

In \(K^r,\ K=\mathbb Q(\zeta_{2n})\), take \(T_0=D_0\sigma+C_0\), with \(D_0\in{\rm GL}_r(K)\), \(C_0\) and all \(S_a\) linear over \(K\), and \(\sigma\) a field automorphism acting coordinatewise. Put \(E=K^\sigma\). The kernel of \(T_a\) has ordinary dimension at most \(r[E:\mathbb Q]\). Its solutions satisfy \(\sigma z=D' z\) for one \(K\)-matrix \(D'\), possibly singular. Choose a maximal \(K\)-independent subset of solutions \(v_i\). If \(\sum_i t_i v_i\) is another solution, subtract the two expansions of its image to get \(\sum_i(\sigma t_i-t_i)\sigma v_i=0\). Thus \(t_i\in E\). For example, \(\sigma(\zeta)=\zeta^5\) has \([E:\mathbb Q]=2\) at \(n\ge4\).

For each cheaper singular map in the list, compute \(\ker T_a\cap L\) by rational linear algebra and HNF. Solve SVP there and reprice in \(G\). For a full-shell computation list its tied first words and their root rotations. Now impose the same comparison. If a shortest word violates this cut then \(T_a x=0\), so the kernel solve already found a word attaining the original minimum. Any killed shortest word belongs to the first shell of that section. The uncaptured shortest-word orbits remain represented throughout a sequence of cuts. A general singular map without a paid kernel procedure can be skipped. [Low-dimensional first-shell listing](PARITY_CVP_FOR_AFFORDABLE_AFFINE_HULLS.md)

An input-generated bank can have \(D\) ordinary parameter coordinates. For \(r>1\) construct \(F=K[T]/(T^r-3)\), irreducible by Eisenstein at any prime above the unramified prime 3. Use \(F=K\) for \(r=1\). Identify \(L_K\) with \(F\) by a \(K\)-basis computed from the mark. Take the multiplier order \(A=\{a\in F:aL\subseteq L\}\), obtained by imposing integral entries on the rational multiplication matrix in the given lattice basis. It has full rank since clearing one common denominator sends a full lattice of multipliers into it. With \(S_a z=az\), every nonzero parameter acts invertibly over \(K\). The same holds after composition with any written integral injective \(K\)-linear map. Clearing denominators of the coordinatewise \(\sigma\) gives an integral \(D_0\sigma\). These charts and orders have polynomial bit cost at fixed \(r\), including on nonfree \(L\).

## Testing a sector with finite precision

The oracle can discharge a sector or certify bounds on individual linear readings. Use the finite-volume test below to avoid an assumption of rational extrema for a determinant-constrained region. Fix explicit linear inequalities describing a sector and the side of a proposed reading bound to test. Choose rational \(\epsilon>0\) with \(2D\epsilon\le B\) and polynomial written precision. On the variable \(U\) use the cap \(B'=B+2D\epsilon\), increase \(M\) so \(M^2s_0>\gamma^2B'\), and relax each map comparison to
\[
               \operatorname{tr}(T_a^tG T_a U)\ge C(U)-2D\epsilon .
\]
At queries, check positive semidefiniteness by exact rational arithmetic, the cap, the broadened explicit inequalities, the parameter-scale inequalities and the relaxed map comparisons. The preceding list contains every violated map. Choose rational \(g_\pm\ge\max(1,\|G^{\pm1}\|_{\rm op})\) from absolute row sums. Broaden each explicit upper inequality \(\langle H,U\rangle\le h\) by \(2\epsilon g_-\sum_{ij}|H_{ij}|\), treating a lower inequality by negation.

For any uncaptured physical \(U_x=xx^t\) satisfying the original tests, the coordinate ball of radius \(\epsilon/(4g_+)\) about \(U_x+\epsilon G^{-1}\) survives every returned cut. The coordinates are the independent upper-triangular entries. Throughout the ball \(U_x+\epsilon G^{-1}/2\preceq U\preceq U_x+3\epsilon G^{-1}/2\). This preserves the parameter determinant lower bounds, proves the broadened explicit bounds, and increases \(C(U)\) by at most \(3D\epsilon/2\). Each map's cost can only increase. If this word was killed by a returned singular comparison its kernel was already processed. A rational outer radius for all such balls follows from \(\|U\|_{\rm F}\le B'g_-\) on the positive cap.

Run the rounded central-cut ellipsoid algorithm on a containing ball. Each failed query supplies a separating halfspace through or beyond the query. A central cut also preserves the required balls. After \(O(D^4\log(2R_{\rm out}/R_{\rm in}))\) cuts the remaining ellipsoid has smaller volume than a ball of the stated inner radius. Every original first word in the tested part has then been captured or that part was empty of first words. A query passing all tests leaves that part unresolved. This one-sided conclusion uses just the finite transcript of returned cuts, including adaptively generated kernel comparisons. Rational rounding keeps the query bit lengths polynomial in the dimension and logarithmic radii. Cut normals have polynomial bit length in such a query and the original data. The determinant test uses a saturated subbasis of a bounded-determinant subspace, obtainable with polynomial-size coordinates by bounding its ordinary minors using the smallest eigenvalue of the positive rational query Gram. The entries of listed parameters are bounded from the same positive Gram, the target and the cap. [Ellipsoid volume test](https://www.zib.de/userpage/sagnol/uploads/cvx/chapter5_ellipsoid.pdf) · [Rational implementation](https://www-sop.inria.fr/members/Frederic.Havet/Cours/polyLP.pdf)

At fixed ranks a quasipolynomial number \(2^{O_r(\log^2(2n))}\) of written offset families, trials and calls to the volume procedure costs bounded-error expected quantum \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) for polynomial-height input data and \([E:\mathbb Q]=O_r(\log^2(2n))\). Charge the generation of all choices and amplify the canonical and list routines across all calls. If the surviving parts fit the tensor tubes or the finite-column conditions, the respective readout finishes there. A proof that every input either yields an attaining kernel or has only affordable surviving parts is still missing. [Finite column completion](ORDINARY_COVARIANCES_AT_ONE_SMALL_PRIME.md) · [Limits of common convex cuts](CONTINUOUS_TENSOR_SECTORS_ON_UNITARY_IDEALS.md)
