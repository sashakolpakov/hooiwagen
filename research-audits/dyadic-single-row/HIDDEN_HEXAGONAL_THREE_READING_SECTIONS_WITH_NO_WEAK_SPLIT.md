# Three hidden unary sections with no weak two-line split

Let \(K=\mathbf Q(\zeta_{2n})\) have dyadic degree \(n\), write \(R=O_K\), and put \(q_0(x)=\operatorname{Tr}(x\bar x)/n\). The input is a positive rational ordinary Gram and its integral cyclotomic mark. On the family below three original field lines attain the minimum, and a bounded-error quantum algorithm recovers every first word in \(2^{O_m(\log^2 n)}\operatorname{poly}(\beta)\) bit time for fixed window parameter \(m\) and original bit length \(\beta\). Every integral \(K\)-linear two-line projector has physical cross cosine strictly greater than \(1/2\).

## The three-reading gap

Take a canonical unitary ideal \(J\) in any of the unpinned split-window classes of fixed sufficiently large dyadic parameter \(m\). Take \(n\) in the range of that theorem with \(e=n/m>2\). Write \(\operatorname{av}\) for normalized trace, \(\mu=\min_{0\ne z\in J}q_0(z)\), and \(F=\mathbf Q(\zeta^e)\). In a hidden chart the input is \(J^2\) with
\[
 \begin{aligned}
 \theta&=\zeta+\zeta^{-1},\qquad \delta=1/(100n),\\
 w_1&=1+\delta\theta,\qquad w_2=1-\delta\theta,\qquad
 w_3=1+\delta(2-\theta^2)=1-\delta(\zeta^2+\zeta^{-2}),\\
 q(u,v)&=\operatorname{av}\bigl(w_1|u|^2+w_2|v|^2+w_3|u+v|^2\bigr).
 \end{aligned}
\]
An arbitrary integer basis can be used. All weights lie in \([1-\epsilon,1+\epsilon]\) at all sites for \(\epsilon=2\delta\). Each weight is strictly largest somewhere. For \(n\ge8\) there are sites with \(\theta>1\), with \(\theta<-1\), and with \(|\theta|=2\sin(\pi/n)<1\). Compare \(\theta,-\theta,2-\theta^2\).

Every \(q_0\)-first \(z\) has \(z\bar z\in F\). In the model the firsts are rotations of lower-field words, and every canonical representative is transported by a scalar of absolute square one. Both \(\zeta+\zeta^{-1}\) and \(\zeta^2+\zeta^{-2}\) have trace zero to \(F\), since \(e>2\). Hence each weighted unary energy of \(z\) equals \(\mu\). When all three readings are nonzero the cost is at least \(3(1-\epsilon)\mu>2\mu\). When one vanishes the point lies on one of
\[
      (z,0),\qquad (0,z),\qquad (z,-z).
\]
The \(q_0\) grades on \(J\) are integral and \(\mu\le n\). For \(q_0(z)>\mu\), the cost on any of these three lines is at least \(2(1-\epsilon)(\mu+1)>2\mu\). Thus the first shell consists of the three displayed copies of the complete \(q_0\)-first shell. The squared determinant scale is between \((1-\epsilon)\sqrt3\) and \((1+\epsilon)\sqrt3\) by comparison with the reference matrix of determinant three and \(NJ=1\). The normalized squared minimum is \(\Theta_m(\sqrt{n/\log n})\). On the third line the original energy is exactly \(2q_0\) at every word. [Unpinned-window shell, transport and cost](ACQUIRING_AN_UNPINNED_SPLIT_WINDOW_BY_A_FULL_GENERATOR.md)

## Excluding all integral weak projectors

Put \(H_0=\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\) and denote the physical local matrix by \(H\). The actual endomorphism module in the hidden chart is \(M_2(R)\), since \((J:J)=R\). Write \(Q(T)=n^{-1}\operatorname{Tr}_{\mathbf Q}(T^\dagger T)\) for its squared physical Hilbert–Schmidt norm and \(Q_0\) for the reference norm. The inequalities \((1-\epsilon)H_0\preceq H\preceq(1+\epsilon)H_0\) imply \(Q(T)\ge(1-\epsilon)Q_0(T)/(1+\epsilon)\). For an integral rank-one idempotent \(P\), let \(\rho_v\) be the cosine of its two lines at each complex site. Its squared distance \(Q(P-\mathrm{Id}/2)\) is the site average of \((1+\rho_v^2)/(2(1-\rho_v^2))\). If all cosines were at most \(1/2\), this distance would be at most \(5/6\). [Physical centered-projector formula](OBLIQUE_PROJECTORS_AFTER_HALF_FIELD_PRODUCTS.md)

Write \(P=\sum_{j<n}\zeta^jP_j\) with integer matrices \(P_j\). Their reference contributions are orthogonal because \(H_0\) is rational and constant and the power basis is orthonormal. The matrix trace of \(P\) in \(K\) is one, so \(\operatorname{tr}P_0=1\). For \(P_0=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\),
\[
 Q_0(P_0-\mathrm{Id}/2)
 =\tfrac12-2\det P_0+\tfrac13(2b+d-a-2c)^2 .
\]
Indeed the real squared Frobenius norm of a matrix is its squared trace minus twice its determinant plus the square of its difference of off-diagonal entries. Apply this after similarity by \(H_0^{1/2}\), using \(\det H_0=3\) for the alternating entry. The integer \(2b+d-a-2c\) is odd. When \(\det P_0\le0\) the lower bound is \(5/6\). When \(\det P_0\ge1\) the squared norm is at least \(2|\det(P_0-\mathrm{Id}/2)|\ge3/2\). Each nonzero \(P_j\), \(j>0\), adds at least \(1/3\) since the reference eigenvalues are one and three. A weak projector must be constant, because \((1-\epsilon)(7/6)/(1+\epsilon)>5/6\).

A constant integral rank-one idempotent has determinant zero. Unless its reference squared distance is \(5/6\), the odd numerator above has magnitude at least three, also impossible. Its integral image and kernel in \(\mathbf Z^2\) have primitive generators forming a unimodular basis. At reference distance \(5/6\) their reference cosine is \(1/2\), so their squared norms have product \(3/(1-1/4)=4\). Each is a positive even integer, hence both are two. Up to signs these are exactly the three directions \((1,0),(0,1),(1,-1)\).

For each pair of these lines the absolute physical cosine has the form
\[
        \frac{w_i}{\sqrt{(w_i+w_j)(w_i+w_k)}},
             \qquad \{i,j,k\}=\{1,2,3\}.
\]
It exceeds \(1/2\) at a site where \(w_i\) is strictly largest. This excludes all remaining candidates, including oblique alternatives. Separately, no union of two field lines contains the entire first shell, since it meets three distinct one-dimensional \(K\)-spaces nontrivially.

## Recovering the triple from the bare marked Gram

Compute the integral centralizer of the mark and its physical Hilbert–Schmidt Gram in the original basis. The reference endomorphism lattice has least normalized determinant one in length units. Its full covolume is one by the determinant-one matrix similarity defining \(Q_0\) and the unit covolume of the coefficient cube. Its first ordinary canonical filtration space is \(K\)-linear by the scalar root action. Left and right multiplication by
\[
    S=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
    T=\begin{pmatrix}1&0\\-1&-1\end{pmatrix}
\]
are also integral reference isometries by permutation of the three readings up to signs. The four matrices \(\mathrm{Id},S,T,ST\) span \(M_2(\mathbf Q)\) by their entries. The filtration space is therefore a nonzero two-sided ideal of \(M_2(K)\), hence the whole space. The actual squared minimum normalized determinant is at least \((1-\epsilon)/(1+\epsilon)\).

Each natural pair defines integral projectors onto either member along the other since the two directions form a unimodular binary basis. Its cosine is at most \((1+\epsilon)/(2(1-\epsilon))\le51/100\) for \(n\ge8\). At this cosine the squared centered distance is at most \(12601/14798\). List parameter \(21/20\) guarantees squared radius at least \((20/21)^2(1-\epsilon)/(1+\epsilon)\), which is larger. Apply the arbitrary-target decoder to the actual marked rank-four endomorphism lattice about \(\mathrm{Id}/2\), filter integral rank-one idempotents and keep all their image lines. Its constant-size output includes all three required lines. [Marked list radius and cost](../../PUBLISHED_BOUNDARY.md) · [Earlier orthogonal projector centers](../../PROJECTOR_NORM_RECOVERY.md)

Try all ordered triples of distinct listed lines. On the third line take the actual integral intersection and divide its restricted root metric by two. When integral unimodularity and the marking tests pass, apply canonical transport and the bounded unpinned-window solver of fixed parameter. Its stated budget includes false trials. Keep its returned words as candidates and project each onto each of the other two lines along their direct sum, checking membership before retaining a projection. On the true ordered triple the third line is \((z,-z)\) and its divided metric is exactly \(q_0(z)\). The projections give \((z,0)\) and \((0,-z)\). The unary shell is closed under sign, so this retains all three copies and all ties. Return all distinct nonzero candidates of least verified original grade. Normal forms, field operations, transports and boundedly many trials have fixed exponent on original bit height. The proved coverage here uses the three weight and trace identities of this family. [Canonical transport](DETERMINISTIC_HALF_FIELD_FACTORS.md) · [Other three-line tests in a written binary chart](ACQUIRING_BINARY_FIELD_LINES_FROM_A_ONE_SIDED_METRIC_BOUND.md)
