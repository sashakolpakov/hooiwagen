# Acquiring unreported field readings from one original dual ball

Let $L$ have fixed rank $r$ over the dyadic cyclotomic ring of degree $n$, with positive rational Gram $G$, squared norm $q$, and integral isometric mark $J$. Put $d=nr$, $K=\mathbb Q[J]$, and take a standard conductor subfield $E$ of degree $f$ with $m=n/f$. For $f\ge2$, $J^m$ generates the lower field and $(1,J,\ldots,J^{m-1})$ is a relative power basis. Include $E=\mathbb Q$, with $m=n$ and $J^m=-I$. Metric transposes can be expressed in orthonormal real coordinates in the proof. In rational integral coordinates covectors are rows, their dual metric is $G^{-1}$, and the field acts by precomposition. Write $L^\vee=\operatorname{Hom}_{\mathbb Z}(L,\mathbb Z)$ in those coordinates.

Consider the following existence condition at a rational $T>0$. One may choose arbitrary $E$-linear maps of field rank one on the rational space of $L$, each to an $E$-line. Its attained additive image is a full rank-$f$ lattice. Choose a squared Euclidean form on each image space, normalized so that every nonzero attained label has squared cost at least one. Let $Q_e$ be its pullback to the source. Allow any finite probability distribution on full bases of $rm$ independent $E$-rows, with their maps and forms. Its mean satisfies
\[
                     \mathbb E_{\mathcal B}\ \sum_{e\in\mathcal B}Q_e
                         \ \preceq\ T G.                              \tag{1}
\]
Forms need not originally be invariant on the output. Neither the maps nor the bases and probabilities in (1) are input to the algorithm. This includes suitably normalized full bases in [the integral difference search](SHORTEST_WORDS_FROM_BASES_OF_INTEGRAL_DIFFERENCE_MAPS.md); no assumption of a unimodular row onto the integer ring is needed.

For any rational $0<\epsilon\le1/4$ obtain a complete original dual ball through squared radius
\[
                    R=r(1+1/\epsilon)f^2 T .                          \tag{2}
\]
This call is charged. For each $K$-independent $r$-tuple of words from the returned ball, form the $E$-line of each covector by the dual field action. Keep also its $m$ rotations. These $rm$ lines span the dual in direct sum over $E$. If (1) holds, this menu contains sufficient directions for every original rational center and cap. A direct reader pays a scalar-score budget $(1+\epsilon)f^2TB$. A second reader recovers target metrics on the acquired lines with a block-score budget $(1+2\epsilon)TB$. Both include all original words in the ball, including exact ties. The tuple which covers one word can differ from the tuple covering another word.

## Pullback and rank selection

Work in physical orthonormal coordinates, so that $G$ is the identity. Test by an arbitrary positive semidefinite matrix of trace one. Average it over conjugation by powers of $J$ to obtain $X$, again of trace one. Put $X'=(X+\epsilon I/d)/(1+\epsilon)$. By (1) some full $E$-basis has sum of the individual costs $\operatorname{tr}(X'Q_e)$ at most $T$. Regard the $E$-dual lines as contained in the $K$-dual under the field action on rational covectors. In concrete terms a row has the ordinary $f$-dimensional annihilator of its kernel as its dual line, and any nonzero rational vector in that annihilator generates it over $E$.

Sort this basis by increasing cost and greedily take the first $r$ rows independent over $K$. The $j$-th choice has position at most $m(j-1)+1$, since a $K$-subspace of rank $j-1$ contains at most $m(j-1)$ independent $E$-lines of the original basis. Its cost is thus at most the first cost in the $j$-th consecutive block of $m$ sorted entries. It follows that
\[
                          \sum_{j=1}^r\operatorname{tr}(X'Q_{e_j})\le T/m.     \tag{3}
\]

In orthonormal coordinates on the $e$-th target write the map as $D$, its image lattice as $\Gamma=DL$ and $Q_e=D^tD$. Put $A=DX'D^t>0$. The dual lattice $\Gamma^\#$ has a nonzero vector $v$ satisfying
\[
        v^tAv\le \gamma_f\,\frac{(\det A)^{1/f}}{g(\Gamma)}
              \le\frac{\gamma_f^2}{f}\operatorname{tr}(X'Q_e),
        \qquad g(\Gamma)=\operatorname{covol}(\Gamma)^{2/f}.
\]
Indeed $\mu(\Gamma)\ge1$ implies $g(\Gamma)\ge1/\gamma_f$ by the Hermite bound. Use $\gamma_f\le f$, which follows by packing cubes inside the open half-minimum balls. The covector $u=D^tv$ is nonzero and integer-valued on $L$. Its $E$-line is precisely the ordinary annihilator of $\ker D$. The construction is existential even if a hypothetical normalized form is real: the dual vector is a linear functional on its attained lattice and its pullback is a rational original row. Applying the bound to (3) yields
\[
          n\sum_{j=1}^r u_j^tX'u_j\le f^2T,\qquad
          \sum_{j=1}^r\|u_j\|_*^2\le r(1+1/\epsilon) f^2T .
\]
All chosen rows occur in (2). There is no dependence on the height of a hypothetical change of chart. The $n$ rotations of each $u_j$, across the $r$ rows, form a rational basis.

For a particular residual $z=x-t\ne0$ choose the starting covariance $zz^t/q(z)$. By the rotation average and this bound a tuple in the list satisfies
\[
       \sum_{j=1}^r\sum_{i<n}|u_j(J^i z)|^2
                           \le(1+\epsilon)f^2 Tq(z).                   \tag{4}
\]
The zero residual satisfies the same inequality for every tuple. For each tuple round its rotated readings of $t$ to the nearest integers coordinatewise. If $q(z)\le B$ and its tuple meets (4), the squared integer displacement of the true readings from the rounded point is at most $4(1+\epsilon)f^2 TB$ by the triangle inequality. The $\ell_1$ norm of an integer displacement is at most its squared norm. Enumerate displacements through the integer budget as signed sequences of single-coordinate steps and deduplicate. Invert the full row matrix, check original lattice membership and the exact cap in $G$. This uses at most $(2d+1)^{O(1+f^2TB)}\operatorname{poly}(\beta)$ per tuple, where $\beta$ includes the original written data and the rational parameters. It obtains the full original list under (1) and complete dual coverage. It needs no identification of the unreported source maps. One can separately verify a common matrix certificate as follows.

## Common forms on the recovered block labels

For an acquired $E$-row line choose $P:L\to\mathbb Z^f$ onto with that kernel, by saturating its rational equations and computing the attained image basis by normal forms. Then $PJ^m=SP$ for an integral invertible matrix $S$ of finite order dividing $2f$. For any original row on this line, its shape is a form $H$ in these coordinates with $H[a]\ge1$ for $0\ne a\in\mathbb Z^f$. Average it over $S$ to obtain an invariant form. This leaves $\operatorname{tr}(X'P^tHP)$ unchanged, since $X'$ commutes with the mark, and preserves every integer lower bound. Hence, for the tuple selected at any $X$, invariant shapes exist such that its sum of rotated shapes
\[
       W=\sum_{j=1}^r\sum_{i<m} (P_jJ^i)^t H_j(P_jJ^i)
\]
satisfies $\operatorname{tr}(XW)\le(1+\epsilon)T$ in orthonormal coordinates. The estimate uses (3) for the original normalized maps, before any Hermite loss on the scalar rows. The sum $W$ commutes with the mark. The same trace inequality therefore holds for the unaveraged test covariance. Each selected shape also satisfies $P_j^t H_jP_j\preceq M G$ with $M=rf(1+1/\epsilon)T$ by $X'\succeq\epsilon I/[d(1+\epsilon)]$. The bound survives lower-unit averaging. Thus the chosen shapes lie in compact sets: $0\preceq H_j\preceq M(P_jG^{-1}P_j^t)^{-1}$, with the closed integer lower bounds. Every member is positive definite. A singular member violates the lower bounds by applying the Hermite bound to $H_j+\delta I$ and taking $\delta$ to zero.

Take the union of the possible $W$ over the finite tuple list and these compact shape sets; discard empty sets. Its convex hull is compact. If it missed $\{W:W\preceq(1+\epsilon)TG\}$, strict separation would give a nonzero positive semidefinite separating matrix (the second set contains every negative-semidefinite recession direction). Normalize its trace in physical coordinates and apply the preceding construction to contradict separation. A finite convex mixture of these tuples and shapes consequently gives a common bound for all targets. For several appearances of the same tuple take its conditional mean shapes. At threshold $(1+\epsilon)T$, use relative processor slack $\epsilon/(1+\epsilon)$ to obtain a rational certificate at $(1+2\epsilon)T$ from the [finite block-shape processor](COMPATIBLE_BLOCK_SHAPES_AND_COMPLETE_AFFINE_LABEL_READOUT.md). Its validity after the rational tests is unconditional. A missing dual word can cause a missed certificate when the preliminary dual list is incomplete, but an accepted certificate still proves complete coverage. With a complete list, failure of that slack processor excludes (1) at $T$.

For an accepted certificate let $h=(1+2\epsilon)TB$. Each protected residual has a tuple with total squared block-label cost at most $h$. Per-coordinate rank-$f$ closest-vector calls at the actual center provide baseline labels. Any changed coordinate costs at least $1/4$, and the sum of the recovered shapes’ squared norms of the integer displacements from the baselines is at most $4h$. The processor enumerates the exceptional coordinates and their attained small displacements in
\[
             (2+rm)^{O(1+h)}\,2^{O(f(1+h))}\operatorname{poly}(\beta)
\]
per tuple. All labels invert exactly and all candidates are filtered in the original metric. In homogeneous SVP one may instead drop at most $\lfloor h\rfloor$ nonzero blocks and solve the rank-$f\lfloor h\rfloor$ or smaller original sections. The fixed-rank basis condition and full-rank pullbacks distinguish this from guessing a rank-one output for an arbitrary nonlinear tag.

The total acquisition also charges the complete ball (2), enumeration of at most $|\mathcal L|^r$ tuples from its list $\mathcal L$, and the polynomial-bit cost of their joint certificate with rank-$f$ SVP separation. The existing [fixed-rank affine-ball theorem](COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md) supplies (2) in bounded-error quantum $2^{O_{r,C}(\log^2(2n))}\operatorname{poly}_r(\beta)$ time if $R\le C s_1(L^\vee)$ for fixed $C$, where $s_1$ is the least canonical squared slope in the actual dual metric. Amplification and exact filtering of all returned duals are included on that branch. Unknown false inputs can be stopped at a preset acquisition budget and reported as unverified. A rank-zero original residual or an empty affine ball is handled by the exact readout.

The [hidden cube-envelope corollary](HIDDEN_ORDINARY_CUBE_ENVELOPES_AND_LOGARITHMIC_AFFINE_BALLS.md) gives an input class for which the dual call and the existence condition are both automatic, even when the envelope does not respect the mark. A general fixed-rank lattice need not have either property at its original minimum. For example the [branch volume inequality](RESIDUE_BRANCHES_AND_THE_SPECTRAL_BUDGET_OF_NORMALIZED_AFFINE_DIFFERENCES.md) prices any uniform full-ball bound of the form (1). These conclusions concern the original objective and include the cost of acquiring the directions as well as using them.
