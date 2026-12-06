The random displacement in [GEOMETRIC_ISOLATION.md](GEOMETRIC_ISOLATION.md)
can use a uniform ball instead of a Gaussian. The geometric isolation
probability then follows from translations and volume scaling, with
no Gaussian integration. The temperature and moment-recovery argument
are unchanged. Efficient normalized-moment evaluation remains unproved.

Let \(S\subset V\) be a nonempty finite set in a real Euclidean space
of dimension \(D\ge1\), and suppose

\[
\|v\|=R>0\quad(v\in S),\qquad
\|v-w\|^2\ge b>0\quad(v\ne w\in S).
\tag{1}
\]

For each \(v\), let its closed winning cell inside the unit ball be

\[
A_v=\{g:\|g\|\le1,\quad
             \langle g,v-w\rangle\ge0\ (w\in S)\}.
\]

These cells cover the unit ball. Ties are allowed. For
\(\varepsilon>0\), translate each cell by
\(\varepsilon v/R\), writing \(T_v=A_v+\varepsilon v/R\).
For \(g\in T_v\) and \(w\ne v\), equal radii give

\[
\langle g,v-w\rangle
\ge\frac{\varepsilon}{R}\langle v,v-w\rangle
=\frac{\varepsilon}{2R}\|v-w\|^2
\ge\frac{\varepsilon b}{2R}>0.
\tag{2}
\]

Thus the translated cells are pairwise disjoint, each has the volume
of its original cell, and each lies inside \(\overline B(0,1+\varepsilon)\).
Writing \(\mathcal G\) for the points having a winner with margin
at least \(\varepsilon b/(2R)\), we obtain

\[
\begin{aligned}
\operatorname{vol}(\mathcal G\cap\overline B(0,1+\varepsilon))
&\ge\sum_{v\in S}\operatorname{vol}(T_v)\\
&=\sum_{v\in S}\operatorname{vol}(A_v)
\ge\operatorname{vol}(\overline B(0,1)).
\end{aligned}
\tag{3}
\]

No disjointness of the original cells, and no measure-zero argument
about ties, is needed for the last inequality. Consequently

\[
\Pr_{g\sim U(\overline B(0,1+\varepsilon))}
  [g\in\mathcal G]\ge(1+\varepsilon)^{-D}.
\]

If \(D\varepsilon\le1/4\), Bernoulli applied to
\(1-\varepsilon/(1+\varepsilon)\) gives the exact bound

\[
(1+\varepsilon)^{-D}
\ge1-\frac{D\varepsilon}{1+\varepsilon}\ge\frac34.
\tag{4}
\]

In particular choose \(\varepsilon=1/(4D)\). This sampling law is
explicit and does not use \(S\), its winning cells, or a winning point.

**Primitive application.** Let \(S\) be the original minimum set of
\(C=\delta+(1-J)L\) under the kernel promise. Take \(R=\sqrt m\)
and \(b=B\). Then (2) is at least \(\sqrt B/(8D)\). Round the sampled
point to physical error at most \(1/(256D)\). It then has norm at
most two, and on the good event its winning margin is still at least
\(\sqrt B/(16D)\). A finite-precision implementation can have
coupling failure below \(1/100\), leaving success probability above
one half.

Use the rational displacement

\[
t=\frac{\widehat g}{128\lceil\sqrt B\rceil}.
\tag{5}
\]

Its norm is at most \(1/(64\sqrt B)\). The selected original minimum
is unique for the displaced energy, with gap at least
\(1/(2048D)\), hence also at least \(1/(4096D)\). Original
nonminima remain at least one energy unit above it by the same
radial-gap argument as before. Therefore inverse temperature
\(2^{16}D^2\), the first-moment accuracy, and the published unique
decoder from [GEOMETRIC_ISOLATION.md](GEOMETRIC_ISOLATION.md) all apply.
Affine energy-grid normalization applies as well.

To sample the ball, generate a standard continuous normal direction,
normalize it, and independently choose radius
\((1+\varepsilon)U^{1/D}\). The exact rational LDL construction
transports this into an arbitrary input metric. Discarding an event
where the normal vector has very small norm, and using a dyadic
approximation to \(U\) with \(O(D\log D)\) bits, gives the stated
coupling accuracy with polynomial bit cost. This is ordinary continuous
randomness for choosing a query target; it does not prepare the
discrete Gaussian on the lattice coset.

The Haar-measure statement (3), its measurability and disjointness
arguments, and the volume fraction (4) are formalized separately in
`research_sources/BallIsolation.lean` using the complete pinned
Lean 4.34.1 setup. No efficient quantum moment oracle is asserted.
Replay with `python3 research_sources/check_ball_isolation.py`; the
thirteen named statements and axiom dependencies are recorded in
`research_sources/ball_isolation_audit.json`.
