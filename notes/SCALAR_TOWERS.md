The Butson comparison uses the actual construction now located in
[https://github.com/sashakolpakov/butson_towers/blob/main/search/docs/SCALAR_REDUCTION.md](https://github.com/sashakolpakov/butson_towers/blob/main/search/docs/SCALAR_REDUCTION.md)
and its trace-form proofs in
[TraceTowers.lean](https://github.com/sashakolpakov/butson_towers/blob/main/formal/ButsonTowers/TraceTowers.lean).

For \(K/F\) and a basis \(\beta\), the relevant invariant is

\[
G_{ab}=\operatorname{Tr}_{K/F}(\overline{\beta_a}\beta_b),\qquad
\rho(\overline z)=G^{-1}\rho(z)^*G.
\]

For a lattice, exact scalar restriction must transport both the energy and the
integral point set. A lattice bijection \(f\) satisfying

\[
f(0)=0,\qquad E'(f(x))=E(x)
\]

gives

\[
x\in\operatorname{SVP}(L)\iff f(x)\in\operatorname{SVP}(f(L)).
\]

This statement is proved in
[ScalarTransport.shortest_transport](../formalization/ScalarTransport.lean).
For a quadratic cyclotomic edge, restriction changes

\[
(n,r)\longmapsto(n/2,2r),\qquad nr\longmapsto nr.
\]

The opposite direction admits an unconditional, exact SVP-preserving construction.
Given an integral Gram input \((G,J)\), with \(J^n=-I\) and
\(J^{\mathsf T}GJ=G\), put

\[
\widetilde L=L\oplus L,\qquad
\widetilde G=\begin{pmatrix}G&0\\0&G\end{pmatrix},\qquad
T=\begin{pmatrix}0&J\\I&0\end{pmatrix}.
\]

Then

\[
T(x,y)=(Jy,x),\quad
T^2=\operatorname{diag}(J,J),\quad
T^{2n}=-I,\quad
T^{\mathsf T}\widetilde G T=\widetilde G.
\]

Thus \(\widetilde L\) has an action of \(R_{k+1}\) at the **same** ring rank \(r\).
Its rational dimension doubles:

\[
(n,r)\longmapsto(2n,r),\qquad nr\longmapsto2nr.
\]

The normalized trace-extension metric gives

\[
\widetilde E(x,y)=E(x)+E(y),\qquad
\lambda_1(\widetilde L)^2=\lambda_1(L)^2.
\]

Every shortest lifted vector has exactly one nonzero component, and that component
is shortest in \(L\). The action, cyclotomic relation, metric identity, forward
shortest-vector map, and recovery theorem are checked in
[ScalarLift.lean](../formalization/ScalarLift.lean). These are generic energy-space theorems;
the explicit matrix reindexing into `IntegralCyclotomicLattice (k+1) r` is not
constructed as a Lean definition yet.

One can instead keep the original point set and halve its ring rank **if** an
additional integral isometry \(T\) on \(L\) satisfying \(T^2=J\) is available.
That parameter change is

\[
(n,r)\longmapsto(2n,r/2).
\]

It requires \(2\mid r\). The extra integral isometry is additional structure;
neither restriction of scalars nor a quantum basis change proves its existence.

At an embedding \(\sigma:F\to\mathbb C\), let \(z^2=\sigma(\eta)\), \(|z|=1\).
The normalized two-sector block is

\[
U_z=\frac1{\sqrt2}
\begin{pmatrix}1&z\\1&-z\end{pmatrix},\qquad
U_z^*U_z=I,
\]

\[
U_z\begin{pmatrix}0&z^2\\1&0\end{pmatrix}U_z^{-1}
=\begin{pmatrix}z&0\\0&-z\end{pmatrix}.
\]

This is the algebraic block to compile into a quantum Fourier/Hadamard operation.
The unnormalized intertwining identity is checked in
[ScalarTransport.quadratic_diagonalization](../formalization/ScalarTransport.lean).
No quantum circuit synthesis or state-preparation complexity is claimed by that
algebraic proof.

For the SVP application, the inverse conditions are indispensable:

\[
u=(a+zb)/\sqrt2,\quad v=(a-zb)/\sqrt2,
\qquad a=(u+v)/\sqrt2,\quad b=(u-v)/(\sqrt2 z).
\]

The two sectors need not be independent integral lattices. Even the rational
Hadamard example retains a nontrivial integral image:

\[
H_2(a,b)=(a+b,a-b),\quad
\|H_2(a,b)\|^2=2(a^2+b^2),
\]

\[
H_2\mathbb Z^2=\{(u,v)\in\mathbb Z^2:u\equiv v\pmod2\}.
\]

Both the energy identity and the exact image are checked in
[ScalarTransport.lean](../formalization/ScalarTransport.lean).

The useful existence direction is therefore to combine an exact scalar tower,
its metric, and a coherent treatment of its integral compatibility constraints.
The doubled scalar lift above is already exact. A quasipolynomial advantage from
sector optimization or lifting remains an unproved algorithmic step.

There is now an explicit [quantum phase-state lift](PHASE_TOWER.md) compatible
with that doubled lattice. Coarse measurement of the modular difference retains
two coherent diagonals for every outcome. A known dual-label update makes every
outcome a valid next-conductor sample. The operation uses two inputs per output,
with no postselection: \(k\) levels use exactly \(2^k\) input copies. The required
initial hidden-optimum phase samples are not supplied by the construction, so
this does not establish the full SVP runtime.

The next operator calculation is recorded in
[QUANTUM_ROUTE.md](QUANTUM_ROUTE.md): scalar-sector compression removes
orientation but composes by orbit convolution. Both the general identity and
an exact finite counterexample to the ordinary translation law are checked in Lean.

An arithmetic shortcut within the primitive branch is also ruled out:
[DYADIC_COUNTEREXAMPLE.md](DYADIC_COUNTEREXAMPLE.md) constructs an integral
rank-one \(\mathbb Z[\zeta_{32}]\)-lattice with minimum ten, while every
\((1+\zeta_{32})^ju\), \(u\) a global unit, has energy at least twelve.
Both minima are proved in Lean. Exact scalar descent must retain local
primitive elements that are not global units.
