There is an exact preservation theorem for the primitive decoder under
the scalar lift. It describes all bounded-energy points and its effect
on sampling; it supplies no improvement in decoding cost by itself.

Let \(n\ge2\) be a power of two, let \(L\) carry an isometric
\(R=\mathbb Z[\zeta_{2n}]\)-action \(J\), and put

\[
\Pi=1-J,\qquad
\lambda=\min_{0\ne x\in L}q(x),\qquad
\mu=\min_{0\ne x\in\Pi L}q(x).
\]

These are squared lengths. One always has

\[
\mu\le2\lambda.
\tag{1}
\]

If a shortest vector already lies in \(\Pi L\), this follows immediately.
Otherwise \(v-Jv\) and \(v+Jv\) are nonzero points of \(\Pi L\): the
quotient has characteristic two and \(J\) acts trivially on it. Their
energies sum to \(4q(v)\), so one has energy at most \(2\lambda\).
The nonzero assertion uses the absence of the eigenvalues \(1,-1\).

For \(d=2^a\), use the iterated rank-preserving scalar lift

\[
\widetilde L=L^d,\qquad
T(x_0,\ldots,x_{d-1})=(Jx_{d-1},x_0,\ldots,x_{d-2}),\qquad
\widetilde q(x)=\sum_iq(x_i).
\]

It has degree \(dn\), unchanged ring rank, and
\(T^d=\operatorname{diag}(J,\ldots,J)\). Direct elimination gives

\[
(1-T)\widetilde L
=\{(x_i):\ \sum_i x_i\in\Pi L\}.
\tag{2}
\]

For the reverse inclusion, set
\(b=\Pi^{-1}\sum_i x_i\in L\),
\(y_0=b-\sum_{i\ge1}x_i\), and
\(y_i=y_0+\sum_{1\le j\le i}x_j\).
Then \(y_{d-1}=b\) and \((1-T)y=x\). Thus summing coordinates identifies
both residue quotients with \(L/\Pi L\), including when the module is
nonfree.

The shortest nonzero point of the lifted kernel has energy exactly
\(\mu\). Indeed a kernel point supported on one component comes from
\(\Pi L\) and has energy at least \(\mu\); a point with at least two
nonzero components has energy at least \(2\lambda\ge\mu\) by (1).
Embedding a shortest point of \(\Pi L\) in one component attains equality.

Now assume the decoder threshold \(B<\mu\). For every nonzero residue
\(\delta\), (1)--(2) give the full identity

\[
\boxed{
\begin{aligned}
&\{x\in L^d:\ \sum_i x_i\equiv\delta\pmod{\Pi L},\quad
                         \widetilde q(x)\le B\}\\
&\quad=\coprod_{i=0}^{d-1}
 \{(0,\ldots,0,v,0,\ldots,0):\quad
             v\equiv\delta\pmod{\Pi L},\ q(v)\le B\}.
\end{aligned}}
\tag{3}
\]

Two nonzero components would already have energy at least \(\mu>B\).
Therefore the original and lifted instances have exactly the same yes/no
answer at every promised threshold, and a lifted output is recovered by
reading its unique nonzero component. The primitive minimum, whenever
below \(\mu\), is unchanged. The kernel minimum and its gap are unchanged
as well.

For quantum states, let \(\psi_\delta\) be the normalized superposition of
the original points in (3), with any fixed amplitudes depending only on
their energies. The corresponding lifted state, after reversibly extracting
the nonzero component and its address, is exactly

\[
\frac1{\sqrt d}\sum_{i<d}|i\rangle\otimes|\psi_\delta\rangle.
\tag{4}
\]

Preparing (4) is polynomially equivalent to preparing
\(\psi_\delta\), when \(d\) is polynomial in the input length. Tracing
out the address recovers the original state with no loss. This is a state
identity; neither state is assumed available.

There is also a direct check on ordinary product Gibbs proposals. Put

\[
Z_\delta(t)=\sum_{v\equiv\delta\ (\Pi L)}t^{q(v)},\qquad0<t<1,
\qquad
W_\delta(t)=\sum_{\substack{v\equiv\delta\ (\Pi L)\\q(v)\le B}}t^{q(v)}.
\]

The lifted residue partition function is the \(d\)-fold convolution
\(\widetilde Z_\delta=(Z^{*d})_\delta\) on \(\mathbb F_2^r\).
By (3), \(\widetilde W_\delta=dW_\delta\), while the disjoint
one-component embeddings of every point in the original nonzero residue
give \(\widetilde Z_\delta\ge dZ_\delta\). Hence

\[
\frac{\widetilde W_\delta}{\widetilde Z_\delta}
\le\frac{W_\delta}{Z_\delta}.
\tag{5}
\]

Thus conditioning an ordinary product Gibbs proposal on the primitive
residue does not improve its bounded-energy success probability by scalar
lifting. A productive quantum use of the tower must add an operation
beyond this product proposal, or construct the original bounded decoder
directly. Equations (1)--(5) are mathematical proofs, not new Lean claims.
