An integral isometry inducing the conductor involution can now be detected
at rank one. At degree at least four its fixed child necessarily attains
the original minimum. Nonintegral rational involutions still require a
selection argument. [Exact conductor fold and total bound](CONDUCTOR_FOLD.md)

There is an exact scalar-descent operation using a rational semilinear
involution. Constructing its eigensublattice does not double module rank.
The open problem is selecting a quasipolynomial-size computable family
of involutions that hits a shortest vector. The construction below does
not solve that selection problem or prove the full exact-SVP objective.

Let \(K=\mathbb Q(\zeta_{2n})\), \(K'=\mathbb Q(\zeta_{2n}^2)\),
\(R=\mathbb Z[\zeta_{2n}]\), and let
\(\sigma(\zeta)=-\zeta\). Write a rank-one input as a fractional
ideal \(I\) with metric \(q(x)=\operatorname{Tr}(\alpha x\bar x)/n\).
For \(u\in K^\times\) with \(u\sigma(u)=1\), set

\[
\tau(x)=u\sigma(x),\qquad
M_\pm=I\cap\ker(\tau\mp1).
\]

Then \(\tau^2=1\), \(\tau J=-J\tau\), and \(M_\pm\) are
saturated rank-one \(R'\)-submodules of \(I\). Exact rational linear
algebra and integer kernels construct their integral bases with
polynomial bit complexity in the original input and the description of
\(u\). Since \(J M_+=M_-\), these modules are isometric. If either
contains an original shortest vector, then both do and

\[
\boxed{\lambda_1(M_+)=\lambda_1(M_-)=\lambda_1(I).}
\]

Thus a known suitable \(\tau\) gives a genuine degree-halving,
rank-preserving recursive input. No Gaussian state or norm-prescribed
generator is needed at this construction step. Existence of
\(\tau_v=(v/\sigma v)\sigma\) for an unknown shortest \(v\)
is not an algorithm for finding it.

The involution need not preserve \(I\). For
\(A=(v)I^{-1}\) and \(D=A+\sigma A\), direct ideal arithmetic gives

\[
I\cap\tau_v I=(v)D^{-1},\qquad
[I:I\cap\tau_v I]=\operatorname N(AD^{-1})
\le\operatorname N(A)
\le\left(q(v)^n/\det G\right)^{1/2}.
\]

If \(v\notin\pi I\), then \(A\), hence \(D\), is coprime to the
unique prime above two. The \(\sigma\)-stable ideal \(D\) therefore
descends to an ideal \(D'\) of \(R'\): all primes away from two are
unramified in this quadratic extension, and their valuations descend.
Consequently

\[
I\cap\tau_vI=vD'^{-1}R
 =vD'^{-1}\oplus\zeta vD'^{-1}
 =M_+\oplus M_-.
\]

There is no additional two-primary gluing in this primitive case. The
odd overlap index can be numerically exponential; that does not prevent
polynomial bit complexity for constructing the intersection and eigenmodules.
It provides no bound on the number of candidate involutions to search.

Orthogonality requires a separate metric condition. Namely \(\tau\)
is an isometry exactly when
\(\alpha u\bar u=\sigma\alpha\). For \(\tau_v\), this is
equivalent to \(\alpha v\bar v\in K'\). Without that condition
the two eigenspaces need not be orthogonal in the original metric.
On \(I\cap\tau I\), the integral form
\(q'=q+q\circ\tau\) is \(\tau\)-invariant; if a shortest vector is
fixed then its \(q'\)-energy is twice the original minimum, and no
vector is promoted below that value. This symmetrization still does not
find the required involution.

There is an exact obstruction to insisting that the involution preserve
the original nonfree lattice. Such preservation would imply
\(u\sigma I=I\), hence \(\sigma[I]=[I]\) in the ideal class group.
For the verified degree-32 input

\[
I=\mathfrak p_{94}/\mathfrak p_{154},\qquad
\mathfrak p_a=(193,\zeta-a),\qquad \operatorname{ord}[I]=17,
\]

one has \(I\sigma I=fR\), with \(\eta=\zeta^2\) and

\[
193f=17+58\eta+73\eta^2+22\eta^3+41\eta^4+15\eta^5
-51\eta^6+19\eta^7-26\eta^8-66\eta^9+70\eta^{10}
-45\eta^{11}-40\eta^{12}-57\eta^{13}+78\eta^{14}+5\eta^{15}.
\]

Hence \(\sigma[I]=[I]^{-1}\ne[I]\): no lattice-preserving
\(\sigma\)-semilinear map exists, irrespective of the metric.
This excludes that symmetry-based constructor, not lower-field covers
by arbitrary submodules.

For one previously recovered minimum-three vector, the rational
\(\tau_v\) is additionally an isometry. In the original integral
basis its denominator is \(31\). The matrix \(31\tau_v\) has rank
four modulo \(31\), giving overlap index \(31^4=923521\).
Two integer eigenbases of rank 16 have concatenated determinant
\(31^4\), proving that their sum is exactly the overlap. Both contain
minimum-three vectors, related by \(J\).

The [replay](../code/experiments/semilinear_descent.py),
[data](../code/experiments/semilinear_descent_data.json), and
[report](../code/experiments/semilinear_descent.json) use exact rational and
modular arithmetic. The principal identity is verified by root/Hensel
containment and equal norms, without assuming a class-group computation.
The class order and base minimum reference the existing exact certificates.
The supplied short vector is used only for this research verification.
These statements are mathematical/exact-arithmetic results, not new
Lean theorems, and no uniform involution-family bound is asserted.

The [input-known pilot and all-unit boundary](ALL_UNIT_LINE_BOUNDARY.md)
now sharpen the scope. The standard involution \(\sigma\) itself
exposes the minimum-three base vector \(-1+\eta-\eta^4\), and
also a minimum of the earlier energy-31 metric. However the certified
energy-19 metric has no minimum in \(uK'\) for **any** ring unit
\(u\). Its minimum can instead be exposed by a rational involution
of overlap index \(31^2\). This rules out solving family selection
merely by adding more unit-preconditioned coordinate lines.
