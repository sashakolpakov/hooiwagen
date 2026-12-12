# Selecting a field direction from repeated rotation coverage

Let \(X^n=-1\), put \(Z=X^k\), \(F=\mathbb Q(Z)\), and \(K=\mathbb Q(X)\), with \(k=[K:F]\) dyadic. In the \(F\)-basis \(1,X,\ldots,X^{k-1}\), multiplication by \(X\) acts by
\[
           J(x_0,\ldots,x_{k-1})=(Zx_{k-1},x_0,\ldots,x_{k-2}).
\]
A native prime at the split root \(\omega\) has row \((1,\omega,\ldots,\omega^{k-1})\) on the \(k\) slots evaluated at \(Z=\omega^k\). All ordinary rotations of a proposed chart give the same native row test up to its known factor \(\omega^j\). A useful second condition arises when one certified shape covers two distinct rotations, or when two different shapes cover the same orbit.

## Reciprocal charts

On a fixed support define \(R(x)_i=x_i^{-1}\) there and zero on the other slots. This defines an involution on projective vectors on that same support, and it works on an unknown support because we use \(R(0)=0\) in each coordinate. Rotations obey
\[
                R(Jx)=V R(x),\qquad
                V(y_0,\ldots,y_{k-1})=(Z^{-1}y_{k-1},y_0,\ldots,y_{k-2}).
\]
The \(F\)-linear operator \(V\) is multiplication by \(X^{-1}\) in the basis \(1,X^{-1},\ldots,X^{-(k-1)}\) of \(K\). Thus for every nonzero \(y\) the \(k\) vectors \(V^j y\) for \(0\le j<k\) are linearly independent over \(F\), including when \(y\) has zero entries.

A reciprocal chart specifies generic projective coordinates \(x_i=b_i/(t-a_i)\) on its written support, up to a common field scalar. The corresponding \(R(x)\) lie in the written \(F\)-plane
\[
                     W=\operatorname{span}_F\left\{(1/b_i)_i,\ (a_i/b_i)_i\right\},
\]
with vectors padded by zeros outside the support. The point at infinity also lies in this plane after reciprocal conversion. For any written probes \(g,h\) of the same support, \(W=\operatorname{span}_F\{R(g),R(h)\}\) is another way to give such a chart. Away from its coordinate zeros the projective points in \(W\) have exactly this reciprocal description, with a possible constant coordinate ratio or repeated pole. The probes need not be native.

Suppose \(x\) and \(J^j x\) for some \(0<j<k\) both occur generically in one written chart. Then \(R(x)\in W\cap V^{-j}W\). If \(k/\gcd(k,j)>2\) and \(W\) has rank two, this intersection has rank at most one. Otherwise \(W\) would be invariant under \(V^j\). The operator \(V^j\) generates a field extension of degree \(k/\gcd(k,j)>2\) over \(F\), so every nonzero invariant subspace has at least that dimension. A nonzero intersection then gives \(R(x)\) up to scalar. Invert its coordinates and intersect its resulting field line with the original lattice. The affine degree restriction and original modulus size play no part in this argument. For two charts \(W_1,W_2\) the criterion is simply \(W_1\ne V^{-j}W_2\). A rank-one intersection is priced directly, including for the half-turn.

Enumerate all \(j\) and all ordered pairs of written charts. The search costs polynomially many exact linear algebra operations per pair and orientation, plus pricing the original lattice restricted to each returned field line. For a written uniform supply of quasipolynomial size and polylogarithmic \(m=[F:\mathbb Q]\), all exact line searches can be done in quasipolynomial time using dimension at most \(m\). To saturate a line compute its rational basis, then its integral intersection with the original lattice and metric. A zero intersection, or an intersection of rank at least two, makes no line proposal at this step; these outcomes can be detected in the same budget. [Pricing field lines](NATIVE_PARAMETRIC_DIRECTION_LIFT.md)

Each reciprocal chart covers at most two generic rotations of any given word, by the linear independence above. When all residues \(b_i\) are nonzero as field elements, exceptional projective limits at finite poles have support equal to one entire pole group. The groups are pairwise disjoint and contribute at most \(k/s\) exceptional rotations, where \(s\) is the number of occupied slots on the word. A chart which aims at many generic orientations of a single word must therefore change shape. Reusing a rotated copy of the same chart gives a coincident aligned plane and contributes no new direction constraint.

## Saturated coverage of a higher-dimensional reciprocal space

Let \(W\) have \(F\)-rank \(d\), and suppose \(d\) distinct rotations of the reciprocal of one original word lie in \(W\). Enumerate a hypothesized position set \(T\subseteq\mathbb Z/k\) of size \(d\) and compute
\[
           U_T=\bigcap_{j\in T} V^{-j}W .
\]
For a correct position set, let \(y=R(x)\) and identify the reciprocal representation with \(K\). The space \(A_T=\operatorname{span}_F\{X^{-j}:j\in T\}\) satisfies \(W=A_Ty\), by independence and equality of dimensions. Hence
\[
 U_T=y E_T,\qquad
 E_T=\{\lambda\in K:\lambda A_T\subseteq A_T\}
     =\operatorname{span}_F\{X^{-r}:T+r=T\}.
\]
For the last identity, multiplying a coefficient vector by any one \(X^{-j}\) sends its monomial support to a cyclic translate, with nonzero wrap scalars. Hence the only allowed coefficient positions of \(\lambda\) are periods of \(T\). The explicit space \(E_T\) is the conductor subfield for the subgroup of periods. Its degree over \(F\) is at most \(d\) and divides both \(d\) and \(k\). In particular an odd \(d\), or any aperiodic \(T\), gives rank one.

For periodic \(T\) with rank \(d'\), pick \(d'\) coordinate pivots on the computed \(U_T\). Enumerate the original physical coordinates at those pivots, within the original coefficient cap and including zero. Apply \(R\) to these named values, then solve the coordinate system in \(U_T\) and apply \(R\) to the result. This preserves a correct original vector and supplies a direct final native membership and energy check. At fixed \(T\) this costs \((1+2\lfloor\sqrt B\rfloor)^{md'}\) trials for a squared coefficient cap \(B\). Together with \(\binom{k}{d}\) orientation choices this is quasipolynomial at polylogarithmic \(m,d,\log(B+2)\). If the rank differs from the period count, it cannot be this saturated branch, so discard that trial. The rank-one case can instead be priced by the true line search, which has polynomial dependence on the written cap length.

## The half-turn of an invariant rational chart

For a general nonconstant chart \(\nu:\mathbb P^1_F\to\mathbb P_F(K)\) with a projective inverse from a Möbius coordinate ratio, rotations that preserve its image curve act on its normalization by \(\operatorname{PGL}_2(F)\). They act faithfully. A nonidentity projective rotation has no fixed point on \(\mathbb P_F(K)(F)\), because \(X^j u=c u\) for \(u\ne0,\ c\in F\) would imply \(X^j\in F\). In particular the induced parameter action has no \(F\)-rational fixed point.

Assume \(m\ge2\). For an element of dyadic order \(e\ge4\) in \(\operatorname{PGL}_2(F)\), the squared trace divided by the determinant of a representative matrix is \(2+\xi+\xi^{-1}\) for a primitive \(e\)-th root \(\xi\). Thus \(\xi+\xi^{-1}\in F\). This forces \(e\le2m\). Indeed when \(e>2m\) the automorphism with exponent \(1+2m\) fixes \(F\) but moves \(\xi+\xi^{-1}\), because \(1+2m\not\equiv\pm1\bmod e\). If \(e\le2m\), then \(\xi\in F\), and the eigenvalue ratio \(\xi\ne-1\) together with the trace shows that both eigenvalues belong to \(F\). Its two rational eigenlines contradict the absence of rational fixed points. The only possible nontrivial stabilizer is therefore the half-turn \(J^{k/2}\).

When the half-turn preserves the chart, compute its Möbius action by composing \(\nu\), the rotation, and the written inverse. Its matrix has trace zero and square \(a I\). A parameter fixed over \(F(\sqrt a)\) gives a \(J^{k/2}\)-eigenline there. Since \((J^{k/2})^2=Z\) and \(Z\) is nonsquare in \(F\), the field \(F(\sqrt a)\) equals \(E=F(\sqrt Z)\). A linear change of coordinates over \(F\) therefore puts the parameter action in the form \(t\mapsto Z/t\). In the \(E\)-basis \(1,X,\ldots,X^{k/2-1}\) of \(K\), the two \(F\)-coordinates in each half-turn pair become one at \(x_i+\sqrt Z x_{i+k/2}\), using \(\sqrt Z=X^{k/2}\). There \(J^{k/2}\) acts by a scalar. The new \(E\)-projective ratios consequently belong to the fixed rational function field \(E(s)\), with \(s=t+Z/t\). Compute the compressed ratio functions by exact rational function arithmetic. If a written homogeneous representative starts in degree \(D\), the compressed map after cancellation has degree at most \(\lfloor D/2\rfloor\), since pullback along \(t\mapsto s\), of degree two, doubles the degree of a nonconstant projective map. A constant compressed map gives a direct \(E\)-line cut. The compressed profile includes all of the original chart's words. It may admit additional parameters, whose native membership and energy are checked in the original lattice.

## Exact replay

At \(n=8,p=881,\omega=767\) use two full-support foreign words of energies six and eighteen to specify one Gaussian reciprocal plane. These probes were obtained by inspecting this previously studied fixture. The replay receives the written probes and cap seven, with no minimizing direction or covering pair of rotations supplied. Both original probe lines miss the native ball through seven. Intersecting the plane with each of its three nontrivial rotations gives ranks one, zero and one. The two rank-one trials use 42 Gaussian pivot trials and eight completion tuples, recovering eight of the sixteen original shortest words at energy seven. An independent enumeration of 12,369 coefficient vectors confirms the minimum and the detected rotations. This establishes exact acquisition from a repeated reciprocal shape, while a uniform supplier of such shapes remains open. [Exact replay](../code/experiments/reciprocal_rotation_intersection.py)
