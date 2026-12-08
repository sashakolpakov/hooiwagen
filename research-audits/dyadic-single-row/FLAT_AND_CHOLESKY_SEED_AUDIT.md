# Flat-compiler exclusion and a separate large-scale Cholesky check

Alexander Kolpakov

These are analytic checks, with no new numerical runs. The flat compiler below cannot acquire an affordable word by enlarging an expensive interval's integer affine hull under the scalar action. The second result concerns only the isolated highest-slow-wall branch of the particular Cholesky example already recorded in the [frozen probe](expensive-seed-probe/RESULTS.md). Its verified success at scale 16 remains valid; it must not be extrapolated to the universal scale by this branch alone.

## The flat compiler

Let \(R=\mathbb Z[\zeta_{2n}]\), with dyadic \(n\ge2\), in its native power basis and any invariant positive metric. Let \(T\) be a positive even integer. The compiler has columns
\[
 M_0=T,\qquad M_i=\zeta^{i-1}(1+T\zeta)\ (1\le i<n),
 \qquad M_n=\zeta^{n-1},
\]
and primitive kernel \(v_i=(-T)^i\). Work with strict rounded states on connected open parameter intervals. Let \(B\ge\mu>0\), and suppose every source word through \(B\) has coefficient infinity norm less than \(T/8\). This already forces \(T>8\), since a nonzero integral word has coefficient infinity norm at least one.

Threshold grids of distinct coordinates are disjoint: their frequency ratio is a positive power of the even integer \(T\). Every slower threshold is at the center of a fastest-coordinate slab. No two slower thresholds occupy the same center. Consequently each fastest slab contains at most one slower event.

A fastest event changes the decoded word by the unit \(\pm\zeta^{n-1}\). Any interval crossing it has scalar-closed direction \(R\). Its real residual is zero and its least normalized determinant is at most \(\sqrt\mu\le\sqrt B\), so it fails the guaranteed-radius eligibility test with any \(\gamma>1\). Thus a nonconstant eligible interval lies inside one fastest slab and crosses exactly one slower event.

At an event \(1\le i<n\), write one limiting decoded state as
\[
 y=T\eta+(1+T\zeta)u,
 \qquad |\eta|\le\tfrac12,\quad u_{i-1}=\pm\tfrac12,
 \quad u_j=0\ (j\ge i).
\]
This follows directly from the rounding errors: all coordinates above \(i\) are integral at that event. The two strict states have scalar-closed affine hull \(y+(1+T\zeta)R\).

Put \(g=1+T\zeta\). Multiplication by a signed power of \(\zeta\) has coefficient infinity operator norm one. The convergent geometric series therefore gives
\[
 \|g^{-1}\|_{\infty\to\infty}\le\frac1{T-1},
 \qquad \frac{T}{g}=\zeta^{-1}-\zeta^{-1}g^{-1}.
\]
The leading term \(\zeta^{-1}=-\zeta^{n-1}\) has no coefficient at \(i-1\le n-2\). For any \(w\in y+gR\), the coefficient at \(i-1\) of \(w/g\) is consequently within \(1/[2(T-1)]\) of a half-integer. Hence
\[
 \frac{\|w\|_\infty}{T-1}
 \ge \frac12-\frac1{2(T-1)},
 \qquad \|w\|_\infty\ge\frac{T-2}{2}>\frac T8.
\]
At the coordinate-zero event the affine coset instead is \(T/2+TR\), whose words have coefficient infinity norm at least \(T/2\). Thus neither kind of nonconstant eligible interval's scalar-closed coset contains an affordable word. A constant interval supplies only its original state.

There is also a residue interpretation. Modulo \(g\), the decoded state has class \(T(k_0+k_n)\), where \(k_0=\operatorname{round}(t)\) and \(k_n=\operatorname{round}(T^nt)\). These labels run through the \(T^n+1\) residue classes in order; zero wraps at the endpoints and the central fastest slab contains two labels. A small word has a representative at a fastest-slab center: solve backwards \(e_n=0\), \(e_i=(w_i-e_{i+1})/T\), so \(Me=w\) and \(\|e\|_\infty\le\|w\|_\infty/(T-1)\). Throughout its fastest slab every slower error is less than
\[
 \frac{T}{8(T-1)}+\frac1{2T}\le\frac12\quad(T\ge2).
\]
That slab has no internal slow event. This gives the same exclusion for the \(gR\) cosets.

## The isolated highest-slow wall for the frozen degree-four metric

Now use the actual Cholesky construction on
\[
 G=17I+12(J+J^{\mathsf T}),\qquad n=4.
\]
Write \(a=\sqrt{17}\), \(b=\sqrt{145}\). A lower Cholesky factor \(CC^{\mathsf T}=G^{-1}\) and its inverse are
\[
 C=\begin{pmatrix}
 a&0&0&0\\
 -12/a&b/a&0&0\\
 0&-12a/b&a/b&0\\
 12/a&144/(ab)&-12/(ab)&1/a
 \end{pmatrix},\qquad
 C^{-1}=\begin{pmatrix}
 1/a&0&0&0\\
 12/(ab)&17/(ab)&0&0\\
 144/(ab)&204/(ab)&145/(ab)&0\\
 -12/a&0&12/a&17/a
 \end{pmatrix}.
\]
In coefficient infinity operator norm, \(\|C\|<7\) and \(\|C^{-1}\|<11\). These follow, for example, from \(4<a<5\), \(12<b<13\), and \(ab>48\).

Truncate \(TC\) as in the frozen construction and adjoin the prescribed superdiagonal. Its highest-slow column is
\[
 M_3=(0,0,1,t)^{\mathsf T},\qquad t=\lfloor T/a\rfloor,
\]
whose scalar ideal is \(gR\), \(g=1+t\zeta\). Consider an interval whose only jump is this column, and let \(y\) be either limiting strict state at the wall. Its rounding-error vector \(E\in\mathbb R^5\) obeys
\[
 y=ME,\qquad \|E\|_\infty\le\tfrac12,\qquad E_3=\pm\tfrac12.
\]
Put \(u=(E_0,E_1,E_2,E_3)^{\mathsf T}\). Entrywise truncation error and the superdiagonal give
\[
 \|y/T-Cu\|_\infty\le\frac{5}{2T},\qquad
 \|y\|_\infty\le\frac72T+\frac52.
\]

Suppose its enlarged coset contains an affordable \(w\), so \(y=w+gr\) for some \(r\in R\). Since the diagonal entries of \(G^{-1}\) equal 17, \(G[w]\le17\) implies \(\|w\|_\infty\le17\). For \(T\ge20\),
\[
 t-1\ge T/10,\quad \|g^{-1}\|_{\infty\to\infty}\le10/T,
 \quad \|r\|_\infty\le35+195/T<50.
\]
Also \(\|g/T-J/a\|_{\infty\to\infty}<2/T\), and therefore
\[
 \|u-C^{-1}Jr/a\|_\infty
 <\frac{11(17+100+5/2)}T<\frac{1500}T.
\]
The relevant row is exact:
\[
 (C^{-1}Jr/a)_3
   =r_2+\frac{12}{17}(r_1+r_3)\in\frac1{17}\mathbb Z.
\]
Its distance from either half-integer \(\pm1/2\) is at least \(1/34\). Consequently **\(T>51000\) excludes every word through 17 from these isolated \(M_3\)-wall cosets**.

For the frozen cap \(G[w]\le1\), use \(\|w\|_\infty<5\) instead. The same estimates give \(\|r\|_\infty<40\) and error less than \(1000/T\); **\(T>34000\)** suffices. These intentionally loose cutoffs require no enumeration or assumptions about the rounding fractions.

This is not an exclusion for other columns, simultaneous wall types, intervals with a different generated ideal, or other inputs. In particular it does not invalidate the exact scale-16 extrapolation witness. It only prevents extending that isolated-wall witness to the universal large scale without a new argument.
