# Quantitative flag-tensor norms and finite orbit bounds

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 22 — 10 December \(2026.*^{*}\) The preceding chapter constructed the integral comparison maps and the rational decomposition of a tensor square of flag representations. This chapter proves the estimates that make that decomposition useful for controlling bilinear forms: the ranks and singular-value norms of its highest-weight tensors, finite sets of orbit points that control an entire component, and uniform bounds for the small-degree components and for a weighted family of all components.

The constructions remain attached to the actual lattices and metrics. The finite sets of orbit points below are existence statements used in estimates; no algorithm enumerating those sets is asserted or needed here. We acquire the rational component maps and explicit numerical bounds using the preceding chapter. [Chapter 23](GAUSSIAN_ROUNDING_AND_INTEGRAL_FORMS.md) uses these estimates in rounding, and [Chapter 24](RANK_ONE_BOOTSTRAP_AND_SHAPE_SQUARE_ROOTS.md) proves the square-root step.

## 1. The objects and the estimates to be proved

Let \(E\) be the totally real field, \(O\) its ring of integers, and \(U\) an actual \(O\)-lattice of native rank \(\delta\) with its positive \(E\)-valued metric, as in the preceding chapters. Fix \(0<g<\delta\) and \(m\ge 1\). Put

\begin{align*}
 & \delta _{0}=\lfloor \delta /2\rfloor ,  r_{0}=\min (g,\delta -g),  t=g(\delta -g), \\
 & V_{m}=V_{m \omega _{g}},  \Sigma _{m}=L_{m \omega _{g}}(U), \\
 & b_{e}=\binom{t+e}{t} \text{ for } e\ge 0. \tag{1}
\end{align*}

The native dimension of \(V_{m}\) will be denoted \(d_{m}\). At a real place we first choose an orthonormal basis of \(U\), then complexify. All tensor inner products are Hermitian and linear in the first argument. Equivariance transports the ensuing estimates to the original written metric at every place.

Here are the precise algebraic results already proved. The labels \(\alpha\) are partitions with at most \(r_{0}\) parts and \(\alpha _{1}\le m\). If \(c_{1}\ge c_{2}\ge\cdots\) are their column lengths, padded by zeros to length \(m\), then

\begin{align*}
 & \nu (\alpha )=\sum _{i=1}^{m} (\omega _{g-c_{i}}+\omega _{g+c_{i}}).
\end{align*}

There are elementary integral comparison maps \(\pi _{\alpha}\) and rational equivariant maps \(R_{\alpha}:V_{m} \otimes  V_{m} \to  V_{\nu (\alpha )}\). The maps \(R_{\alpha}\) form a weak Weyl filtration, have zero common kernel, and satisfy

\begin{align*}
 & R_{\alpha} R_{\beta}^{*}=0  (\alpha \ne \beta ), \\
 & R_{\alpha} R_{\alpha}^{*}=\Pi _{\alpha} I,  \Pi _{\alpha}>0.
\end{align*}

For the standard unit highest flag vector \(p_{\nu (\alpha )}\), write \(\sigma _{\alpha}=R_{\alpha}^{*}p_{\nu (\alpha )}\). Thus \(\Pi _{\alpha}=\Vert \sigma _{\alpha}\Vert _{F}^{2}\). A bilinear form \(F\) has the unique components

\begin{align*}
 & F=\sum _{\alpha} [F]_{\alpha} R_{\alpha}, \\
 & [F]_{\alpha}=F R_{\alpha}^{*}/\Pi _{\alpha}.
\end{align*}

The component indexed by \(\alpha\) changes by \((-1)^{|\alpha |}\) when the two arguments are exchanged. The empty component is the orthogonal projection onto \(V_{2m \omega _{g}}\).

We shall use one explicit identity from that construction. For \(a (\delta -g)\)-by-\(g\) matrix \(u\), let \(\xi (u)\) be the exterior product of the columns of the \(\delta\)-by-\(g\) block matrix with \(I_{g}\) above \(u\). Let \(D_{c}(u)\) be the minor of \(u\) on its first \(c\) rows and last \(c\) columns, \(D_{0}=1\), and \(D_{\alpha}=\prod _{i} D_{c_{i}}\). Then

\begin{align*}
 & \langle \xi (u)^{m} \otimes  \xi (u')^{m},\sigma _{\alpha}\rangle =D_{\alpha}(u'-u). \tag{2}
\end{align*}

The tensors \(\xi (u)^{m}\) span \(V_{m}\). Superscripts here mean tensor powers. The matrices \(u\) are proof coordinates, not lattice vectors being supplied to an algorithm.

For a tensor \(\sigma  \in  X \otimes X\), choose a singular value decomposition \(\sigma =\sum _{i} s_{i} a_{i} \otimes  b_{i}\), with \(s_{i}>0\) and orthonormal families \((a_{i}),(b_{i})\). Its rank is the number of terms. The nuclear, operator and Frobenius norms are respectively \(\sum _{i} s_{i}, \max _{i} s_{i}\) and \((\sum _{i} s_{i}^{2})^{1/2}\). In particular,

\begin{align*}
 & \Vert \sigma \Vert _{1}^{2}\le \operatorname{rk}(\sigma )\Vert \sigma \Vert _{F}^{2}, \\
 & \Vert \sigma \Vert _{F}^{2}\le \operatorname{rk}(\sigma )\Vert \sigma \Vert _{\infty}^{2}. \tag{3}
\end{align*}

Our main tensor estimate is

\begin{align*}
 & \operatorname{rk}(\sigma _{\alpha})\le b_{e}, \\
 & \Vert \sigma _{\alpha}\Vert _{F}^{2}\le b_{e} \min (1,(\delta _{0} e/m)^{e}), \\
 & \Vert \sigma _{\alpha}\Vert _{1}\le b_{e} \min (1,(\delta _{0} e/m)^{e/2}),  e=|\alpha |. \tag{4}
\end{align*}

For \(e=0\) we use \(0^{0}=1\). The polynomial dependence on \(e\) in \(b_{e}\), together with the decay in \(m\), is what permits a useful bound on a whole family of components.

## 2. A kernel identity, including its hook-content coefficient

We make explicit the classical character input used in this section. In addition to the highest-weight, semistandard-character and Weyl-dimension facts already stated, we use the alternant expression for the same Schur character:

\begin{align*}
 & s_{\lambda}(x_{1},\ldots ,x_{d}) \\
 & =\det (x_{i}^{\lambda _{j}+d-j}) / \det (x_{i}^{d-j}). \tag{5}
\end{align*}

This is a character identity over characteristic zero. It does not return integral bases, small forms or algorithmic certificates. We now derive the dual Cauchy identity and its coefficient from (5) and the Weyl dimension formula, rather than treating a decomposition with unspecified normalizations as an algorithmic input.

Let \(\lambda\) have at most \(d\) parts. If \(\lambda '\) is its conjugate partition, put

\begin{align*}
 & N_{\lambda}(m)=\dim  V_{\lambda '}(C^{m}).
\end{align*}

This is positive exactly when \(\lambda _{1}\le m\). We claim that, for a square matrix A of order \(d\),

\begin{align*}
 & \det (I+A)^{m}=\sum _{\lambda} N_{\lambda}(m) \operatorname{Tr} V_{\lambda}(A), \\
 & N_{\lambda}(m)=\prod _{(i,j) \in  \lambda} \\
 & (m+i-j)/hook_{\lambda}(i,j). \tag{6}
\end{align*}

The sum has \(\lambda _{1}\le m\) and at most \(d\) parts. Polynomial representations extend to singular matrices, so both sides are polynomial functions of \(A\).

Here is a determinant proof with the coefficient retained. Multiply \(\prod _{i}(1+x_{i})^{m}\) by \(\det (x_{i}^{d-j})\), expand each column in powers of \(x_{i}\), and use Cauchy–Binet. The coefficient of the alternant \(\det (x_{i}^{\lambda _{j}+d-j})\) is

\begin{align*}
 & \det _{1\le i,j\le d} \binom{m}{\lambda _{i}-i+j}. \tag{7}
\end{align*}

The binomial coefficient is zero outside \(0,\ldots ,m\). Write \(k_{i}=\lambda _{i}+d-i\). For \(\lambda _{1}\le m\) these are distinct decreasing integers between 0 and \(m+d-1\). Factoring \(m!/[k_{i}!(m+d-1-k_{i})!]\) from row \(i\) of (7) leaves the degree-\((d-1)\) polynomials

\begin{align*}
 & (k_{i})_{\mathrm{falling} d-j} (m+d-1-k_{i})_{\mathrm{falling} j-1}.
\end{align*}

Their determinant is a constant times \(\prod _{i<j}(k_{i}-k_{j})\). Indeed, expand those polynomials in \(1,k,\ldots ,k^{d-1}\); only distinct powers survive in a determinant, so its degree is at most \(d(d-1)/2\), and it is alternating. At \(k_{i}=d-i\) the original binomial determinant is upper triangular with diagonal one. This determines the constant and gives

\begin{align*}
 & (7)= \prod _{i<j}(k_{i}-k_{j}) \\
 & \prod _{i=1}^{d} (m+i-1)! \\
 & / \prod _{i=1}^{d} [k_{i}!(m+d-1-k_{i})!]. \tag{8}
\end{align*}

The hook product used to rewrite (8) is

\begin{align*}
 & \prod _{(i,j) \in  \lambda} hook_{\lambda}(i,j) \\
 & =\prod _{i} (\lambda _{i}+d-i)! \\
 & / \prod _{i<j}(\lambda _{i}-\lambda _{j}+j-i).
\end{align*}

To see it row by row, the hook lengths in row \(i\) are the integers from 1 to \(\lambda _{i}+d-i\) with the numbers \(\lambda _{i}-\lambda _{j}+j-i, j>i\), omitted. Moving left along the row increases the hook length by one and by the number of lower rows ending at that column; these are precisely the omitted integers. Also \(\prod _{j=1}^{\lambda_{i}}(m+i-j)=(m+i-1)!/(m+i-1-\lambda _{i})\)!. Thus (8) is the hook-content product in (6). Applying this same hook-product identity to the Weyl dimension formula for \(\lambda '\) in dimension \(m\) identifies that product with \(N_{\lambda}(m)\). If \(\lambda _{1}>m\), the first row of (7) is zero. Dividing the alternant expansion by its denominator proves (6) on diagonal matrices with distinct eigenvalues, hence on all matrices by polynomial identity.

For a partition \(\lambda\) with at most \(r_{0}\) parts let

\begin{align*}
 & X_{\lambda}=\operatorname{Hom}(V_{\lambda}(C^{g}),V_{\lambda}(C^{\delta -g})), \\
 & \langle Z,Z'\rangle =\operatorname{Tr}(Z'^{*}Z).
\end{align*}

A rectangular matrix \(u:C^{g} \to  C^{\delta -g}\) induces an element \(V_{\lambda}(u) \in  X_{\lambda}\). Use the inherited exterior-tensor model: its natural tensor map takes each pure flag to a pure flag or zero, so it restricts to the flag spans. Composition and adjoints respect these restrictions, giving \(\operatorname{Tr} V_{\lambda}(w^{*}u)=\operatorname{Tr}(V_{\lambda}(w)^{*}V_{\lambda}(u))\). Since \(\langle \xi (u),\xi (w)\rangle =\det (I+w^{*}u)\), equation (6) gives the exact kernel identity

\begin{align*}
 & \langle \xi (u)^{m},\xi (w)^{m}\rangle \\
 & =\sum _{\lambda _{1}\le m} N_{\lambda}(m) \\
 & \langle V_{\lambda}(u),V_{\lambda}(w)\rangle . \tag{9}
\end{align*}

Terms with more than \(r_{0}\) parts vanish because the map factors through a space of dimension \(r_{0}\).

Consequently there is a linear isometric embedding

\begin{align*}
 & \Psi :V_{m} \to  \bigoplus _{\lambda _{1}\le m} X_{\lambda}, \\
 & \Psi (\xi (w)^{m})=(N_{\lambda}(m)^{1/2}V_{\lambda}(w))_{\lambda}. \tag{10}
\end{align*}

Indeed (9) preserves every Gram matrix of spanning chart vectors, so it preserves every linear relation and defines the claimed isometry. In particular

\begin{align*}
 & \langle \xi (u)^{m},y\rangle \\
 & =\sum _{\lambda} N_{\lambda}(m)^{1/2}\langle V_{\lambda}(u),\Psi _{\lambda} y\rangle .
\end{align*}

We also need uniqueness of the polynomial expansion. For every finite family of \(Z_{\lambda}\),

\begin{align*}
 & \sum _{\lambda} \langle V_{\lambda}(u),Z_{\lambda}\rangle =0 \text{ for } \text{ every } u \\
 & \implies  Z_{\lambda}=0 \text{ for } \text{ every } \lambda . \tag{11}
\end{align*}

The spaces \(X_{\lambda}\) are pairwise nonisomorphic irreducible representations of \(U(g)\) times \(U(\delta -g)\): they are the tensor products of the dual of \(V_{\lambda}(C^{g})\) with \(V_{\lambda}(C^{\delta -g})\). Their maps to polynomials are conjugate-linear, equivariant and nonzero. Nonzero follows, for example, by evaluating on a rank-\(r_{0}\) coordinate inclusion/projection and its highest flag. Kernels and intersections of the images are invariant; irreducibility and Schur's lemma therefore prove (11). Applying the argument to conjugate representations removes the harmless conjugate-linearity. This is an algebraic injectivity statement, not a proposed computation over a unitary group.

The same observation gives a dimension estimate. If \(e=|\alpha |\), the image of \(X_{\alpha}\) is a space of homogeneous degree-\(e\) polynomials in \(t\) variables, so

\begin{align*}
 & \dim  X_{\alpha}\le \binom{t+e-1}{e}\le b_{e}, \\
 & \dim  V_{\nu (\alpha )}\le 2^{t} \dim  X_{\alpha} d_{m}. \tag{12}
\end{align*}

For the second inequality apply the Weyl dimension product to the explicit coordinates of \(\nu (\alpha )\). Pairs within the first \(g\) or the last \(\delta -g\) indices contribute \(\dim  V_{\alpha}(C^{g}) \dim  V_{\alpha}(C^{\delta -g})=\dim  X_{\alpha}\). Each remaining pair, written \((g+1-i,g+i')\), contributes

\begin{align*}
 & (2m-\alpha _{i}-\alpha _{i}'+i+i'-1)/(i+i'-1) \\
 & \le 2(m+i+i'-1)/(i+i'-1).
\end{align*}

There are \(t\) such pairs, and the product of the factors on the right after removing their twos is \(d_{m}\). This proves (12).

## 3. Rank and operator norm of the highest-weight tensor

Let \(Y^{i}\) consist of the vectors \(y \in  V_{m}\) for which \(\langle \xi (u)^{m},y\rangle\) is homogeneous of degree \(i\). These are the eigenspaces for the unitary matrices \(\operatorname{diag}(I_{g},z I_{\delta -g}), |z|=1\), and they form an orthogonal direct sum. The chart spans \(V_{m}\), so its polynomial map is injective. Hence

\begin{align*}
 & \dim  Y^{i}\le \binom{t+i-1}{i}.
\end{align*}

Equation (2) is homogeneous of total degree \(e\) in \(u,u'\). It follows that \(\sigma _{\alpha}\) belongs to \(Y \otimes  Y\) for \(Y=\bigoplus _{i\le e}Y^{i}\). Since \(\dim  Y\le \sum _{i\le e}\binom{t+i-1}{i}=b_{e}\), its tensor rank is at most \(b_{e}\).

There is also a uniform operator-norm bound. Expand a determinant of a difference by complementary minors. It gives

\begin{align*}
 & D_{c}(u'-u)=\sum  \pm D(u)D'(u'),
\end{align*}

where \(D\) ranges over the minors on subsets of the \(c\) selected rows and columns and \(D'\) is the complementary minor. Distinct minors of \(u\) are, up to their exterior signs, distinct coordinates of \(\xi (u)\). The complementary assignment is one-to-one. Thus this polynomial is \(\langle \xi (u) \otimes  \xi (u'),\tau _{c}\rangle\), where \(\tau _{c}\) is a signed sum of tensors \(e_{S} \otimes  e_{S}'\) with two orthonormal families. Consequently \(\Vert \tau _{c}\Vert _{\infty}=1\), including \(c=0\).

After regrouping factors, \(\prod _{i} \tau _{c_{i}}\) has operator norm one. By (2) its orthogonal projection onto \(V_{m} \otimes  V_{m}\) is \(\sigma _{\alpha}\). A tensor product of two orthogonal projections cannot increase the operator norm of the associated matrix, and tensor products multiply operator norms. Therefore

\begin{align*}
 & \Vert \sigma _{\alpha}\Vert _{\infty}\le 1, \\
 & \Vert \sigma _{\alpha}\Vert _{F}^{2}\le b_{e}. \tag{13}
\end{align*}

The exterior signs affect the entries of these partial permutation matrices, but not their operator norms. This is why no sum over all determinant terms is needed in (13).

## 4. How increasing the number of columns decreases the norm

Assume \(e\ge 1\) and put \(a=\alpha _{1}\). Let \(\sigma '\) be the tensor for the same \(\alpha\) with a columns instead of \(m\). Its chart polynomial is again \(D_{\alpha}(u'-u)\). Apply (10) and (11) in both variables. There is a unique polynomial expansion

\begin{align*}
 & D_{\alpha}(u'-u) \\
 & =\sum _{\lambda ,\mu} \\
 & \langle V_{\lambda}(u) \otimes  V_{\mu}(u'),Z_{\lambda ,\mu}\rangle .
\end{align*}

Only \(|\lambda |+|\mu |=e\) and \(\lambda _{1},\mu _{1}\le a\) occur. The isometries in (10) and uniqueness in (11) give

\begin{align*}
 & \Vert \sigma _{\alpha}\Vert _{F}^{2} \\
 & =\sum  \Vert Z_{\lambda ,\mu}\Vert _{F}^{2}/[N_{\lambda}(m)N_{\mu}(m)], \\
 & \Vert \sigma '\Vert _{F}^{2} \\
 & =\sum  \Vert Z_{\lambda ,\mu}\Vert _{F}^{2}/[N_{\lambda}(a)N_{\mu}(a)]. \tag{14}
\end{align*}

No surjectivity of a convenient lattice map is involved: these equalities are ordinary Hilbert-space equalities for the isometric embeddings.

Put \(q=(a+r_{0}-1)/(m+r_{0}-1)\). For \(\lambda _{1}\le a\) the hook factors cancel to give

\begin{align*}
 & N_{\lambda}(m)/N_{\lambda}(a) \\
 & =\prod _{(i,j) \in  \lambda} (m+i-j)/(a+i-j) \\
 & \ge q^{-|\lambda |}. \tag{15}
\end{align*}

Indeed \(1-a\le i-j\le r_{0}-1\) and the function \((m+x)/(a+x)\) is decreasing on this range, where its denominators are positive. Moreover \(q\le r_{0} a/m\le \delta _{0} e/m\). Equations (14), (15) and the bound (13) for \(\sigma '\) yield

\begin{align*}
 & \Vert \sigma _{\alpha}\Vert _{F}^{2}\le q^{e}\Vert \sigma '\Vert _{F}^{2} \\
 & \le (\delta _{0} e/m)^{e} b_{e}.
\end{align*}

Together with (13) this proves the Frobenius bound in (4). The nuclear bound follows from (3) and the rank bound. For the empty partition the tensor is \(p_{m \omega _{g}} \otimes  p_{m \omega _{g}}\), of rank and all three norms equal to one, giving the \(e=0\) case directly.

## 5. One finite orbit set controls all functionals and arguments

The following lemma is the step from a highest-weight tensor to bounds for arbitrary forms. Its finite set is common to all functionals and all pairs of arguments.

**Finite orbit lemma.** Let a compact group \(G\) act irreducibly and unitarily on complex spaces \(X,X'\) of dimensions \(d,d'\). Let \(A:X \otimes  X \to  X'\) be equivariant, let \(p\) in \(X'\) be a unit vector and put \(\sigma =A^{*}p\). There is a set \(N \in  G\) with

\begin{align*}
 & |N|\le d'^{2}+2d^{2}+1
\end{align*}

such that every functional \(u\) on \(X'\) and every \(y,y'\) in \(X\) satisfy

\begin{align*}
 & |u(A(y \otimes  y'))| \\
 & \le (d'/d)\Vert \sigma \Vert _{1} \max _{\gamma  \in  N}|u(\gamma  p)| \\
 & \Vert y\Vert  \Vert y'\Vert . \tag{16}
\end{align*}

To prove it, take \(\sigma =\sum _{i} s_{i} a_{i} \otimes  b_{i}\) as in (3). Haar averages of the following three Hermitian operators are scalars by Schur's lemma:

\begin{align*}
 & \langle .,\gamma  p\rangle \gamma  p, \\
 & \sum _{i} s_{i} \langle .,\gamma  a_{i}\rangle \gamma  a_{i}, \\
 & \sum _{i} s_{i} \langle .,\gamma  b_{i}\rangle \gamma  b_{i}.
\end{align*}

Their traces determine the averages as \(I_{X'}/d', \Vert \sigma \Vert _{1} I_{X}/d\) and \(\Vert \sigma \Vert _{1} I_{X}/d\). These triples lie in a real vector space of dimension \(d'^{2}+2d^{2}\). Their compact orbit has its average in its convex hull. Caratheodory's theorem gives nonnegative numbers \(x_{\gamma}\), summing to one, on a set \(N\) of the stated size, for which all three averages are exactly those finite convex combinations. Recall why the cardinality depends only on dimension: an affine dependence among more than \(D+1\) points permits a change of coefficients that preserves their convex combination and makes at least one coefficient zero; repetition reduces to \(D+1\) points. Compactness ensures that the convex hull contains the average.

The first identity gives

\begin{align*}
 & u(A(y \otimes  y'))= \\
 & d' \sum _{\gamma} x_{\gamma} u(\gamma  p) \\
 & \langle A(y \otimes  y'),\gamma  p\rangle .
\end{align*}

Equivariance and the singular value decomposition express the last pairing as \(\sum _{i} s_{i}\langle y,\gamma  a_{i}\rangle \langle y',\gamma  b_{i}\rangle\). Weighted Cauchy–Schwarz and the other two averaging identities bound its averaged absolute value by \(\Vert \sigma \Vert _{1}\Vert y\Vert \Vert y'\Vert /d\). This proves (16).

The elements of \(N\) and their weights may be real or complex quantities of no asserted effective height. The lemma is not a finite search prescription. Later algorithms use exact inequalities of written forms; the existence and size of \(N\) permit a simultaneous probabilistic estimate without computing \(N\).

## 6. The integral filtered space of forms

We record exactly how (16) interacts with the actual lattice. Let \(\nu \ne 0\) be any shape for which the preceding chapter gives a weak Weyl filtration of \(V_{\nu} \otimes  V_{\nu}\). Put \(\Sigma =L_{\nu}(U), B=\Sigma \otimes \Sigma\), and let \(B_{\le \alpha}\) be the actual saturated filtered section. Write \(\varpi _{\alpha}\) for a weight-preserving \(O\)-linear projection of \(B\) onto that section; these are acquired by the predecessor's integral HNF construction. They are not assumed orthogonal.

Let \(\Sigma _{\alpha}=L_{\lambda (\alpha )}(U)\), with its induced metric and its complex unit flag vectors \(P_{\alpha ,v}\). Define

\begin{align*}
 & \iota _{\alpha}(u)=u R_{\alpha}, \\
 & \epsilon _{\alpha}\ge \Vert \sigma _{\alpha}\Vert _{1} \dim  V_{\lambda (\alpha )}/\dim  V_{\nu}.
\end{align*}

For all bilinear forms set \(\theta _{\alpha}(u)=2u R_{\alpha} \varpi _{\alpha}\). If each \(R_{\alpha}\) has a definite sign under exchanging factors, restrict to the positive signs to obtain symmetric forms and instead set

\begin{align*}
 & \theta _{\alpha}(u)(x,y) \\
 & =(u R_{\alpha} \varpi _{\alpha})(x \otimes  y+y \otimes  x). \tag{17}
\end{align*}

These data have the following three properties, which are the definition of a filtered space of forms needed later.

1. Every form in the chosen space has a unique sum \(\sum _{\alpha} \iota _{\alpha}([F]_{\alpha})\).
2. If \(\chi\) is \(O\)-valued on \(\Sigma _{\alpha}\), then \(\theta _{\alpha}(\chi )\) is \(O\)-valued on \(\Sigma\). Its \(\alpha\)-component is \(2\chi\), and every earlier component is zero. More generally \(\theta _{\alpha}(u)-2\iota _{\alpha}(u)\) has only components later than \(\alpha\).
3. At every place \(v\) there is a finite \(Z_{\alpha ,v} \in  P_{\alpha ,v}\), of at most \(4 \max (\dim  V_{\nu},\dim  V_{\lambda (\alpha )})^{2}\) points, such that

\begin{align*}
 & \Vert \iota _{\alpha}(u)\Vert _{v} \\
 & \le \epsilon _{\alpha} \max _{z \in  Z_{\alpha ,v}}|u(z)|. \tag{18}
\end{align*}

Here the norm of a real bilinear form is its operator norm in the induced metric, equivalently its largest singular value. For a symmetric form it is the least \(c\) with \(-cT_{v}\le F\le cT_{v}\).

The first property is the already proved rational decomposition. For the second, the elementary integral comparison map agrees with \(R_{\alpha}\) on \(B_{\le \alpha}\). Thus \(\chi  R_{\alpha} \varpi _{\alpha}\) is \(O\)-valued on \(B\). Since \(\varpi _{\alpha}\) is the identity on its filtered section, the claimed difference vanishes on that section and hence has only later components. In the symmetric case exchanging factors preserves every constituent; symmetrization gives exactly the same conclusion and the factor two in (17). In particular \(\theta _{\alpha}\) is injective. This is an assertion about actual integral forms; it does not assert that \(\iota _{\alpha}\) itself preserves integrality.

For the third property apply (16) to \(U(\delta ), V_{\nu}, V_{\lambda (\alpha )}, R_{\alpha}\) and its unit highest flag. The orbit points are unit flags. The cardinality bound follows from \(d'^{2}+2d^{2}+1\le 4 \max (d,d')^{2}\). Equivariant metric transport proves the same assertion for the written metric at every place.

## 7. Explicit weights for rectangular squares

Return to \(\Sigma _{m}\) and its labels. Put \(e_{*}=4t+8\). For each \(\alpha\) of size \(e\) choose a power of two \(\epsilon _{\alpha}\) in

\begin{align*}
 & [B_{\alpha},4B_{\alpha}], \\
 & B_{\alpha}=2^{t} b_{e}^{2} \min (1,(\delta _{0} e/m)^{e/2}). \tag{19}
\end{align*}

For \(e=0\) the final factor is one. Equations (4) and (12) show that (19) satisfies the lower bound for \(\epsilon _{\alpha}\) in Section 6. Thus its even-size labels give the symmetric filtered space with literal integral correction maps (17).

When \(m=2j\), define

\begin{align*}
 & w_{\alpha}=\epsilon _{\alpha}                 \text{ if } |\alpha |<e_{*}, \\
 & w_{\alpha}=(3j)^{t} \epsilon _{\alpha}          \text{ if } |\alpha |\ge e_{*}.
\end{align*}

Let \(P_{j}\) consist of the nonempty even-size labels with \(\alpha _{1}\le 2j\). The following estimates hold with the exponential threshold

\begin{align*}
 & m=2j\ge 2^{\delta ^{2}}:
\end{align*}

\begin{align*}
 & \sum _{\alpha  \in  P_{j}, |\alpha |=e} w_{\alpha} \\
 & \le \exp (\delta ^{2} e)m^{-e/8}       \text{ for } 2\le e\le m^{1/4}, \\
 & \sum _{\alpha  \in  P_{j}, |\alpha |=e} w_{\alpha} \\
 & \le m^{2\delta ^{2}}                 \text{ for } e\ge 2. \tag{20}
\end{align*}

The exponent \(\delta ^{2}\) in the lower bound on \(m\) is essential to the stated proof. A hypothesis \(m\ge 2 \delta ^{2}\) would not supply the estimates used here.

Here is a proof with elementary bounds. Since \(r_{0}\le t\), a partition of \(e\) with at most \(r_{0}\) parts is determined by its last \(t-1\) parts, so there are at most \((1+e)^{t-1}\) possibilities. Also \(b_{e}\le  (1+e)^{t}\). Therefore

\begin{align*}
 & \sum _{|\alpha |=e} \epsilon _{\alpha} \\
 & \le x_{e} \min (1,(\delta _{0} e/m)^{e/2}), \\
 & x_{e}=2^{t+2}(1+e)^{3t-1}. \tag{21}
\end{align*}

For \(e\ge 2\), log \(2\le e/2\) and \(\log (1+e)\le 2e/3\). The latter follows because \(\log (1+x)/x\) decreases for \(x>0\) and log \(3<4/3\). Consequently

\begin{align*}
 & \log  x_{e}+(e/2)\log  \delta _{0} \\
 & \le e[(5/2)t+1/3+(1/2)\log  \delta _{0}] \\
 & \le \delta ^{2} e. \tag{22}
\end{align*}

For the final inequality use \(t\le \delta ^{2}/4, \delta _{0}\le \delta /2\) and log \(\delta _{0}\le \delta _{0}-1\); the resulting difference is positive already for \(\delta \ge 2\). If \(e\le m^{1/4}\), the small factor in (21) is at most \(\delta _{0}^{e/2}m^{-3e/8}\). Equations (21) and (22) bound the \(\epsilon\) sum by \(\exp (\delta ^{2} e)m^{-3e/8}\).

Now \(m\ge 2^{\delta ^{2}}\ge 2^{4t}\), so \((3/2)^{t}\le m\). For \(e\ge e_{*}\), one has

\begin{align*}
 & (3j)^{t}=(3/2)^{t} m^{t}\le m^{t+1}\le m^{e/4}.
\end{align*}

For \(e<e_{*}\) no extra factor occurs. In either case this proves the first inequality of (20).

For the coarse bound, every label has \(e\le \delta _{0} m\) and \(1+\delta _{0} m\le m^{2}\). Thus (21), without its minimum factor, gives

\begin{align*}
 & \sum _{|\alpha |=e} w_{\alpha} \\
 & \le (3j)^{t} x_{e} \\
 & \le 4\cdot 3^{t} m^{7t-2} \\
 & \le m^{7t-1} \\
 & \le m^{2\delta ^{2}}.
\end{align*}

Here \(4\cdot 3^{t}\le 2^{4t}\le m\) for \(t\ge 1\). This proves the second inequality. All these bounds also hold when the relevant set is empty, including odd \(e\).

## 8. A finite bound for the low-component projection

Let \(S\) be the real space of symmetric forms on \(\Sigma _{m}\) at a place \(v\). Its rational form is the corresponding \(E\)-space. Define

\begin{align*}
 & S_{e}=\{F:[F]_{\alpha}=0 \text{ for } \text{ every } |\alpha |<e\}, \\
 & \operatorname{pr}_{*} X=\sum _{|\alpha |<e_{*}} [X]_{\alpha} R_{\alpha}. \tag{23}
\end{align*}

Only even-size labels occur. The empty label is the only one with size below two. Thus \(S_{2}\) consists precisely of forms vanishing on every flag power, and the kernel of \(\operatorname{pr}_{*}\) is \(S_{e_{*}}\). Indeed the empty constituent is \(V_{2m \omega _{g}}\), spanned by the squares of flag powers, over \(E\) and over the complexification at every place. Vanishing on it is exactly the vanishing of the empty component.

The corresponding vector statement also remains exact: if \(0\ne y \in  V_{m}(E)\) satisfies \(R_{\alpha}(y \otimes  y)=0\) for every nonempty even-size label, the odd components vanish automatically by antisymmetry. Thus \(y \otimes  y\) lies in the Cartan constituent. The predecessor's contraction proof then gives \(y=z \xi ^{m}\) over \(E\) with \(\xi\) decomposable, and identifies its actual saturated line with \((\wedge ^{g}(U \cap \operatorname{supp}(\xi )))^{\otimes  m}\). This is a recognition theorem for an already supplied \(y\).

There is a finite set \(Z_{v}^{2}\) of pairs of complex unit vectors in \(\Sigma _{m,v}\) with

\begin{align*}
 & \Vert \operatorname{pr}_{*} X\Vert _{v} \\
 & \le 2^{3t+3e_{*}} \max _{(z,z') \in  Z_{v}^{2}} |X(z,z')|. \tag{24}
\end{align*}

In particular its constant is \(2^{O}(\delta ^{2})\), independent of \(m\). The set works for every \(X\), not just for squares or positive forms.

For each \(\alpha\) with \(|\alpha |<e_{*}\), take the common finite set \(N_{\alpha}\) from Section 5 and a singular value decomposition \(\sigma _{\alpha}=\sum _{i} s_{i} a_{i} \otimes  b_{i}\). Include all pairs \((\gamma  a_{i},\gamma  b_{i})\) for \(\gamma  \in  N_{\alpha} \in  Z_{v}^{2}\). Write \(B_{0}\) for the maximum on the right of (24). Orthogonality of the constituent maps implies

\begin{align*}
 & R_{\beta}((\gamma  \otimes  \gamma )\sigma _{\alpha}) \\
 & =0                              \text{ if } \beta \ne \alpha , \\
 & =\Pi _{\alpha} \gamma  p_{\nu (\alpha )}   \text{ if } \beta =\alpha .
\end{align*}

Hence

\begin{align*}
 & \Pi _{\alpha} |[X]_{\alpha}(\gamma  p_{\nu (\alpha )})| \\
 & =|X((\gamma  \otimes  \gamma )\sigma _{\alpha})| \\
 & \le \Vert \sigma _{\alpha}\Vert _{1} B_{0}.
\end{align*}

Apply (16), then (12), and finally (3) and the rank bound in (4). For \(e=|\alpha |\) the result is

\begin{align*}
 & \Vert [X]_{\alpha} R_{\alpha}\Vert _{v} \\
 & \le 2^{t} b_{e} \Vert \sigma _{\alpha}\Vert _{1}^{2} \Pi _{\alpha}^{-1} B_{0} \\
 & \le 2^{t} b_{e}^{2} B_{0}. \tag{25}
\end{align*}

There are at most \(2^{e_{*}}\) partitions with size below \(e_{*}\), and \(b_{e}\le 2^{t+e_{*}}\) in this range. Summing (25) proves (24). Thus the norm of the projection is controlled without paying the possibly small \(\Pi _{\alpha}\) separately: its inverse cancels against the squared nuclear norm.

A useful consequence concerns genuine squares. Let \(X=\sum _{l} a_{l} u_{l}^{2}\) with \(a_{l}\ge 0\) and real linear functionals \(u_{l}\). Let \(Z_{v}^{1}\) be the union of the two entries of the pairs in \(Z_{v}^{2}\). Cauchy–Schwarz gives

\begin{align*}
 & |X(z,z')| \\
 & \le [\sum _{l} a_{l}|u_{l}(z)|^{2}]^{1/2} \\
 & [\sum _{l} a_{l}|u_{l}(z')|^{2}]^{1/2}.
\end{align*}

Consequently

\begin{align*}
 & \Vert \operatorname{pr}_{*}(\sum _{l} a_{l} u_{l}^{2})\Vert _{v} \\
 & \le 2^{3t+3e_{*}} \max _{z \in  Z_{v}^{1}} \\
 & \sum _{l} a_{l} |u_{l}(z)|^{2}. \tag{26}
\end{align*}

These unit test vectors need not be flags. Equation (26) is a norm estimate for a supplied sum of squares. It does not produce square roots, find small functionals, or establish a randomized improvement step.

## 9. Even columns and the norm of the Cartan square

Assume \(m=2j\). Write \(\Sigma '=\Sigma _{j}\), with metric \(T'\) and complex unit flag set \(P'_{v}\); let \(P_{v}\) be that for \(\Sigma _{m}\). The predecessor's actual saturation result gives

\begin{align*}
 & \Sigma _{m} \subset  \Sigma ' \otimes  \Sigma '
\end{align*}

as a saturated submodule consisting of symmetric tensors. In particular an integral form on the tensor product restricts to the actual \(\Sigma _{m}\).

Let \(R'_{\mathrm{empty}}\) be the orthogonal projection \(V_{j} \otimes  V_{j} \to  V_{m}\), with its literal Cartan normalization. For a functional \(u\) on \(V_{m}\) put \(\iota _{0}(u)=u R'_{\mathrm{empty}}\). Then \(\iota _{0}\) is injective, and

\begin{align*}
 & P_{v}=\{p' \otimes  p':p' \in  P'_{v}\}, \\
 & \iota _{0}(u)(p',p')=u(p' \otimes  p'). \tag{27}
\end{align*}

The equality of the flag sets includes phases: every complex number of modulus one has a square root. It is a statement about norming sets, not an extraction of a field square root in \(E\).

There is a finite \(Z_{v} \in  P_{v}\), common to all real functionals \(u\) at \(v\), for which

\begin{align*}
 & \Vert u\Vert _{P_{v}}\le \Vert \iota _{0}(u)\Vert '_{v} \\
 & \le 2^{t} \max _{z \in  Z_{v}}|u(z)|, \tag{28}
\end{align*}

where \(\Vert u\Vert _{P_{v}}=\sup _{p \in  P_{v}}|u(p)|\). For the first inequality, a real symmetric form \(F\) satisfies \(|F(z,z)|\le \Vert F\Vert '_{v} T'_{v}(z,\overline{z})\) on complex vectors, by diagonalizing its real symmetric matrix. Apply this to (27). For the second, apply Section 5 to the map \(R'_{\mathrm{empty}}\). Its highest tensor is \(p_{j \omega _{g}} \otimes  p_{j \omega _{g}}\), of nuclear norm one. Equation (12), with \(j\) in place of \(m\) and empty \(\alpha\), gives \(d_{2j}/d_{j}\le 2^{t}\). This proves (28).

Equations (24), (26) and (28) provide the low-part and square-related estimates needed later. They keep the distinction between the norm on all vectors and the smaller set of flag evaluations.

## 10. One cardinality budget and the exact arithmetic cost

For the rectangular-square application, all finite sets above may be given a common cardinality bound \(n_{Z}\) with

\begin{align*}
 & \log  n_{Z}=O(\delta ^{2} \log (2\delta  m)).
\end{align*}

For example put \(D_{\mathrm{max}}=(1+2m)^{\delta (\delta -1)/2}\), which bounds every representation dimension used in the rectangular-square discussion. The orbit sets in Section 6 and Section 9 have at most \(4D_{\mathrm{max}}^{2}\) points. For (24), there are at most \(2^{e_{*}}\) labels, at most \(D_{\mathrm{max}}\) singular vectors per label, and at most \(4D_{\mathrm{max}}^{2}\) group elements per label. Including both entries for (26), one may take

\begin{align*}
 & n_{Z}=2^{e_{*}+3} D_{\mathrm{max}}^{3}. \tag{29}
\end{align*}

The stated logarithmic estimate follows from \(e_{*}=4t+8=O(\delta ^{2})\). This \(n_{Z}\) is an explicit integer bound; the underlying points are not claimed to have rational or bounded-height coordinates.

Let \(\beta\) be the complete original encoding length of \(U\) and its metric. With \(l=2m\) and \(B=(1+l)^{C_{0} \delta ^{2}}\), the predecessor acquires the actual compact lattices, Grams, maps \(R_{\alpha}\), component maps, and weight-preserving integral projections in time and output size \((B \beta )^{C}\) for absolute constants. Equations (17), (23) and the Cartan map in Section 9 use only compositions, sums and restrictions of those acquired matrices. Their denominators are retained. Integral forms are tested on the actual coefficient ideals.

The numerical constants in (19)–(29) are equally effective within this budget. Enumerate the at most \((m+1)^{r}_{0}\) labels, compute \(b_{e}\) by integer arithmetic, and form the rational square \(B_{\alpha}^{2}\). Comparing it with squared powers of two selects \(\epsilon _{\alpha}\) exactly, with a factor at most two if desired and therefore within the permitted factor four. This avoids decisions based on numerical logarithms or square-root approximations. The logarithms of the sizes and denominators of these rational expressions are polynomial in \(\delta ,m\) and their encoding lengths, hence in \(B\). The same is true of \(w_{\alpha}\) and \(n_{Z}\).

The hook-content spaces, singular value decompositions, Haar averages and Caratheodory points were used to prove inequalities. None is an unpriced algorithmic output. In particular there is no claim that numerical quadrature, sampling a unitary orbit, or expanding an ambient tensor of exponential size is part of the construction. No bit bound for a future sampled or improved form is inferred from these bounds; that must be supplied by the algorithm producing it.

## 11. Tensor estimates used in rounding

The exact chart kernel now has its hook-content coefficients. It yields the tensor rank and nuclear estimates (4), which yield finite common norming sets for each component. The elementary integral comparison maps turn those estimates into a filtered space of forms with genuine \(O\)-valued correction maps. The explicit weights satisfy (20) under \(m\ge 2^{\delta ^{2}}\), and the low-component and even-column maps satisfy (24), (26) and (28).

The uniform cardinality and norm bounds on the finite sets enter the rounding procedure in Chapter 23. That chapter accounts for its success probability and the heights of all sampled forms.

## 12. Provenance

This chapter develops the complete operative arguments of Sections 21.2–21.5 of the primary Quasi-polynomial quantum algorithms for lattices. It also states the exact filtered-space interface from Definition 19.4, the weighted-sum target (16.5), and the power-of-two convention used in (19). The kernel calculation adds an explicit derivation of the source's dual Cauchy and hook-content identity; the predecessor supplies the actual flag lattices, normalized maps, tensor-square decomposition and flag-power converse.

The [primary paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) is pinned at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. The readable extraction used for this development has \(SHA-256\) bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729. The immediate predecessor is [Integral Pieri maps and equations for flag powers](INTEGRAL_PIERI_MAPS_AND_FLAG_POWER_EQUATIONS.md); its independently reviewed source has \(SHA-256\) 85510dbe157793089cc266037f3b7f04ebd79dcb9df602def4ab49251d1344c4.
