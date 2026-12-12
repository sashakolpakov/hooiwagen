# Exact rank-one SVP past the binary Bombieri bound

Let \(n\) be the power-of-two ring degree, \(G\) the invariant integral Gram matrix of a rank-one lattice, \(g=(\det G)^{1/n}\), and \(\mu\) its minimum squared length. Set

\[
                     c_*=\sqrt e\,\exp(2^{-40}).
\]

**Theorem.** For every fixed rational \(c<c_*\), threshold search at \(B\le c g\) and exact SVP under the promise \(\mu\le cg\) take quasipolynomial quantum time in the full input length. We assume \(c>0\). This gives a strict, small increase over the pure binary-form guarantee. The improvement uses the scalar isometry on a rank-one input and holds for nonfree modules. [Pure binary-form algorithm](BINARY_FORM_DESCENT.md)

## A form depending on \(x\) and its conjugate

At a field edge \(K/F\), let \([K:\mathbb Q]=2m>2\), \(O=\mathcal O_F\), and \(Jx=\zeta x\). The actual input lattice \(L\) has rank two over \(O\). In \(F\)-coordinates \(J^2=\eta I\), where \(\eta=\zeta^2\), and \(J\) is unitary in every embedding's input Hermitian metric. Use the integral mixed-form module

\[
  M_h=\operatorname{Sym}^h_O(L^\vee)\otimes_O
           \overline{\operatorname{Sym}^h_O(L^\vee)},\qquad
  N=(h+1)^2 .
\]

Its elements \(P(X,Y)\) have bidegree \((h,h)\), with \(P(x,\bar x)\in O\) on \(L\). At each embedding use the squared norm \(N\int_{S^3}|P(v,\bar v)|^2\,dv\) on the input Hermitian unit sphere, with probability measure. Average over all \(m\) embeddings. Evaluation on a unit vector has norm at most one. Indeed the restriction is injective by homogeneity and Zariski density of \((v,\bar v)\). The sum of squared values of an orthonormal basis for the unscaled sphere metric is constant by unitary invariance and integrates to \(N\). Thus

\[
 P(x,\bar x)\ne0\quad\Longrightarrow\quad
 1\le|N_{F/\mathbb Q}P(x,\bar x)|^{2/m}\le\|P\|^2q(x)^{2h}.       \tag{1}
\]

In standard coordinates put \(D_h=\det(\text{scaled sphere Gram})\) in the ordinary monomial basis. To compute it, parameterize the sphere by \(t=|v_1|^2\), uniform on \([0,1]\), and the relative phase. The phase splits the unscaled Gram into blocks indexed by the difference \(k\) of the holomorphic and antiholomorphic monomial indices. In block \(k\) use the weight \(t^{|k|}(1-t)^{|k|}\). Its basis \(t^j(1-t)^{h-|k|-j}\) is unitriangular with respect to monomials. For \(a=|k|+\ell\) the monic orthogonal polynomial of degree \(\ell\) has squared norm

\[
 \nu_{k,\ell}=\big[(2a+1)\tbinom{2a}{a}\tbinom{2a}{\ell}\big]^{-1}.
\]

Differentiate \(t^a(1-t)^a\) exactly \(\ell\) times and divide by the weight. Its leading coefficient has absolute value \(\ell!\binom{2a}{\ell}\). Integrating by parts \(\ell\) times gives the claimed monic norm. Taking the product of these norms gives

\[
 D_h=N^N\prod_{a=0}^h\left[
   \big((2a+1)\tbinom{2a}{a}\big)^{-(2a+1)}
   \prod_{j=0}^{2a}\tbinom{2a}{j}^{-1}\right],
 \qquad
 \frac{\log D_h}{N}=-2h\log C+O(\log(h+2)),\quad C=(4e)^{1/3}.
\]

Indeed \(\log\binom{2a}{a}=2a\log2+O(\log(a+2))\), and the mean over \(j\) of \(\log\binom{2a}{j}\) is \(a+O(\log(a+2))\) by binary entropy. The weights of the blocks in the last sum are \(2a+1\).

Under a change of input Gram \(H\), the local determinant acquires the factor \((\det H)^{-hN}\). In a pseudo-basis \(Iu\oplus J_0v\), the coefficient ideal at indices \(i,j\) is \(I^{-(h-i)}J_0^{-i}\bar I^{-(h-j)}\bar J_0^{-j}\). Hence

\[
 \operatorname{nd}(M_h)^2=g^{-2h}D_h^{1/N},\qquad
 B^{2h}\|P\|^2\le (16mN)^2 (B/g)^{2h}D_h^{1/N}                 \tag{2}
\]

for a nonzero form supplied by the released short-vector algorithm. The trace Gram is rational. The sphere moment of \(2h\) linear factors and \(2h\) conjugate factors is the sum of products of paired dual Hermitian forms over the \((2h)!\) matchings, divided by \((2h+1)!\). This follows from the standard complex Gaussian moment formula and radial integration, or by polarization of the monomial integrals above. The module has the scalar action on its coefficients. [Pinned Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L426)

## Factors of small multiplicity

The key operation keeps \(Y\) fixed. Define the integral coefficient

\[
 T_rP=[u^r]P((I+uJ)X,Y).
\]

For \(1\le r\le h\), \(\|T_r\|\le(18h/r)^r\) in the sphere metric. To see this, at one embedding put \(D_A P=\partial_XP\cdot AX\) for unitary \(A\). The spherical-harmonic degrees of the diagonal restriction are at most \(2h\), so its spherical gradient has \(L^2\) norm at most \(\sqrt{2h(2h+2)}\|P\|_2\), by the spherical Laplacian eigenvalues \(\ell(\ell+2)\). Its radial derivative is \(2hP\). The Wirtinger derivative \(D_A\) is half the combination of real derivatives in directions \(AX\) and \(iAX\) that cancels the \(Y\)-derivative. Thus \(\|D_A\|\le 5h\). This bound also holds for every \(A=J^k\). Exponentiating \(D_{\log(I+uJ)}\) bounds the substitution operator by \((1-|u|)^{-5h}\) for \(|u|<1\). Cauchy's estimate at \(|u|=r/(5h+r)\) proves the asserted bound. Integrality follows by expansion of the original linear factors, without divisions by factorials.

Take \(h\) a multiple of \(32\). For \(r\le h/32\) the squared loss is at most \(576^{h/16}\). Since

\[
              2\log(C/c_*)>\frac{\log576}{16},
\]

one can choose \(h=O(\log(m+2))\) so that the right side of (2) times this loss is strictly below one. The finite sufficient inequality uses only rational determinant powers when \(c\) is rational. By (1), \(P\) and each of these \(T_rP\) vanish on all feasible \(x\).

Factor \(P\) over \(F\). Each factor is bihomogeneous. A pure \(X\)- or \(Y\)-factor gives its rational projective roots by ordinary factorization, conjugating back in the \(Y\) case. For a genuinely mixed irreducible factor \(H\) of multiplicity \(r\), write \(P=H^r U\). Then

\[
                    T_rP\equiv(D_JH)^r U\pmod H.                 \tag{3}
\]

Here \(H\nmid D_JH\). Divisibility would imply that \(H\) is an eigenvector of \(D_J\) since the bidegree is preserved. Over \(K\), \(J\) has eigenvalues \(\zeta,-\zeta\), so the holomorphic monomials of any fixed degree \(s\) have distinct eigenvalues \((2i-s)\zeta\). An eigenvector therefore factors as an \(X\)-monomial times a polynomial in \(Y\). The coefficient matrix has rank one, which descends to \(F\) and contradicts mixed irreducibility. Thus (3) is nonzero modulo \(H\).

For \(r\le h/32\), \(H=0\) and \(T_rP=0\) have no common curve on \(\mathbb P^1\times\mathbb P^1\). Their intersection has degree at most \(2h^2\). Take resultants in the ordinary affine charts, factor in \(F\), include points at infinity and keep the rational \(X\)-directions. Extra directions can be checked on the original lattice. [Number-field factorization](https://ir.cwi.nl/pub/2521/2521D.pdf) · [Multiplicity identity in Lean](../formalization/MixedFormDescent.lean)

## Factors of high multiplicity

If \(r>h/32\), the total degree of \(H\) is at most \(s=64\). At each embedding, \(H(v,\bar v)\) has positive supremum \(M_\sigma\) on the unit sphere. Restricted to a great circle it is a trigonometric polynomial of degree at most \(s\), so its derivative has modulus at most \(s M_\sigma\) by Bernstein's inequality. A fixed net of mesh \(1/(16s)\) and certified evaluations give a pole with value at least \(3M_\sigma/4\). The absolute value is invariant under phase rotations. Every zero has projective angle at least \(1/(4s)\) to the pole. In coordinates with the pole on the first axis, every zero therefore satisfies \(t=|v_1|^2\le a=1-\delta\) for \(\delta=2^{-18}=1/(64s^2)\). Choose conjugate poles at conjugate embeddings. [Bernstein inequality for trigonometric polynomials](https://doi.org/10.1017/S1446788700022485)

On this factor use an ordinary holomorphic degree-\(d\) integral form \(A\). In pole coordinates assign its coefficient on \(X_1^j X_2^{d-j}\) squared weight

\[
 w_j=(d+1)\max_{0\le t\le a}t^j(1-t)^{d-j}.
\]

Cauchy–Schwarz bounds squared evaluation by this norm on every unit vector with \(t\le a\). Putting \(t=\min(j/d,a)\) in the weight and summing the entropy gives

\[
 \operatorname{nd}(M_d)^2=g^{-d}\left(\prod_j w_j\right)^{1/(d+1)},
 \qquad
 -\frac{\sum_j\log w_j}{d(d+1)}
 =\frac12+\Delta_\delta+O_\delta(\log(d+2)/d).
\]

Here \(\Delta_\delta\) is the integral from \(a\) to \(1\) of the binary relative entropy \(u\log(u/a)+(1-u)\log((1-u)/(1-a))\). Direct integration gives \(\Delta_\delta=-(\log(1-\delta)+\delta)/2\ge\delta^2/4=2^{-38}\).

Only the coefficient Gram needs to be realized over \(F\). Transform each embedding's diagonal weight matrix back to input coordinates. Approximate the resulting conjugate-compatible Hermitian family in the cyclotomic power basis by inverse Fourier transformation, Hermitian symmetrization and rational rounding. Relative approximation followed by upward scaling gives \(G_\sigma\preceq\widetilde G_\sigma\preceq2G_\sigma\) at every embedding. This multiplies the squared normalized determinant by at most two and preserves the local evaluation inequality. For precision, \(w_j\ge(d+1)2^{-d}\) by testing \(t=1/2\). The logarithmic condition number of the degree-\(d\) change of coordinates is polynomial in \(d\), \(m\), and the local input bit length, by the singular value bounds on the two-dimensional input Gram. The polynomial \(H\) has bounded degree, so equivalence of its coefficient and sphere-sup norms, algebraic coefficient separation, and the same chart bounds allow certified selection on the fixed net at polynomial bit precision.

Since \(c_*<\exp(1/2+\Delta_\delta)\), take \(d=O(\log(m+2))\) and use Theorem B(b) on this rational Gram. The resulting \(A\ne0\) satisfies \(B^d\|A\|^2<1\). The field-norm argument applies on \(H=0\) at all embeddings. Thus the feasible vectors on this entire factor lie on at most \(d\) rational lines, obtained by factoring \(A\).

## Total cost and scope

Every feasible vector occurs on a factor of \(P\). Each factor produces finitely many lower-field lines, with a total polynomial in \(h+d\). Intersect each line with the actual \(L\), retain the original metric and recurse. Semistability of the rank-one parent gives \(g(L\cap V)\ge g(L)\), so the same bounded-ratio hypothesis holds through all \(\log_2 n\) levels. Use \(B=\lfloor c g\rfloor\) for ordinary optimization, and minimize on the surviving leaves. A supplied coset restricts by exact lattice intersection.

The largest auxiliary ring rank is \((h+1)^2=O(\log^2 n)\). Generating the two symmetric powers and computing the Gram from coordinate products and sphere moments take quasipolynomial time. Factoring uses a fixed number of variables. The number of nodes is \(\exp(O(\log n\log\log(n+2)))\). Refresh retained integral child bases and budget subroutine error as in binary-form descent. These bounds charge the calls at every node. The coefficient construction, analytic estimates, and total-cost proof are mathematical arguments. The Lean proof of (3) accepts the prime-ideal and first-derivative hypotheses explicitly.

The larger determinant base \(C=(4e)^{1/3}\) in (2) bounds the construction of a vanishing mixed form. The curve analysis establishes finite line recovery up to \(c_*\). Inputs with growing \(\mu/g\) remain on the critical path to the unrestricted conjecture.
