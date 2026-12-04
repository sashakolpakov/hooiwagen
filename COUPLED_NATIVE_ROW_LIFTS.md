# Lifting a projective row that couples conductor components

Let \(F=\mathbb Q(Y)\), \(S=\mathbb Z[Y]\), with \(Y\) of order \(2m\) and \(m\) a power of two. Use the Euclidean norm of the integral power-basis coefficients, summed across slots. At distinct completely split prime ideals \(\mathfrak q_i\) of \(S\), suppose the input supplies projective rows \(\ell_i\), each a one-dimensional subspace of \((S/\mathfrak q_i)^r\). This includes different roots of one rational prime. Put

\[
 I=\prod_i\mathfrak q_i,\qquad D=(N I)^{1/m}.
\]

Two separate bounds give an exact conductor equation. If some nonzero integral row \(u\) has length at most \(H\) and \(u\bmod\mathfrak q_i\in\ell_i\) at every site, then **\(D>H^2\)** suffices to recover its \(F\)-line. If a physical vector \(a\in S^r\) of squared length at most \(B\) is perpendicular to these rows at the corresponding sites, then **\(D>H\sqrt B\)** gives the exact equation \(u\cdot a=0\) in \(F\). Here the dot is the ordinary bilinear row applied to a column. For one degree-one site over \(p\), \(D=p^{1/m}\). For \(h\) distinct sites over the same \(p\), \(D=p^{h/m}\). One physical word and one short row must meet all the selected conditions.

## Finding the row line

Construct the \(S\)-module \(L=\{v\in S^r:v\bmod\mathfrak q_i\in\ell_i\ \forall i\}\) by integral normal form. Compute its canonical lattice filtration and its first nonzero term \(T\). The first term has the least normalized determinant of the lattice and is invariant under the isometry \(Y\). Its rational span is therefore an \(F\)-space. The quantum canonical-filtration and certificate algorithm is quasipolynomial in the ring degree for fixed or polylogarithmic module rank, with polynomial dependence on the written input size at fixed rank. [Canonical filtration, Theorem A and Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

Every sublattice \(U\subseteq L\) of real rank \(mt\) spanning an \(F\)-space of dimension \(t\) satisfies

\[
 \operatorname{covol}(U)\ \ge\ (NI)^{t-1}.
\]

Indeed, choose \(t\) of the original slots whose coordinate projection is injective on the span. Orthogonal projection cannot increase volume. In \(S^t\) the projected congruence at each site allows dimension at most one over the residue field, so CRT gives index at least \((NI)^{t-1}\). The reference power-basis covolume of \(S^t\) is one.

The \(m\) rotations of \(u\) are independent and have lengths at most \(H\). Thus \(\operatorname{nd}(T)\le H\). If \(t\ge2\), the bound above gives \(\operatorname{nd}(T)\ge D^{1-1/t}\ge\sqrt D>H\). Hence \(T\) spans a line. If this line differed from \(Fu\), adjoining the rotation lattice of \(u\) to \(T\) would give a rank-two \(F\)-space with lattice covolume at most \(H^{2m}<NI\) by the Gram determinant inequality. This proves the line recovery. Any nonzero basis row of \(T\) writes down its equation; its own length need not be at most \(H\).

## Applying the row to the unknown word

For the promised short \(u\), the scalar \(u\cdot a\) belongs to \(I\). At every complex embedding use Cauchy–Schwarz and then take geometric means. Power-basis Parseval and AM–GM give

\[
 |N_F(u\cdot a)|^{1/m}\le \|u\|\,\|a\|\le H\sqrt B .
\]

A nonzero element of \(I\) would have absolute norm at least \(NI\).

For two slots the same word supplies its own height bound. If \((a_1,a_2)\ne0\) satisfies every local row, \(u=(a_2,-a_1)\) belongs to \(L\) and has the same length. At a site where the physical pair reduces to zero, its rotated pair also reduces to zero. Else the annihilator is exactly the given projective row. Hence \(D>B\) recovers the field line of the physical pair using only the promise of simultaneous agreement. For more slots the annihilator of a nonzero word has dimension greater than one and this particular argument no longer specifies the listed row.

The computed line also has an input-checkable test without exhibiting any short integral row. Whenever \(T\) spans a line, compute \(h_T=\operatorname{covol}(T)^{1/m}\) exactly by its Gram determinant. If \(h_T\sqrt B<D\), its equation holds for **every** bounded physical vector perpendicular to the selected local rows. To see this, if \(v\mapsto v\cdot a\) were nonzero on the line, it would inject \(T\) into \(I\). On each complex embedding its operator norm on that line is at most \(\|\sigma(a)\|_2\). The real volume multiplier is bounded by the product over all \(m\) embeddings, counting both members of each conjugate pair. The common power-basis Fourier normalization cancels between source and image. Therefore its image has covolume at most \(\operatorname{covol}(T)\|a\|^m<NI\), contradicting containment in \(I\). Comparing powers of rational Gram determinants implements the strict test. In particular the test succeeds on the stated short-row branch.

For an affine physical equation include the physical coordinate one and use \(B+1\) in place of \(B\). Intersect each certified equation with the original native congruence by HNF. Equality on a branch requires the physical word to satisfy that branch's local rows; a row certificate by itself does not certify this coverage. If there are at most \(L_0\) candidate rows at each of \(M\) sites, testing \(h\) sites requires at most \(\binom Mh L_0^h\) filtration calls, including failed choices. Quasipolynomial menus and \(h=\operatorname{polylog} n\) keep this count quasipolynomial. What remains is to supply enough compatible local projective rows with a common low-determinant lift for one genuine minimum and to account for the continuation on their exact solution space. The original native row alone supplies only its own site. [Component readout and native transfer](INDEPENDENT_NATIVE_HALF_SITES.md)

There is a concrete height restriction at that original site. Write \(Y=X^d\), \(d\ge2\), and let the original prime be defined by \(X\mapsto\omega\). Its projective row on the \(d\) components is \([1:\omega:\cdots:\omega^{d-1}]\) at \(Y=\omega^d\). Any integral lift \(u=(u_i)_{i<d}\) reducing to a nonzero multiple has \(d\) nonzero original native words \(u_{i+1}-Xu_i\), with \(u_d=Yu_0\). Their two slots are orthogonal, so their energies sum to \(2\|u\|^2\). In particular \(\|u\|^2\ge d\mu(P)/2\); a written lift yields an actual native word of energy at most \(2\|u\|^2/d\). If the lift reduces to zero instead, any nonzero component belongs to the lower prime and has squared length at least \(p^{2/m}\) by its field norm. This excludes a zero reduction under the one-site bound \(p^{1/m}>H^2\) for \(H\ge1\).

In fact a collection made entirely of geometric rows \([1:\xi_i:\cdots:\xi_i^{d-1}]\) at sites \(Y=\xi_i^d\) has full first filtration term, regardless of how many sites are named. The coefficient isometry
\[
 U(u_0,\ldots,u_{d-1})=(u_1,\ldots,u_{d-1},Yu_0)
\]
acts by \(\xi_i\) on each listed line, so it preserves \(L\). Assume \(md\) is a power of two as in the conductor tower. Then \(U^{md}=-1\), and \(Z^{md}+1\) is irreducible of degree \(md=\dim_{\mathbb Q} S^d\otimes\mathbb Q\). Its only rational invariant subspaces are zero and the full space. The canonical first term is primitive and \(U\)-invariant, so it equals \(L\). Its normalized determinant is \(D^{(d-1)/d}\) by exact CRT index. This is at least \(\sqrt D\), so these local rows alone never meet the line-recovery criterion. A projective row with different coefficient ratios can break this symmetry.
