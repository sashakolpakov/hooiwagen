# Independent audit of the scalar graph at polynomial numerical modulus

The determinant-one score preserves the first-minimum decision gap in two physical tracks. Under the block-floor prime-supply hypothesis, Independent Set reduces to exact first-minimum decision in the coefficient metric on \(y=Hx\bmod QR\), with dyadic conductor, \(H=1\bmod 2R\), and \(Q=2^t\le n^{O_\epsilon(1)}\). The old block-floor prime is used to build the instance. The final graph modulus is a power of two. Reviewed primary SHA-256 312064adadf1048807e5946018743d87952a898a3556761a88926e8fcf99b7f6. [Scalar graph construction](SCALAR_GRAPH_HARDNESS.md) · [Prime-supply hypothesis](../lee-local-density/BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md)

## Checking all tags and grades

Use physical coordinates \(z=(x,y)\), where \(x=i+uy\), \(i\in I\), \(y\in I^{-1}\), and \(q_0(z)=\|x\|^2+a\|y\|^2\). Set \(h=d+a\). For \(n>20(Q_{\rm block}+l\lceil\log_2p\rceil)\), every \(y\in I^{-1}\setminus R\) satisfies \(\|y\|^2>5\) by the denominator-energy bound. Thus \(q_0(z)>h+1\) even when \(x\) is fractional. For integral \(y\), also \(x\in R\), the base grade is integral, and the primary tag screen leaves only root-tag floor words at grade \(h\) among nonzero vectors through that grade. An early rejection has a fixed NO output. [Free-basis and denominator audit](../lee-local-density/FREE_CANONICAL_BLOCK_FLOOR_AUDIT.md) · [Original tag screen](../lee-local-density/BLOCK_FLOOR_FIRST_MINIMUM_AUDIT.md)

Write \(N=\prod_{i=1}^3(1+\theta B_i)\), \(C_0=10(1+a)(1+|\mathcal E|+\|F\|_1)\), and \(v=\theta C_0\), with \(\theta=[4096C_0^2(h+1)]^{-1}\). All three \(B_i\) have square zero, trace zero and determinant zero, so \(\det N=1\) identically. Each has operator norm at most \(C_0\) in \(q_0\), by conjugating the two track weights by \(\operatorname{diag}(1,\sqrt a)\) and bounding convolution by the coefficient one-norm. Expansion gives

\[
 \|N-1-\theta\textstyle\sum B_i\|_{q_0}\le3v^2+v^3\le4v^2,\qquad
 \|N-1\|_{q_0}\le3v+3v^2+v^3\le4v .
\]

The linear energy term is \(\theta[D_1-2a\langle y,Ey\rangle]\). For \(y=\pm X^j\) every nonzero lag of \(E\) sends \(y\) to a different signed coordinate, giving \(\langle y,Ey\rangle=0\). This cancellation is needed only on the screened floor. The absolute remainder is at most \((2\cdot4+4^2)v^2 q_0(z)\).

Let \(q_1(z)=\|\operatorname{diag}(1,b')Nz\|^2\). Rounding \(\sqrt a\) upward as in the primary proof gives \(0\le b'^2-a\le\theta/[256(h+1)]\). On the floor the two error contributions, in units of \(\theta\), are bounded by \(24/4096\) and \((1+4v)^2/256\), whose sum is less than \(1/16\). On other grades use the global inequality \(q_1(z)\ge(1-4v)^2q_0(z)\). At \(q_0(z)\ge h+1\) it yields \(q_1(z)>h+3/4\). This excludes fractional tags and higher integral grades after the coordinate mixing.

Set \(T_0=h-\theta(Ws+b_*)+\theta/2\), with \(1\le b_*\le s\). Here \(0<T_0\le h+1\), since \(\|F\|_1=2Ws+s\). On a successful YES draw a floor word costs at most \(T_0-\theta/4\). On every NO draw every nonzero word costs at least \(T_0+\theta/4\). For floor words these follow from the one-unit separation of the original integer score and the \(\theta/16\) error. Missing completions can only remove floor words. The higher-grade bound already exceeds the NO boundary.

## Same rank and polynomial numerical modulus

The free parametrization \(P\) has determinant one. On the two free coordinates use \(A=\operatorname{diag}(1/\sqrt{b'},\sqrt{b'})NP\). Then \(\det A=1\) and \(\|Az\|^2=q_1(Pz)/b'\). This common real scaling is exact before rounding. The scalar square root is used to prescribe coefficients to finite precision. All final graph generators belong to \(R^2\).

The constant number of explicit factors is essential for pricing \(Q\). With \(J=U(1)L(-1)U(1)\), direct multiplication gives

\[
 U(-p)JU(-e/p)=
 \begin{pmatrix}p&1-e\\-1&e/p\end{pmatrix},
 \qquad L(-1)U(\theta E)L(1)=1+\theta B_1.
\]

The remaining factors consist of the shear by \(u\), the dyadic diagonal and its explicit inverse, the two elementary score shears and the scalar diagonal. Every coefficient and the coefficient one-norm of every entry are polynomial numerically in \(n\). For the dyadic diagonal one uses \(2(1-X^{Q_{\rm block}})^{-1}=\sum_{j=0}^{n/Q_{\rm block}-1}X^{jQ_{\rm block}}\). The odd idempotent is lifted with coefficients bounded by \(p\). The bound on \(\|A^{-1}\|\) follows either by reversing the explicit factors or by the determinant-one adjugate. Merging consecutive shears of the same type adds their parameters.

Approximate the shears of \(L(-1)A\) on the dyadic grid, then multiply by \(L(1)\). The adjacent odd-numerator condition costs at most one extra grid unit. Both \(\sqrt{b'}\) and its reciprocal are computable by certified rational intervals. They are bounded below by inverse polynomials. Thus polynomial numerical factor bounds, the fixed number \(m_0\) of factors, and the telescoping operator estimate give \(\|(\widehat A-A)A^{-1}\|<\eta=\theta/[100(h+1)]\) for \(k=O_\epsilon(\log n)\). The coefficient one-norm estimates include all \(n\) positions.

After multiplying by \(D=2^{km_0}\), the integral basis has determinant \(Q=D^2=n^{O_\epsilon(1)}\). The alternating triangular argument gives a unit pivot modulo \(Q\) and the two rows agree in \(R/2R\). The solved congruence has \(H=1\bmod 2R\), and the kernel and column module have the same index \(Q^n\). [Single-row graph audit](REDUCTION_AUDIT.md)

In energy units \(b'/Q\) times the integral graph energy, every YES witness under the preceding bound costs at most \((1+\eta)^2(T_0-\theta/4)<T_0-\theta/5\). Every NO vector costs at least \((1-\eta)^2(T_0+\theta/4)>T_0+\theta/5\), by monotonicity even for arbitrarily large energies. The integer cutoff is therefore \(\lfloor QT_0/b'\rfloor\). Its value and the centered coefficients of \(H\) are polynomial numerically in \(n\). At fixed \(\epsilon\), \(h=O_\epsilon(s)\), \(C_0=O_\epsilon(s^5)\), so the relative squared separation is at least a constant multiple of \(\theta/h=\Omega_\epsilon(s^{-12})\). This is a decision separation between YES and NO outputs.

The conditional uniform consequence concerns worst-case scalar graphs. At supplied admissible source parameters the construction is unconditional. The general reduction on arbitrary input rank or height gives a polynomial bound on the bit length of \(Q\). Here the polynomial bound on its value uses the explicit factors of the hardness instance. The finite two-track replay is a separate peer check and was not rerun for this proof audit.

## Padding to a prescribed relation between degree and modulus

The subsequent primary update, SHA-256 a9536da18b2ee233ac7737bcabb4fde9a707ee4f243ba3e251fe96529277d5af, adds a valid parameter extension. Enlarge \(k\) to at least \(\lceil\log_2 n\rceil\) before rounding, so \(n\le Q\le n^{O_\epsilon(1)}\). For any dyadic \(N\ge n\), put \(b=N/n\) and replace the multiplier by \(H(X^b)\) in \(R_N\). Write each track uniquely as \(\sum_{i<b}X^i z_i(X^b)\). The congruence holds exactly when it holds on each pair of \(R_n\) components, and coefficient squared costs add. The nonzero minimum is preserved, and every minimizer occupies a single component. Slopes in this padded family belong to the displayed embedded subring.

At fixed positive integer \(k_0\), \(N=Q^{k_0}\) has polynomial numerical size in the pre-padding degree. One can return the fixed rejection graph \(Q=2,H=1\) at degree \(2^{k_0}\) to obey the same degree equality on every output. For fixed \(0<\alpha<1\), choose an integer \(v\ge1/\alpha\) and \(N=2^{(\log_2Q)^v}\). This gives \(Q\le2^{(\log_2N)^\alpha}\) with quasipolynomial writing cost. Thus a quantum quasipolynomial optimizer in that regime has the same conditional complexity implication. The ordinary polynomial-time hardness reduction was verified for the first padding. At \(Q\le(\log N)^c\) the direct search through energy \(Q^2\) supplied by \((0,Q)\) is already quasipolynomial, since a word of squared coefficient norm at most \(Q^2\) is a sum of at most \(Q^2\) signed coordinate vectors.
