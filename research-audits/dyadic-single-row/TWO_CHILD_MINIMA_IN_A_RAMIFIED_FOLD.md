# Recovering a ramified conductor minimum from two child minima

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), \(n=2d\ge4\) dyadic, \(\zeta=\zeta_{2n}\), \(E=\mathbb Q(\eta)\) with \(\eta=\zeta^2\), and \(S=O_E\). Write \(\tau\zeta=-\zeta\). Give a unary \(O_K\)-ideal \(I\) the squared norm \(\operatorname{av}_K(\alpha x\bar x)\) with \(\alpha\) totally positive; \(\operatorname{av}\) denotes normalized trace. The input condition is an actual ideal identity \(I=v(1-\zeta)A O_K\), where \(A\) is a fractional \(S\)-ideal. For a specified \(v\), including \(v=1\), compute the projection \(A\) to the constant \(E\)-coordinate of \(v^{-1}I\) and verify this identity by ordinary Hermite normal form.

In this chart, write \(x=v(a+\zeta b)\). The exact membership rule and squared cost are
\[
 \begin{split}
  &a,b\in A,\quad a+b\in N=(1-\eta)A,\\
  &J(a,b)=Q(a)+Q(b)+2\langle a,pb\rangle_Q, \qquad
          Q(a)=\operatorname{av}_E(\alpha_0a\bar a),\\
  &h=\alpha v\bar v,\quad
   \alpha_0=(h+\tau h)/2,\qquad p=\zeta(h-\tau h)/(2\alpha_0).
 \end{split}                                                     \tag{1}
\]
Here \(p\in E\), \(A/N\cong\mathbb F_2\), and \(\rho=\max_{\sigma:E\hookrightarrow\mathbb C}|\sigma p|<1\). Multiplication by \(p\) has \(Q\)-operator norm \(\rho\). The two possible parity pairs in (1) are even/even and odd/odd. The preceding conductor-fold algorithm covers the answer using a pure child and up to \(2d\) distinct cancellation directions when the coefficient one-norm of \(p\) is at most one. The test below uses two homogeneous unary calls over \(S\) and compares relative rotations in the full metric. [Conductor fold and the root convex hull](../../CONDUCTOR_FOLD.md)

## A certificate computed from the two child outputs

Compute \(\nu=\mu_Q(A)\) with witness \(u\), and \(\kappa=\mu_Q(N)\) with a witness giving a pure parent of cost \(\kappa\). One has \(\nu\le\kappa\le2\nu\), since \(1-i\in(1-\eta)S\) and multiplication by \(1-i\) doubles squared energy. Every mixed pair costs at least \((1-\rho)(Q(a)+Q(b))\). If \(2(1-\rho)\nu\ge\kappa\), return the pure witness.

For the following test take \(u\notin N\); this is automatic if \(\nu<\kappa\). Otherwise the test can decline. All pairs \((u,\epsilon u)\) with \(\epsilon\in\langle\eta\rangle\) are feasible in (1). Compute a witness attaining
\[
       B_0=\min\bigl\{\kappa,\;
                 2\nu+2\min_{\epsilon\in\langle\eta\rangle}
                    \langle u,p\epsilon u\rangle_Q\bigr\}.       \tag{2}
\]
Require \(2(1-\rho)\kappa\ge B_0\); this is automatic at \(\rho\le1/2\). Every even/even pair with two nonzero components then costs at least \(B_0\).

Clear a common rational grade denominator. Let \(\Delta>0\) generate the additive group of differences \(Q(u+y)-\nu\) for \(y\in N\), using the original grade units after scaling back. From an ordinary basis \(n_1,\ldots,n_d\) of \(N\), compute it by taking the gcd of
\[
 Q(n_i)+2\langle u,n_i\rangle_Q,\qquad
 2Q(n_i),\qquad 2\langle n_i,n_j\rangle_Q\quad(i<j).
\]
Indeed the integer-valued polynomial \(Q(u+\sum_i z_i n_i)-\nu\) has exactly these coefficients in \(z_i,\binom{z_i}{2},z_i z_j\), and finite differences of its values recover every coefficient. Each odd component of a pair through \(B_0\) has grade at most \(B_0/(1-\rho)-\nu\), since its partner costs at least \(\nu\) in \(Q\). Consequently such a component has grade at most
\[
 U=\nu+\Delta\left\lfloor\frac{B_0/(1-\rho)-2\nu}{\Delta}\right\rfloor .
 \tag{3}
\]
If \(U<\nu\), return the witness (2). Otherwise put \(b_0=(U-\kappa/2)/\nu\). The following test certifies that (2) is the exact parent minimum:
\[
                         (2d-1)b_0^2<1 .                         \tag{4}
\]

To prove this, take two odd vectors \(a,b\) through \(U\) with \(a\ne\pm b\). Both \(a-b,a+b\) are nonzero in \(N\), so
\[
 \frac{|\langle a,b\rangle_Q|}{\sqrt{Q(a)Q(b)}}\le
                  \frac{Q(a)+Q(b)-\kappa}{2\sqrt{Q(a)Q(b)}}
                  \le b_0.
\]
If there were two distinct signed rotation orbits in this ball, they would give \(2d\) unit vectors after quotienting each orbit by its two signs and normalizing. The displayed bound also excludes parallel vectors of different lengths under (4). For \(M=2d\) unit vectors in real dimension \(d\), the Gram matrix has rank at most \(d\) and trace \(M\). Its squared Frobenius norm is at least \(M^2/d\), forcing some off-diagonal square at least \(1/(2d-1)\). This contradicts (4). Each orbit has exactly \(d\) sign pairs because a nonzero field element has trivial stabilizer under scalar multiplication. The only possible odd components are therefore the signed rotations of \(u\). A common rotation preserves the whole objective, and (2) checks every relative rotation. This proves the certificate, including ties with a pure word. [Welch's correlation bound](https://doi.org/10.1109/TIT.1974.1055219)

For example, every such ramified chart passes if \(2\rho\sqrt{2d-1}<1-\rho\). Indeed in the remaining branch \(\kappa>2(1-\rho)\nu>\nu\), \(B_0\le\kappa\), and (3) gives \(b_0\le2\rho/(1-\rho)\), even before using the grade spacing. The actual test can allow larger \(\rho\).

All arithmetic outside the two calls takes deterministic polynomial bit time. The spectral radius follows by comparing the real roots of the characteristic polynomial of multiplication by \(p\bar p\), or one may use a certified rational upper bound on \(\rho\) in all tests. The floors and strict comparisons involve a single positive algebraic root of polynomial degree and height. On a split chart \(I=v A O_K\) the familiar direct-sum bound \(\rho\le1/2\) gives a pure minimum via one call on \(A\). If each reached node admits one of these certified folds down to degree two, at most \(2^{\log_2(n/2)+1}-1\) nodes suffice, followed by ordinary plane reduction. In charts inherited from the initial \(v\), the ideal sandwich \(M O_K\subset v^{-1}I\subset D^{-1}O_K\) projects to the same sandwich in the lower field; replacing \(A\) by \(N\) increases its lower multiplier by at most two. The product of these increases is at most \(n\). The weights in subsequent calls are normalized relative traces of the initial \(h\). These facts bound the normal forms and rational Grams polynomially in input bits. A recursive solver can return a certified word or decline within that budget. Additional proposed charts require their own acquisition and height cost. [Direct-sum metric test](../../ARTIFICIAL_SYMMETRY_CUTS.md) · [Ideal-chart recognition and transport](../../CONDUCTOR_FOLD.md)

## A dense relative weight and the large-coupling boundary

Take \(A=S\), \(\alpha_0=1\). Then \(\nu=1,\kappa=2,\Delta=2\). Odd vectors have odd coefficient energy, and the signed axes attain grade one. For any \(p\ne0\) with \(p=\eta\bar p\) and \(\rho\le1/2\), the weight \(h=1+p/\zeta\) is totally positive and realizes (1). Now \(B_0=2-2\max_j|p_j|<2\) in the coefficient basis, and (3) gives \(U=1\). Thus the exact minimum on \((1-\zeta)O_K\) is \(2-2\max_j|p_j|\). Common rational scaling gives an integral Gram if desired.

These relative weights can have coefficient one-norm growing as \(\sqrt d\). For dyadic \(\ell=d/4\ge2\), take a signed Rudin–Shapiro polynomial \(P_\ell\) of length \(\ell\), put \(A_0(\eta)=\eta^2P_\ell(\eta)\), and set
\[
            p=\frac{A_0+\eta\bar A_0}{4\lceil\sqrt{2\ell}\rceil}.
\]
For the complementary recursion \(P_{2\ell}=P_\ell+X^\ell Q_\ell,\ Q_{2\ell}=P_\ell-X^\ell Q_\ell\), started at \(1,1\), the two squared moduli sum to \(2\ell\) at length \(\ell\) on the unit circle. Thus \(\rho\le1/2\). The two coefficient supports in the numerator are disjoint, so \(\|p\|_1=2\ell/(4\lceil\sqrt{2\ell}\rceil)\). Parseval also gives \(\rho\ge\sqrt{2\ell}/(4\lceil\sqrt{2\ell}\rceil)\). This mixed minimum passes the grade-spacing test even where both the coefficient convex hull and the dimension-dependent small-\(\rho\) sufficient bound fail. [Rudin–Shapiro complementary polynomials](https://link.springer.com/article/10.1007/s40315-026-00620-y)

An exact quartic case shows why the two child orbits alone do not always suffice. Take \(\zeta=\zeta_8\), \(E=\mathbb Q(i)\), \(A=\mathbb Z[i]\), \(I=(1-\zeta)O_K\), and \(h=10+7\sqrt2\). The two real conjugates are positive. Then \(Q=10|\cdot|^2\), \(p=7(1+i)/10\), and the pure minimum is \(20\). Pairs of signed Gaussian units have grade at least \(6\). The odd components \(a=-1-2i,\ b=2+i\) have full grade \(10(5+5)-14\cdot7=2\). Every grade is an even integer by (1), so this is an actual shortest word.

Finally, on unrestricted unary ideals the supplied weight can be exactly one after a deterministic polynomial-time reduction from any invariant metric. A small odd component by itself therefore leaves the general unary minimum problem intact. The two-child result uses the verified ideal identity, the physical grade spacing and the available lower-degree minima. [Same-rank coefficient reduction](../../COEFFICIENT_REDUCTION.md)
