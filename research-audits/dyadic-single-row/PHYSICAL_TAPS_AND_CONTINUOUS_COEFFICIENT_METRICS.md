# A radius bound for integer-valued polynomials in arbitrary Galois conjugates

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), let \(I\) be a fractional \(O_K\)-ideal, and use \(q(x)=\operatorname{Tr}(\alpha x\bar x)/n\) with \(\alpha\) totally positive in the maximal real subfield. Write \(g=(NI)^{2/n}\operatorname{GM}(\alpha)\), counting both embeddings at each complex place. Consider a module of polynomials integral on every \(x\in I\), written in the monomials \(\chi_a(x)=\prod_{\delta\in\operatorname{Gal}(K/\mathbb Q)}\delta(x)^{a_\delta}\). The exponent vectors are nonnegative and identical ones are combined. Give the coefficient module any positive Hermitian metrics compatible under conjugation.

Let \(U\) be its first semistable lattice term, \(\lambda\) its squared normalized determinant scale, \(P\) its number of active monomials, and \(m\) their maximum total degree. An active monomial has coefficient functional nonzero on the field span of \(U\). Let \(E_B(U)\) be the maximum, over the entire real source ball \(q(x)\le B\), of the geometric mean of the squared operator norms of evaluation on \(U\) at the embeddings. The strict certificate \(\lambda E_B(U)<1\) implies, for \(m\ge1\) and absolute constants,

\[
          B/g\ \le\ (P+2)^{C_1}\exp\!\left(C_2P\log(2+m)/n\right).       \tag{1}
\]

Thus a quasipolynomial numerical degree and \(P=n^{o(1)}\) give \(B/g=n^{o(1)}\) as an upper bound on the certified radius. Certifying \(B\ge cng\) for fixed \(c>0\) at those degrees requires polynomially many active monomials, in the precise sense \(P\ge n^{\epsilon}\) for some absolute \(\epsilon>0\) and all sufficiently large \(n\). All Galois positions can occur, including conjugate pairs and dense relative norms. The source-side assumption is integrality on the whole ideal for coefficient divisibility and maximization over the continuous ball for the archimedean bound. [Local coefficient estimates](SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md) · [Binary quartic case](CONTINUOUS_METRICS_FOR_BINARY_QUARTIC_BANKS.md)

## The coefficient ideal

Choose a vertex \(a\) of the convex hull of the degree-\(m\) active exponent vectors. Its coefficient image \(J\) on \(U\) is a nonzero fractional ideal. Put \(I_a=\prod_\delta\delta(I)^{a_\delta}\). The local estimate gives an integral ideal \(\Delta_a\) with \(JI_a\Delta_a\subset O_K\). Its normalized log norm \(L_a=n^{-1}\log N\Delta_a\) admits each of the bounds

\[
\begin{split}
   L_a &\le C(P-1)(1+\sqrt m+m/n)\log(2+m),\\
   L_a &\le \log(m!)+m\log t ,
\end{split}                                                        \tag{2}
\]

where \(t\le\min(n,Pm)\) counts the distinct physical conjugates occurring on \(U\). One can take the stronger ideal bound separately at every place. For the first estimate, two colliding exponent vectors at an odd prime \(\ell\) have difference \((\ell-S)C\) for integral \(C\) on the Frobenius cycles. This bounds \(\ell\) in terms of both degree and the number of positions at which the vectors differ. For the second, ordinary integral finite differences and the inverse of a \(t\)-row cyclotomic Vandermonde matrix bound each coefficient directly. Both estimates apply to the active support because every polynomial in \(U\) takes integral values on \(I\). [Proof of both bounds](SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md)

At each embedding \(\eta\), let \(\kappa_\eta\) denote the squared norm of the chosen coefficient functional on \(U_\eta\). Its image with the quotient metric has squared scale \((NJ)^{2/n}/\operatorname{GM}\kappa_\eta\). By multiplicativity of covolumes and semistability of \(U\), this is at most \(\lambda\), with equality in rank one. Inclusion of ideals then gives

\[
             \lambda\operatorname{GM}\kappa_\eta
                    \ \ge\ (NI)^{-2m/n}\exp(-2L_a).                   \tag{3}
\]

## Evaluation with conjugate coordinates

For one embedding \(i\) in each conjugate pair draw independent uniform unit circle variables \(A_i,D_i\), and draw a further independent common unit circle variable \(z\). Use the real source point

\[
 x_i=\sqrt{B/\alpha_i}\,(A_i z+D_i z^{-1})/2,\qquad
 x_{\bar i}=\overline{x_i}.
\]

Every such point has \(q(x)\le B\). In the \(+1\) power of \(z\), the two physical components of this pair have phase factors \(A_i,\overline{D_i}\), respectively. These \(n\) phase factors are independent. This realizes the top homogeneous part on \(n\) independent circle variables while preserving the real-source conjugacy constraints.

At \(\eta\), choose a unit vector of coefficients attaining the functional norm \(\sqrt{\kappa_\eta}\). Its evaluation is a Laurent polynomial of \(z\) of highest possible exponent \(m\). The coefficient of \(z^m\) is the degree-\(m\) homogeneous part evaluated at those \(n\) independent phase factors, with each physical amplitude scaled by \(\sqrt{B/\alpha_i}/2\). Shorter monomials contribute zero to this coefficient. Multiplication by a power of \(z\) followed by the endpoint form of Jensen's inequality bounds the mean log modulus from below by the log modulus of this coefficient. It is a nonzero torus polynomial, since distinct monomials give distinct characters and the coefficient at \(a\) is nonzero.

An integral linear functional strictly exposing \(a\) exists because the finite support has integer coordinates. At embedding \(\eta\) use the corresponding permutation of this functional. Haar measure on the phase torus is preserved by multiplying each variable by a common uniform circle variable raised to its exposing weight. Jensen in that additional variable bounds the mean log modulus by the log modulus of its unique leading coefficient, now the monomial at \(a\). This argument also works for a singleton support. Logarithms of nonzero Laurent polynomials are integrable on the torus. Each embedding may choose its own test vector and exposing functional because the squared operator norm is evaluated separately there.

Summing these inequalities over embeddings and exponentiating, the maximum dominates the geometric mean of the squared endpoint coefficients. Each factor \(\delta(\alpha)\) has geometric mean \(\operatorname{GM}(\alpha)\). Consequently

\[
 E_B(U)\ge \operatorname{GM}\kappa_\eta
                   \big[B/(4\operatorname{GM}\alpha)\big]^m,\qquad
 \lambda E_B(U)\ge [B/(4g)]^m\exp(-2L_a).                           \tag{4}
\]

## Degree and support

For \(m\le(P+2)^4\), the second bound in (2), \(t\le Pm\), and \(\log(m!)\le m\log m\) give \(L_a/m=O(\log(P+2))\). For \(m>(P+2)^4\), the first bound gives

\[
 L_a/m=O\!\left(\log(P+2)+P\log(2+m)/n\right),
\]

since \(\log(2+m)/\sqrt m\) is decreasing beyond an absolute constant. Combining these with (4) proves (1). If \(m=0\), evaluation is the coefficient functional of a constant and integrality gives \(\lambda E_B(U)\ge1\) directly. For a bound on numerical degree \(m\le\exp((\log n)^c)\) with fixed \(c\), one can for example choose a fixed \(\epsilon<\min(1/2,1/(2C_1))\) in the high-radius conclusion.

This explains why computing every whole-ideal coefficient division can still leave the shortest word out of reach of this certificate. A relation obtained by another method can be used directly on the actual ideal when its variables have the required Frobenius structure. The resulting word-recovery algorithm charges empty residue classes as well as successful ones. The bound above leaves room for large supports and for certificates whose estimates use only affordable integral inputs. [Consecutive quartic-tag readout](FROBENIUS_READOUT_ON_THE_QUARTIC_VALUE_IDEAL.md) · [Dense norm and quartic readout](DENSE_NORM_AND_QUARTIC_RELATION_READOUT.md)

## Shifted floor quotients and the ordinary LLL determinant guarantee

A sharper estimate for arbitrary numbers of positions is \(L_a\le C(P-1)\sqrt m\). For a pair of columns take their nonzero exponent difference \(E\) and \(A=\|E\|_\infty\le m\). At an exceptional odd prime the carry equation \(E=(\ell-S)C\) gives \(\|C\|_\infty\le A/(\ell-1)\). At a coordinate with \(|E_i|=A\), the integer \(k=|C_i|\) lies between 1 and \(A\), and

\[
 |A-\ell k|\le A/(\ell-1),\qquad |A/k-\ell|\le\ell/(\ell-2).
\]

For \(\ell\ge5\), the prime is thus a member of one of the five translates by \(-2,\ldots,2\) of \(\mathcal S(A)=\{\lfloor A/h\rfloor:1\le h\le A\}\). These are distinct floor quotients, counted once each. The sum of the logs of the primes in these five sets is \(O(\sqrt A)\).

To see the latter estimate for a fixed shift \(j\), Yu and Wu count the elements of \(\mathcal S(A)\) in *any* class modulo \(d\) as \(2\sqrt A/d+O((A/d)^{1/3}\log A)\), uniformly through \(d\le A^{1/4}/(\log A)^{3/2}\). Apply the upper-bound Selberg sieve to the positive elements of \(\mathcal S(A)+j\) with density \(1/d\), level \(y=A^{1/40}\), and sieving primes through \(\sqrt y\). Removing the at most two nonpositive elements costs \(O(1)\) per divisibility count. The main term is \(O(\sqrt A/\log A)\) because the sieve sum includes every squarefree \(d<\sqrt y\) with weight \(1/\varphi(d)\) and is \(\gg\log y\). The error is \(O(y^3 A^{1/3}\log A)\) using the elementary bound \(|\lambda^+(d)|\le d^2\) for the upper-bound weights supported on \(d\le y\). This is \(o(\sqrt A/\log A)\). The small primes themselves add at most \(\sqrt y\) to the count. Multiplying by \(\log(A+2)\) proves the log-sum estimate, with finite small \(A\) absorbed by the constant. [Yu and Wu, equation (0.1)](https://arxiv.org/pdf/2112.14427) · [Selberg sieve, Theorem 13.1 and (13.2.6)](https://kskedlaya.org/ant/chap-selberg.html)

The excess odd-prime valuation over the first power costs at most \(\log(2m)\) per pair, and the normalized dyadic cost at most \(\log(2m)+2\log2\). These terms are \(O(\sqrt m)\). Equations (2) and (4) therefore admit the additional bounds

\[
 L_a\le C(P-1)\sqrt m,\qquad
 \log\big(B/(4g)\big)<2C(P-1)/\sqrt m.                              \tag{5}
\]

Consider a homogeneous bank of \(P\) columns and full ordinary coefficient rank \(nP\). Suppose one uses an a priori determinant guarantee of the form \(\exp(cnP)\,g(M)E_B(M)<1\) for fixed \(c>0\), such as the usual squared-length LLL guarantee with an exponential factor. Here \(g(M)\) is the squared normalized determinant scale in the original coefficient metric. Its first semistable scale \(\lambda\le g(M)\) and \(E_B(U)\le E_B(M)\). With \(m\) the common physical degree, (4) and (5) give

\[
 \log(B/(4g))< 2CP/\sqrt m-cnP/m\ \le\ C^2P/(cn).                 \tag{6}
\]

The last step maximizes the quadratic in \(1/\sqrt m\). At every physical degree, reaching \(c_0ng\) for fixed \(c_0>0\) via this guarantee requires \(P=\Omega(n\log n)\). This calculation charges the explicit approximation factor in the stated determinant test. A verifier that inspects the actual returned vector can succeed on additional inputs. Running LLL, finding a smaller submodule, or computing an exact slope have different success conditions.

## A bound independent of the number of columns at few positions

Fix all \(t\ge1\) physical Galois positions \(\delta_i\) on \(U\). Identify them with units modulo \(2n\). Let \(D=\{\delta_i\delta_j^{-1}:1\le i,j\le t\}\), including the identity. Put \(H=\lfloor\log_2(2m+1)\rfloor\), and let \(\mathcal C\) be the union of the classes \(u\bmod 2n\) such that \(u^h\in D\) for some \(1\le h\le H\). Write \(J=|\mathcal C|\). The kernel of the \(h\)-power map on the dyadic Galois group has at most \(2h\) elements, so \(1\le J\le\min(n,t^2H(H+1))\).

A collision between two distinct monomials of degree at most \(m\) on the semilocal residue units at an odd prime \(\ell\) requires

\[
           \ell^h\bmod 2n\in D\quad\text{and}\quad \ell^h\le2m+1
                       \quad\text{for some } h\ge1 .                   \tag{7}
\]

Indeed, take an occupied source Frobenius cycle of length \(f\) in the exponent difference. If (7) fails, every circular gap \(s\) between successive occupied positions satisfies \(\ell^s>2m+1\). For a singleton the gap is \(f\), giving the identity in \(D\). Rotate an occupied position to exponent zero and denote its nonzero coefficient by \(e_0\). With seam gap \(s\), the signed evaluation \(\sum_b e_b\ell^b\) has absolute value at most \(2m\ell^{f-s}<\ell^f-1\). A collision requires it to vanish modulo \(\ell^f-1\), hence as an integer. For multiple occupied terms this forces \(\ell^{s'}\mid e_0\) at the next gap \(s'\), although \(0<|e_0|\le2m<\ell^{s'}\). For a singleton the sum is \(e_0\ne0\). This proves (7). In particular, an exceptional prime satisfies \(\ell\le2m+1\) and its class belongs to \(\mathcal C\).

Outside those primes each competitor can be separated by a unit with a unit eigenvalue difference. The separation operators therefore give \(F_a I_a\) integral there for every column, regardless of their number. At an exceptional odd \(\ell\), instead apply the finite-difference bound (5) of the local paper once to the entire support. The cyclotomic Vandermonde denominators there are units, giving a cost per degree of at most \(v_\ell(m!)\log\ell/m\le\log\ell/(\ell-1)\). At two the same estimate gives a normalized cost per degree of at most \(\log2+\log t\). [Local operators and finite differences](SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md)

There are at most \(J\) candidate primes up to \(2n\). Their total weight \(\sum\log\ell/(\ell-1)\) is \(O(\log(2+J))\). For example, up to \((J+2)^2\) this follows by partial summation from Chebyshev's \(\sum_{\ell\le x}\log\ell=O(x)\); above it each of the at most \(J\) weights is \(O(\log(J+2)/(J+2)^2)\). In higher periods \(2nb<\ell\le2n(b+1)\), \(b\ge1\), each class contributes at most one integer of weight \(O(\log(2m+2)/(nb))\). Summing up to \(2m+1\) gives

\[
    L_a/m=O\!\left(1+\log t+\log(J+2)
                   +\frac{J\log^2(2m+2)}{n}\right).                  \tag{8}
\]

Consequently, if \(t\) and \(\log(2+m)\) are bounded by fixed powers of \(\log n\), a continuous whole-ideal certificate requires \(B/g\le(\log n)^{O(1)}\), **for arbitrary support size**. In particular, directly using every monomial in polylogarithmically many consecutive quartic conjugates still has this limitation: those variables involve at most twice as many physical positions. Equations obtained using arithmetic information restricted to the integral ball have a different premise. Variables with many physical positions, including suitably chosen relative norms, require their own analysis. [Dense norm calculation](DENSE_NORM_AND_QUARTIC_RELATION_READOUT.md)
