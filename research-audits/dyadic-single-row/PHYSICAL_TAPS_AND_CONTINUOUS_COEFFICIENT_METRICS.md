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
