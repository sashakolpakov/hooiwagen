# An exact graph at one split place on the original physical ball

Let \(n\ge4\) be a growing dyadic degree and \(R=\mathbb Z[X]/(X^n+1)\). Lattices have the indicated positive inner products and isometric scalar mark. For an integral marked lattice \(L\) of fixed ring rank \(r\), take a bounded number of written integral \(R\)-linear maps \(\Phi_i:L\to M_i\), where the target lattices are positive integral marked modules of bounded rank. They can have different physical Grams. Suppose \(\|\Phi_i\|_{\rm op}\le n^A\) in these actual source and target metrics, for fixed \(A\). Fix a squared cap \(H\le Cn\). One random split rational prime with \(O_{r,C,A}(n)\) bits and **one** of its degree-one places \(P\) suffice: with failure probability \(e^{-\Omega(n)}\), simultaneously for every \(x\in L\) through \(H\) and every tested map,
\[
                       \Phi_i(x)\in PM_i\quad\Longleftrightarrow\quad
                       \Phi_i(x)=0.                                      \tag{1}
\]
Here a single place may impose several linear coordinates on \(M_i/PM_i\). One prime also works for a prescribed bank of up to \(2^{bn}\) such maps by enlarging its bit constant in terms of \(b\). The bank must be fixed independently of that prime. A fresh draw after an adaptive choice of a map gives the individual bound conditional on the earlier choices.

When \(L\) is integral unimodular, one can construct a single integral unimodular lattice \(Y\) at the **same cyclotomic degree** with a bounded number of additional ring tracks whose closed ball consists of \((x,0)\) for the literal common kernel through \(H\). Thus taking \(L=L_0\perp\bigperp_i M_i\) with all these lattices unimodular implements an actual graph \(y_i=T_i x\) by testing \(\Phi_i(x,(y_j))=y_i-T_i x\). The induced physical metric is precisely
\[
                         q_{L_0}(x)+\sum_i q_{M_i}(T_i x).                \tag{2}
\]
The maps \(T_i\) in this statement are arbitrary written integral \(R\)-linear maps of polynomial numerical physical operator norm. Cross terms between source coordinates inside \(T_i\) are allowed. A Gram presented as (2) is thereby implemented on the ball. The construction bounds the cost of producing a lattice, and makes no call to a theta evaluator.

## The number and height of false matches

Use any integer upper bound \(C\) for the cap ratio, increasing the constants harmlessly. For a source point \(z\) of squared grade at most \(H\), form the polynomial on the real source space
\[
            f_z(x)=\prod_{h=1}^{\lfloor 4H\rfloor}
                        \left(1-\frac{q_L(x-z)}h\right).
\]
The squared distance of two distinct source words in this ball is a positive integer at most \(4H\). Thus evaluation on all points of the ball makes these polynomials independent. They have degree at most \(2\lfloor4H\rfloor\) in \(rn\) coordinates, giving
\[
                   |L_{\le H}|\le\binom{rn+2\lfloor4H\rfloor}{rn}
                                      \le 2^{(r+8C)n}.                  \tag{3}
\]
This uses the original metric and does not bound any basis coefficient of an unknown word.

For a nonzero physical difference \(v=\Phi_i(x)\), let
\[
             h_M(v,v)=\sum_{j=0}^{n-1}\langle J_M^j v,v\rangle X^j .
\]
This is a nonzero totally positive algebraic integer in \(K^+\). Indeed \(h_M(y,z)\) defined with the same ordering is a Hermitian pairing, conjugate-linear in the first variable, whose constant coefficient is the physical inner product. On the field line \(Kv\) the positive quadratic form is the normalized trace of \(h_M(v,v)w\bar w\). Positive definiteness on its realification makes every real conjugate of \(h_M(v,v)\) positive, and its mean is \(q_M(v)\). If \(v\in PM_i\), its Hermitian self-pairing lies in \(P\bar P\). Therefore the rational prime below \(P\) divides its nonzero norm, bounded by
\[
                 |N_{K/\mathbb Q}h_M(v,v)|\le q_M(v)^n
                                          \le (Cn^{2A+1})^n.             \tag{4}
\]
Both the ideal implication and this bound hold in an oblique module basis, without a unitary ideal chart or a determinant assumption on \(M_i\).

Take \(X_0=2^{a n}\) with fixed integer \(a>r+8C+b+4\). A nonzero norm in (4) has at most \(n\log(\max(2,Cn^{2A+1}))/\log X_0\) rational prime divisors in \([X_0,2X_0]\). By Siegel–Walfisz for modulus \(2n=O(\log X_0)\), that interval contains \(\gg X_0/(n\log X_0)\) primes congruent to 1 modulo \(2n\). Combining (3), (4) and the bank size gives bad probability at most
\[
           O\!\left(n^2\log(\max(2,Cn^{2A+1}))
                      \,2^{(r+8C+b)n}/X_0\right).                      \tag{5}
\]
This excludes whole rational prime divisors, so any primitive root naming a place above a good prime works. Draw the prime uniformly by rejection in the progression with a verified primality test. The expected number of trials is \(O(\log X_0)\). A uniform nonzero residue raised to \((p-1)/(2n)\) has primitive \(2n\)-th power order with probability one half, tested by \(\omega^n=-1\). The place is \(P=(p,X-\omega)\). Nothing in this algorithm enumerates \(p\) field elements. Its expected cost is polynomial in \(n\) and the original bit length with fixed exponent, including rejected draws. Condition (1) is a high-probability guarantee, with no event test on a particular returned prime. [Split-prime sampling and normalized root supply](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md)

The same estimate applies to an affine map \(\Phi_i(x)-v_i\) for a written \(v_i\in M_i\) of polynomially bounded physical norm: replace the upper bound on \(\sqrt{q_M(\Phi_i(x))}\) by \(n^A\sqrt H+\sqrt{q_M(v_i)}\). A physically larger target with norm exceeding \(n^A\sqrt H\) already gives an empty exact equality through \(H\). A nonzero affine target describes a translate, while (2) has a homogeneous marked source.

## Completing the single-site kernel without work polynomial in the prime

Use one canonical padding ideal \(I\) good for all integral denominators of norm \(\le e^{a'n}\), with any fixed \(a'>2(a+1)\log2\). The cited class count and near-uniform sampler give this event failure \(O(e^{-2n})\) in expected classical polynomial bit time. It applies to \(\mathfrak b=P\bar P\), since \(N\mathfrak b=p^2\). Writing \(\kappa=\kappa_{a'}>0\) gives both \(\mu(I)>\kappa n\) and \(\mu(\mathfrak b^{-1}I)>\kappa n\). The same good ideal works for every new prime in this interval and all adaptive reading rows. One may also include a fixed number of additional polynomial-numerical split labels by increasing \(a'\). A union bound prices failure of either (1) or the padding minimum. [Uniform high minimum on denominators of bounded norm](HIGH_MINIMA_AFTER_ALL_SMALL_IDEAL_DENOMINATORS.md) · [Normalized version for arbitrary weighted banks](SIMULTANEOUS_NORMALIZED_MINIMA_AFTER_IDEAL_AND_METRIC_CHANGES.md)

Choose a fixed power of two \(m\) with \(m^2\kappa>C\) and put \(\mathfrak j=mP\bar P\). The local source reading is the reduction of the \(\Phi_i\) coordinates at \(P\). At \(2\) and at \(\bar P\) its output is zero. A fixed dyadic reading may instead be imposed at the dyadic place. Ordinary unimodularity provides a perfect Hermitian pairing on \(L\), so global lifts \(W_s\in L^q\) of its adjoint rows modulo \(\mathfrak j\) exist, obtained in the original basis. The output rank \(q\) is bounded by the sum of the target ring ranks. A local basis of \(M_i/PM_i\) is computed by linear algebra after projecting the mark to its \(\omega\)-component modulo \(p\). These local calculations use polynomially many operations on \(O(n)\)-bit integers.

Use the shortened systematic scalar graph over \(R/\mathfrak j^2\) in the cited one-copy construction. Its distance after puncturing exceeds a fixed \(K>m^2C/\kappa\). The deletion coordinates must match \(W_s^*W_s\) by a split injection \(E\). At two, a bounded number \(k\) of rows suffices using the integral Hermitian diagonal lifts and the dyadic antiunit. At the two odd precision-\(p^2\) components conjugation interchanges the fields and the Hensel lifts. In paired coordinates the desired Gram is \((H_+,H_+^t)\). Set
\[
                    E_+=\binom{1_q}{0},\qquad
                    E_-=\binom{H_+^t}{1_q}.
\]
Then \(E_-^tE_+=H_+\), \(E_+^tE_-=H_+^t\), and both maps have explicit left inverses. Pad the local matrices with zero rows to the common \(k\) and combine by CRT. This replaces any integer four-square search at the large prime. The scalar antiunit is \((1,-1)\) on the reciprocal pair. The constant term in the sparse graph unit avoids at most its fixed number \(\tau\) of bad values in \(\mathbb F_p\), tested by polynomial gcd among \(\tau+1\) nonzero choices once \(p>\tau+1\). Hensel's formula for a simple root obtains the two components through precision \(p^2\). All these steps are polynomial in \(\log p,n\) and the original written size. [Sparse scalar distance](../../RANK_TWO_UNIMODULAR_DISCRIMINANT_LIFT.md) · [Dyadic shortening and original metric](ONE_COPY_MARKED_COMPLETION_OF_DYADIC_CONGRUENCE_BALLS.md) · [The mixed ideal construction and puncturing argument](HIGH_MINIMA_AFTER_ALL_SMALL_IDEAL_DENOMINATORS.md)

For completeness, in the original orthogonal ambient \(Q=L\perp I^{2\tau-k}\) the lifted columns \(W\) of the combined source and dummy system have \(W^*W=0\bmod\mathfrak j^2\) and split-injective padding modulo \(\mathfrak j\). Form \(K_0=\{z\in Q:W^*z=0\bmod\mathfrak j\}\) and \(Y=K_0+W(\mathfrak j^{-1})^s\), where \(s\) is the number of columns. The two indices \([Q:K_0]\) and \([Y:K_0]\) are both \((N\mathfrak j)^s\). Hermitian isotropy gives integrality. On any nonzero local fractional message, more than \(K\) padding tracks are nonzero members of \(m^{-1}\mathfrak b^{-1}I\). For an integral word with nonzero padding residue the dummy rows give the same support bound. A nonzero padding word vanishing in all residue tracks has an occupied element of \(\mathfrak j I\subset mI\). The respective energy floors \(K\kappa n/m^2\) and \(m^2\kappa n\) both exceed \(H\). Hence the ball is exactly the original modular kernel through the cap and, by (1), the asserted literal graph. These physical arguments also apply in any consistent affine translate obtained by a source-only lift of the modular offset. [Related two-code construction for polynomial split primes](ONE_COPY_MARKED_COMPLETION_WITH_DYADIC_AND_SPLIT_LABELS.md)

## Weighted graphs and their limits

In (2) the operator \(y_i-T_i x\) on the product has norm at most \(1+\|T_i\|_{\rm op}\). Thus the bound (5) applies directly. In particular for any positive polynomial numerical integer \(w\), choose \(\sum_{i=1}^4 k_i^2=w-1\). Four auxiliary copies with \(y_i=k_i x\) give exactly \(wq_{L_0}(x)\) in the protected ball, including for a long written Gram. The four squares can be found by enumeration polynomial in \(w\). For a constant number of species one can attach independent weights on the same cap using the same prime. This includes the previously constructed planted cubic sponsor. On every random outcome the displayed \(Y\) is still integral unimodular; the equality of its low ball to the literal graph is the probabilistic part.

There is a version of the prime test alone for rational Gram inputs. For \(H/\mu(L)\le C_1\) one may replace (3) by the packing bound \((1+2\sqrt{C_1})^{rn}\), valid for any positive metric. If target \(q_{M_i}\) is rational, clear its denominator by an integer \(d_i\), so that (4) becomes \((d_i q_{M_i}(v))^n\). Formula (5) then uses \(n^2\max_i\log\max(2,d_i\| \Phi_i\|_{\rm op}^2 H)\) times the cap population and bank count, divided by \(X_0\). Thus even at binary-large heights a split interval beginning beyond this explicit factor times \(e^{\Omega(n)}\) gives a single-place exact cap test; its bit length is \(O(n+\log(2+\beta))\) when the written size is \(\beta\), the cap ratio and ranks are fixed, and the numerical cap, operator norms and denominators have polynomial bit lengths in \(\beta,n\). The unweighted one-copy completion above needs \(\log X_0=O(n)\) with fixed constant and an actual unimodular integral ambient. The rational single-place test by itself asserts the graph equality on the original cap, with no promised unimodular realization.

A deterministic sufficient check for a chosen prime is \(p>\max_{x,i} |N h_M(\Phi_i(x),\Phi_i(x))|\) over the nonzero differences, for example by the upper bound in (4). Its worst-case logarithm is of order \(n\log n\) under the polynomial operator bound. The much smaller linear bit length here comes from counting all bad prime divisors on the actual physical cap. Neither test computes the vectors in that cap or supplies an original shortest word.

In a finite check take \(n=4,\ L=R^2,\ M=R,\ H=3\) and \(\Phi(x,y)=y-(1+X)x\), with cubic metrics. The 577 input points through grade three were enumerated by trying coefficients \(0,\pm1\). There are nine words on the exact graph, the origin and eight signed rotations with \(x\) a root. For \((p,\omega)=(17,2),(41,3),(73,10)\), the grade-three modular counts were respectively \(32,16,8\), with no hits of grades one and two. Thus the last named site realizes (1) on the complete ball, and the other two show why separation of the possible differences is needed.
