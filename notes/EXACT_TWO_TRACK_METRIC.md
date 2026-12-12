# Exact rank-one grades on two free tracks with one exceptional Fourier place

Let \(n\ge2\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and write \(\operatorname{av}=\operatorname{Tr}_{K/\mathbb Q}/n\). In the power basis \(\operatorname{av}(x\bar x)\) is squared coefficient length. The input is a rank-one marked \(R\)-lattice with a positive rational invariant Gram, a binary squared cutoff \(B\ge1\), and precisions \(k,h\ge0\). The bit bounds charge \(k,h\) themselves.

**Theorem.** In deterministic polynomial bit time one can construct a rational Hermitian metric on the free module \(R^2\) in its ordinary coefficient chart,
\[
                         H=I_2+w\,a^*a,\qquad
                         a\in R^{1\times2},\quad w\in K^+\text{ totally positive},
\]
an \(R\)-linear injection of the source into \(R^2\), and an explicit integer \(A>0\) such that the injection gives a bijection of the entire source ball through \(B\) with the target ball through \(A^2B\), multiplying every squared grade by \(A^2\). One eigenvalue at each complex place is exactly one. Except at the conjugate pair \(\zeta\mapsto e^{\pm\pi i/n}\), the other belongs to \([1,1+2^{-k}]\). A final known common scalar can make the ordinary target Gram integral.

The specified row is nonzero on every nonzero image word. Below the projected cost of each such residual there are at least \(2^h\) nonzero values in the actual integral row image \(a(R^2)\), primitive in that additive lattice and generating distinct principal fractional ideals. The quotient cost minimizes the physical squared norm on the real fiber of the row. The cheaper values need not have cheap integral lifts. Taking \(B\) to be the squared length of a feasible basis word, or a larger integer, transfers the minimum, its multiplicity and all its witnesses.

## Put the source in an integral ideal

In a rank-one marked rational space, choose any nonzero cyclic vector. Its first \(n\) scalar rotations form a rational basis by irreducibility of \(X^n+1\). Express the lattice in those coordinates and multiply by a common positive integer to obtain an integral ideal \(I\subset R\). Transport the metric along this change. Invariance gives
\[
              q_\alpha(x)=\operatorname{av}(\alpha x\bar x),
              \qquad \alpha\in K^+\text{ totally positive}.
\]
For example, the \(j\)-th power coefficient of \(\alpha\) equals the transported bilinear pairing of \(\zeta^j\) with \(1\). Polynomial-bit rational linear algebra gives the chart, its inverse, and \(\alpha\). [Hermitian chart calculation](SATURATED_COEFFICIENT_EMBEDDING.md)

Compute \(e\in I^{-1}\) with \((1,e)R=I^{-1}\). Then for \(x\in R\), \(ex\in R\) is equivalent to \(x\in I\). Here is a deterministic construction including nonprincipal inputs. For \(I=R\) take \(e=0\). Otherwise let \(e_j\) be an ordinary integral-lattice basis of \(I^{-1}\), and \(\mathfrak b_j=I(R+Re_j)\). At each \(\mathfrak p\mid I\), some \(e_j\) generates \(I_{\mathfrak p}^{-1}\), hence \(\mathfrak b_j\) is a local unit there. This follows by taking the smallest local valuation of the basis elements. Partition the prime-power factors of \(I\) among eligible \(j\) without factoring. Starting with unassigned \(\mathfrak d=I\), form
\[
     \mathfrak d_{\rm bad}=\mathfrak d+\mathfrak b_j^b,\qquad
     \mathfrak d_{\rm good}=\mathfrak d/\mathfrak d_{\rm bad},\qquad
     b=\lceil\log_2 N(I)\rceil .
\]
Each prime valuation of \(\mathfrak d\) is at most \(b\). Thus the bad part retains the full powers where \(\mathfrak b_j\) is not a unit. Assign the coprime good part to \(j\) and continue on the bad part. Use CRT idempotents modulo \(I\) to glue the \(e_j\): at the component assigned to \(j\), the combination differs from \(e_j\) by an element of \(R_{\mathfrak p}\), since \(I I^{-1}=R\). This proves \((1,e)R=I^{-1}\) at every prime. Ideal arithmetic uses integer normal forms, with \(\mathfrak b_j^b\supseteq N(I)^bR\) bounding the needed bits. Subtracting any element of \(R\) from \(e\) preserves the check. [Membership multipliers at fixed rank](DYADIC_GRAPH_LIFT.md)

## Represent the desired weight on a graph

For \(\beta\in K\), write \(\|\beta\|_1\) for the sum of absolute values of its rational power coefficients. Choose an integer \(A\) so that \(\tau_\sigma=A\sqrt{\sigma\alpha}\ge2^{k+10}n\) at every embedding. For instance \(A=2^{k+10}n\lceil1+\|\alpha^{-1}\|_1\rceil\) suffices. There is an explicit \(F\in e+R\) such that
\[
                    \tau_\sigma-4n\le|\sigma F|\le\tau_\sigma-2n .
\]
Indeed inverse Fourier-transform the conjugate-symmetric prescription \(\tau_\sigma-3n-\sigma e\) into real power coefficients. Approximate each coefficient to absolute error at most \(1/4\), round to the nearest integer, and add \(e\). At every embedding the resulting \(F\) is within \(n\) of the positive real number \(\tau_\sigma-3n\). A rounding tie can be decided either way.

Define
\[
             \Delta=A^2\alpha-1-F\bar F,\qquad w=\Delta/(F\bar F).
\]
The bounds give \(\sigma\Delta\ge1\) and \(0<\sigma w\le32n/\tau_\sigma\le2^{-k-5}\). To see the upper estimate, use \(\sigma\Delta<8n\tau_\sigma\) and \(|\sigma F|\ge\tau_\sigma/2\). For any totally positive \(U\in K^+\), temporarily use the rational row
\[
                          a=(-UF,\,1+U).
\]
On the graph \(y=Fx\), this row reads exactly \(Fx\). The integral points on the graph are precisely \((x,Fx)\), \(x\in I\), because \(F-e\in R\). The target norm there is
\[
       \operatorname{av}\bigl((1+F\bar F+wF\bar F)x\bar x\bigr)
                           =A^2 q_\alpha(x).                         \tag{1}
\]
Every nonzero graph word has nonzero residual.

## Separate the graph at one place

Let \(d\) be a positive rational integer with \(dF\in R\), set \(T=A^2B\), and choose integers
\[
       H_0\ge\max(1,\max_\sigma A^2\sigma\alpha),\qquad
       M\ge\max(1,\max_\sigma|\sigma F|).
\]
Coefficient sums suffice, for example \(H_0=\lceil1+A^2\|\alpha\|_1\rceil\), \(M=H_0\). Choose a positive integer \(\ell\) with
\[
                  2^\ell\ge2M,\qquad 2^{4\ell}>(d^2 H_0T)^n.        \tag{2}
\]
For \(n\ge4\) take
\[
 t=\frac{2+\zeta+\bar\zeta}{\,4-16/n^2\,},\qquad U_0=t^{n^2\ell}.
\]
All its conjugates are positive. At the selected place \(2+2\cos(\pi/n)>4-10/n^2\), so \(t_0\ge1+1/n^2\). At other pairs the numerator is at most \(4-4\sin^2(3\pi/(2n))\le4-36/n^2\), implying \(t_\sigma\le1-1/n^2\). Hence \(U_{0,\rm hot}\ge2^\ell\) and \(U_{0,\rm cold}\le2^{-\ell}\). For \(n=2\) take simply \(U_0=2^\ell\), since there is only one complex place. [Single-place filter](ONE_HOT_FOURIER_PLACE.md)

Write \(U_0=T_0/d_0\) with \(T_0\in R\) and positive integer \(d_0\). Take
\[
 Q=2^j d_0^2\ge\max(n2^h+4,\,2M),\qquad
 U=U_0+1/Q,\qquad Z=(Q/d_0)T_0,\qquad V=1+Z=QU ,
\]
using the least nonnegative \(j\) that suffices. At cold embeddings \(U_\sigma\le1/M\), so \(|\sigma(UF)|\le1\) and \(1+U_\sigma\le2\). The only eigenvalue above one has excess
\[
         w_\sigma\bigl(|\sigma(UF)|^2+(1+U_\sigma)^2\bigr)
                                 \le5w_\sigma<2^{-k}.               \tag{3}
\]
At the hot pair the determinant of \(H\) is at least \(w_\sigma|\sigma(UF)|^2=\Delta_\sigma U_\sigma^2\ge2^{2\ell}\). The determinant is at least one everywhere.

For any physical word \((x,y)\in R^2\) put \(z=y-Fx\). At each place the change \((x,z)\mapsto(x,Fx+z)\) has determinant one. By (1) the upper-left entry of the transformed Hermitian matrix is \(A^2\alpha_\sigma\), so its Schur complement gives
\[
 q_H(x,y)\ \ge\ \operatorname{av}_{\sigma}
       \left(\frac{\det H_\sigma}{A^2\alpha_\sigma}|\sigma z|^2\right).
\]
Here \(\operatorname{av}_{\sigma}\) averages over all \(n\) embeddings, counting both members of each complex pair. If \(z\ne0\) then \(dz\in R\setminus0\) gives \(|N(z)|^{2/n}\ge d^{-2}\). The arithmetic–geometric mean inequality and the hot determinant bound imply
\[
                  q_H(x,y)\ge\frac{2^{4\ell/n}}{d^2H_0}>T .         \tag{4}
\]
Thus (1) captures every target word through the required cutoff, including every tie. A sharper alternative replaces \(d^{-2}\) in (4) by \(N(I)^{-2/n}\), since \(z\in R+FR=I^{-1}\).

## Primitive cheaper values in the true row image

Since \(Q\mid(Q/d_0)^2\), the element \(B_0=Z^2/Q\) belongs to \(R\). In \(R\) one has the explicit identity
\[
                   (1-Z-B_0)V+B_0(V+Q)=1 .
\]
Let \(x\in I\) be nonzero, set \(u=Fx\) and write \(\mathcal J=a(R^2)\). Both \(x,u\) are integral. Evaluating the row at \((-(1-Z-B_0)x,\,B_0u)\in R^2\) gives \(u/Q\). Thus already \(ju/Q\) for \(1\le j<Q\) are \(Q-1\) nonzero image points of strictly lower quotient cost. The squared quotient norm of \(v\) is
\[
       \|v\|_{\rm proj}^2=\operatorname{av}_{\sigma}
       \left[\left(w_\sigma+\frac1{|\sigma(UF)|^2+(1+U_\sigma)^2}\right)
             |\sigma v|^2\right],
\]
by minimizing the coefficient norm on each embedding fiber. Scalar multiplication by \(\zeta\) preserves this norm.

Divide \(u/Q\) by the gcd of its coordinates in an integral basis of \(\mathcal J\) to obtain a primitive \(v\in\mathcal J\) with \(0<\|v\|_{\rm proj}\le\|u\|_{\rm proj}/Q\). The vectors \(v,\zeta v\) are rationally independent since \(n\ge2\). In the saturated rank-two subgroup
\[
                     D=\mathcal J\cap\operatorname{span}_{\mathbb Q}(v,\zeta v)
\]
extend \(v\) to an integral basis \((v,b)\). The perpendicular projection of this subgroup onto the perpendicular line in its real span is generated by the projection of \(b\). Its spacing is at most \(\|\zeta v\|_{\rm proj}=\|v\|_{\rm proj}\). Subtract an integer multiple of \(v\) from \(b\) so that its parallel component has length at most \(\|v\|_{\rm proj}/2\). This gives \(\|b\|_{\rm proj}\le\sqrt{5}\|v\|_{\rm proj}/2\).

For \(j'=0,\ldots,Q-3\), every \(b+j'v\) is primitive in \(D\) by its second coordinate one, and hence primitive in \(\mathcal J\) by saturation. Its norm is at most \((j'+\sqrt5/2)\|v\|_{\rm proj}<\|u\|_{\rm proj}\). The polynomial \(N_{K/\mathbb Q}(b+Yv)\) has degree \(n\), nonzero leading coefficient, and positive values at these integers because \(K\) is totally imaginary and the vectors are nonzero. Each norm occurs at most \(n\) times. Equal principal fractional ideals have equal absolute norm, so the \(Q-2\) values give at least \((Q-2)/n\ge2^h\) distinct ideals, also distinct modulo all units. This conclusion concerns honest integral row images and their projected cost, before any integral lift is chosen.

For an SVP cutoff, choose a shortest target word whose nonzero residual has the least projected cost among all shortest words. Each cheaper nonzero value furnished above then has every integral lift **strictly above the target minimum**. An enumeration ordered by projected cost would encounter these values before any winning residual.

Clear the row by a common positive rational integer \(c\), replacing \(a\) by \(ca\) and \(w\) by \(w/c^2\). This leaves \(H\) exactly as above and scales all compared row values together. In particular it preserves both primitivity in the row image and distinctness of principal ideals. Clearing denominators in the rational coefficient Gram multiplies the squared grades and the cutoff by a common known integer. The spectral statement (3) uses the original normalization.

## Bit costs and the number of tracks

All basis changes, ideal bases, rational multiplication matrices and their inverses have polynomial bit size by integer normal forms and the determinant bound. The eigenvalue interval \([\|\alpha^{-1}\|_1^{-1},\|\alpha\|_1]\) controls the needed precision for evaluating the square roots. Rational interval approximations for the roots of unity and the square roots, followed by the inverse length-\(n\) Fourier sum, obtain the absolute coefficient error \(1/4\) in polynomial bit time: the logarithms of \(A,\|\alpha^{\pm1}\|_1+1,\|e\|_1+1\) bound the needed extra precision together with \(\log n\). Condition (2) requires \(\ell=O(1+\log M+n\log(2d^2H_0T))\). Taking the power \(n^2\ell\) in the power basis costs polynomially many bit operations, since the integer coefficients and denominator have \(O(n^2\ell\log(n+2))\) bits. The added denominator costs \(O(h+\log(nM)+\log d_0)\) bits. These bounds also cover row clearing, the weight, and the written target Gram. All construction steps are deterministic. The exponentially large list of cheaper points is a counting conclusion; the compiler outputs the metric and the injection.

Two tracks are optimal for **uniform exact-ball transfer by a same-conductor \(R\)-linear injection into a free module**. To see this, take a nonprincipal \(I\) and an integral basis \(b_1,\ldots,b_n\), set \(m=\max_j q_\alpha(b_j)\), and take \(B=\lceil(n+2)^2m\rceil\), enlarged to one if necessary. Every basis element and every pair sum belongs to the ball. An injective \(R\)-linear map \(I\to R\) is multiplication by some \(g\in K^\times\). Agreement with one common squared scale on these words forces metric agreement on the entire real span by polarization, even if the target rank-one metric was chosen freely. One has \(I\subsetneq g^{-1}R\), since equality would make \(I\) principal. Take a nonzero coset of \(I\) in \(g^{-1}R\) and reduce its real basis coordinates modulo integers to \([-1/2,1/2]\). The resulting \(u\notin I\) has \(\sqrt{q_\alpha(u)}\le n\sqrt m/2\). Therefore \(gu\) is a target word inside the scaled cutoff which has no source preimage, contradicting the ball bijection. A degree-32 nonprincipal ideal provides a concrete input. The lower bound uses the full ball and the common scale; shortest-word-only reductions have different requirements. [Nonprincipal example](IDEAL_CLASS_WINDOWS.md)

The earlier deterministic two-track construction preserved shortest-vector search with possibly split ties, and its low words had zero row residual. The earlier exact-grade construction used six tracks per source lane. The auxiliary-line examples achieved nonzero residuals and many cheaper image points for specific source metrics. Here (1)–(4) give both properties, with exact grades, for every rank-one source. The exceptional eigenvalue can have polynomially many **bits**; the quasipolynomial solver requiring its logarithm to be polylogarithmic in \(n\) therefore remains a sufficient case. [Previous reductions](ONE_HOT_FOURIER_PLACE.md) · [Auxiliary-line families](ONE_HOT_AUXILIARY_LINE.md) · [Positive spectral bound](FOURIER_EXCESS_BUDGET.md) · [Exact finite replay](../code/experiments/exact_two_track_metric.gp)

## Finite verification

The PARI/GP replay starts with two degree-four marked Grams, recovers their charts, and independently enumerates both unrestricted eight-dimensional target balls. The multiplicities shown include both orientations and the origin.

| Source fixture | Source cutoff | Squared grade (multiplicity) | Total ball |
|---|---:|---|---:|
| Dyadic | 6 | 0 (1), 2 (24), 4 (24), 6 (96) | 145 |
| Split | 24 | 0 (1), 11 (8), 20 (8), 22 (8), 24 (8) | 33 |

The common scale is \(131072^2\) in both runs. Each run verifies the complete scaled ball and that every winning residual divided by the specified 1,656-bit \(Q\) still lies in the true integral row image. The two-plane primitive-point count above is an analytic consequence. A single dual generator sufficed for both tested charts. The general membership construction combines local generators when needed. Run from the repository root with the replay and its exact Gram-ball helper. [Replay](../code/experiments/exact_two_track_metric.gp) · [Enumeration helper](../code/experiments/exact_gram_ball.gp)

~~~sh
gp -q -f -s 256M experiments/exact_two_track_metric.gp
~~~
