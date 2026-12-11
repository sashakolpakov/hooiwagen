# Joint wrap tests after primitive normalization

Alexander Kolpakov

The [joint wrap construction](LOGARITHMIC_WRAP_CYCLE_PRICES.md#surviving-orbits-at-the-true-grade) leaves many common labels on actual polynomial-bit unary inputs. This note checks that its count survives ordinary primitive-vector recovery, and gives the exact consequence for an orbit-preserving readout. It does not bound arbitrary optimization of the full energy or operations between signed orbits.

## Ordinary directions survive

Take the cited prime family: dyadic degree \(n\), \(p\in[2^{n^2},2^{n^2+1}]\), and \(\xi\) of order \(2n\). Write
\[
 N=p\mathbb Z^n+\mathbb Z(1,\xi,\ldots,\xi^{n-1}),\qquad
 w(t)=([t]_p,[\xi t]_p,\ldots,[\xi^{n-1}t]_p).
\]
Its squared minimum satisfies \(\mu\ge p^{2-2/n}\). For fixed \(\delta>0\) and \(b\le(1-\delta)n\), let \(S_b\) be the full accepted label set for the nearest-wrap tests at all phases and strides and the true-cap ratio tests at the \(b\) named phases. The construction supplies \(A_b\subseteq S_b\) with
\[
                 |A_b|\ge p^{1-b/n}\exp[-O(n\log n)],
\]
and every coordinate of its centered words has magnitude at most \(p/(2n^6)\). Only these established bounds are used below.

Those words lie in the ball of radius \(R=p/(2n^{11/2})\). A rational line intersects \(N\) in a rank-one lattice of minimum length at least \(\sqrt\mu\), so contributes at most \(1+2R/\sqrt\mu\le1+p^{1/n}/n^{11/2}\) points. Dividing also by at most \(2n\) signed rotations leaves at least
\[
                    p^{\delta-1/n}\exp[-O(n\log n)]       \tag{1}
\]
distinct ordinary rational directions, up to signed rotation.

Coefficient-gcd division preserves \(N\) on every centered nonzero word: its gcd is less than \(p\), hence invertible modulo \(p\). Thus (1) survives this decoder. This is different from a chain of multiples of one winning vector. It does not grant optimization on the entire cyclotomic line, which in this unary input already contains the source problem.

## Uniform proposal, including all winning lines

Shortest vectors inject into \(N/3N\). Otherwise a nonzero difference would have length at least \(3\sqrt\mu\), whereas two shortest vectors have distance at most \(2\sqrt\mu\). Hence there are at most \(3^n-1\) shortest vectors. Every centered word has length at most \(\sqrt n\,p/2\), so a winning rational line contains at most \(1+\sqrt n\,p^{1/n}\) centered words.

Let \(\mathcal G\) be the labels whose gcd-normalized word is shortest. Counting all centered labels, including those outside the constructed box, gives
\[
 |\mathcal G|\le(3^n-1)(1+\sqrt n\,p^{1/n}),\qquad
 p_0:=\frac{|S_b\cap\mathcal G|}{|S_b|}\le p^{-\delta+o(1)}. \tag{2}
\]
Thus uniform sampling among all passing labels followed by exact primitive normalization has the stated small success probability, even if the sampler is granted for free. This does not assert that this particular bank retains a winner: if it does the bound applies, and otherwise success is zero. An input-dependent weighted distribution is a different operation.

## Coherent arithmetic within the phase orbits

The set \(\mathcal G\) is a union of signed label orbits, because \(t\mapsto\xi^jt\) rotates the physical word and preserves its gcd. Let \(P_O\) project onto orbit \(O\), with the identity on arbitrary ancillas, and let \(P\) sum the good-orbit projectors.

Suppose every allowed instrument has Kraus operators \(K_j\) commuting with every \(P_O\), and \(\sum_jK_j^\dagger K_j=I\) when all outcomes are retained. Then
\[
 \sum_j\operatorname{tr}(P K_j\rho K_j^\dagger)
   =\operatorname{tr}\!\left(\rho\sum_jK_j^\dagger P K_j\right)
   =\operatorname{tr}(\rho P).
\]
Induction includes adaptive outcome-dependent allowed operations. Initial uniform label diagonals on \(S_b\) therefore have total good mass exactly \(p_0\) throughout, even with coherent labels, entangled ancillas, or a set \(S_b\) that is not rotation invariant. The restriction is on each Kraus operator, not merely on its classical measurement effect.

For any accepted event \(E\),
\[
 \Pr(E\text{ and final label good})\le p_0,\qquad
 \Pr(\text{good}\mid E)\le\min\{1,p_0/\Pr(E)\}.          \tag{3}
\]
Constant conditional success therefore requires acceptance probability \(O(p_0)\). The output rule here is the primitive word of the final measured label, possibly rotated, so its success effect is bounded by \(P\).

The model includes phase rotations, reversible evaluation of the complete energy or all wrap data into ancillas, diagonal functions of those data, and arbitrary Fourier operations within an orbit or on ancillary phase registers. It excludes cross-orbit label Fourier transforms, reflection about a global uniform state, replacing the label from an ancilla, new biased preparations, and reconstruction of an unrelated winner from the full input. Equation (3) is not a general quantum lower bound or a bound on all amplitude-amplification algorithms. It prices only arithmetic confined to the existing orbits and the specified readout.

## The transported full sum

The [smaller-modulus chart](CYCLIC_NUMERATOR_PIVOT_MINORS.md#what-a-euclidean-modulus-reduction-transports) ultimately has \(q(e,z)=e^2+\|ce+mz\|^2\). Its inverse Gram is \((1,-c/m)(1,-c/m)^{\mathsf T}+\operatorname{diag}(0,m^{-2}I)\). Real elimination gives only \(e^2\); integer elimination gives exactly
\[
                        e^2+\sum_j\operatorname{dist}(c_je,m\mathbb Z)^2.
\]
The original common-label minimum is retained. The existing [low-rank arrangement algorithm](DIAGONAL_LOW_RANK_MINIMIZATION.md#a-full-gram-test-that-prices-a-complete-ball), with predictor \(W(e,z)=(e,-ce/m)\), has at least \(\Omega(\sqrt B)\) first-coordinate cells through cap \(B\). At the prime-family minimum this is at least \(p^{1-1/n}\). This is the price of that arrangement, not a lower bound on an implicit full-sum optimizer.

The direction count and orbit-projector argument were independently checked algebraically. No new experiments were run. The unrestricted selection step remains open, and the published release was not edited.
