# The dyadic image of two arm profiles and recovery of a global twist

Alexander Kolpakov

Let \(K=\mathbb Q(\xi)\), \(\xi=\zeta_{2n}\), where \(n\ge2\) is dyadic, \(R=O_K,\ F=K^+\), \(\pi=1-\xi,\ \lambda=\pi\bar\pi\). Consider \(y\equiv Hx\bmod Q R\), \(Q=2^b\ge2\), with the ordinary coefficient metric. Two graphs can have identical exact local constraints on their two Hermitian arm values \(h=x\bar x,\ k=y\bar y\), while exponentially many independently realizable profile pairs lie strictly below the true minimum of one graph. An input-only converse below recovers some hidden global twists and their actual shortest words from the written slope.

## Exact elimination in the dyadic completion

Use the local ring \(\widehat R\) and its fixed ring \(\widehat O_F\). Write \(U_j=1+\pi^j\widehat R\) for \(j\ge1\). Then
\[
 N_{K/F}(U_a)=1+\lambda^{\max(2,\lfloor(a+2)/2\rfloor)}
                                  \widehat O_F,\qquad a\ge1.       \tag{1}
\]
Indeed \(\widehat R=\widehat O_F[\pi]\), where \(\pi+\bar\pi=\pi\bar\pi=\lambda\). The derivative of its quadratic polynomial is \(\pi-\bar\pi=\bar\xi-\xi\) of \(\pi\)-valuation two. The trace dual is therefore \(\pi^{-2}\widehat R\), giving \(\operatorname{Tr}_{K/F}(\pi^j\widehat R)=\lambda^{\lfloor(j+2)/2\rfloor}\widehat O_F\) by duality. Every unit is \(c+d\pi\) with \(c\) a unit; its norm \(c^2+\lambda d(c+d)\) is one modulo \(\lambda^2\) because the residue field is binary. For \(w\in\pi^a\widehat R\), the expansion \(N(1+w)=1+\operatorname{Tr}(w)+w\bar w\) gives the remaining inclusion. For each \(j\ge\max(2,\lfloor(a+2)/2\rfloor)\), choose \(w\in\pi^{2j-1}\widehat R\subseteq\pi^a\widehat R\) with trace nonzero modulo \(\lambda^{j+1}\). Its quadratic term has \(\lambda\)-valuation at least \(2j-1\ge j+1\). Successively choosing or skipping this norm corrects every target bit, proving equality by completeness. This gives polynomial-bit finite-precision lifts by linear algebra in the two integral local bases.

Let \(e=nb,\ v=\min(v_\pi H,e)\). For a mixed pair with \(g_x=v_\lambda h,\ g_y=v_\lambda k\) both below \(e\), one needs \(g_y=g_x+v\). Put \(a=e-g_y,\ H'=H/\pi^v,\ \alpha=h/\lambda^{g_x},\ \beta=k/\lambda^{g_y}\). The **entire local image** consists precisely of the pairs satisfying
\[
 \alpha\in1+\lambda^2\widehat O_F,\qquad
 \frac{\beta}{\alpha H'\bar H'}\in
        1+\lambda^{\max(2,\lfloor(a+2)/2\rfloor)}\widehat O_F . \tag{2}
\]
All units of \(\widehat R\) lie in \(U_1\). Use (1) to lift \(\alpha\) to the unit part of \(x\), then independently lift the displayed ratio to the unit part multiplying \(H'x/\pi^{g_x}\) to give \(y/\pi^{g_y}\). This proves sufficiency as well as necessity. In particular for dyadic unit \(H\) and primitive arms \(g_x=g_y=0\), (2) gives \(k\equiv H\bar H h\bmod Q\lambda\) in addition to the unit-norm condition. The range \(g_x,g_y<e\) contains every mixed word through the public axis cap \(Q^2\). Axes and the mixed valuation boundary are separate outside this range. [Named-profile normalization and axis checks](LAURENT_DECODING_OF_TWO_ARM_PROFILES.md)

## Exponentially many false pairs at an actual empty cap

Put \(A=1+2X,\ Q=4n\). Draw \(u\) uniformly in \(1+4R\bmod Q\) and set \(H=A u/\bar u\bmod Q\). Use a dyadic unit lift of \(u\) when comparing completed graphs. The isometry \((x,y)\mapsto(x,(u/\bar u)y)\) identifies their full dyadic profile images exactly. At odd finite places the graph has no constraint; at infinity the two physical spaces coincide. The low graph \(H=A\) has minimum six for sufficiently large \(n\). Indeed through six, \(y-Ax\in QR\) has length at most \(\sqrt{60}<Q\); the norm \(|N(A)|=2^n+1\) gives \(q_0(Ax)\ge5\) for every nonzero integral \(x\).

For the twisted graph the previously proved lower bound \(\mu>n\sqrt Q/1024\) holds with probability at least \(1-(Q\log_2Q/8)2^{-n}\) for \(n\ge2^{20}\). Here is why the proof applies with this exact fixed unit factor. After removing the rational \(2\)-content of a first arm, a fixed reduced pair modulo \(q\mid Q\) pins \(H\bmod q/2\). At each precision above four a lift changes its top bit by \(H_0(c-\bar c)\) in \(R/2R\), \(c\) uniform; the multiplier \(H_0\) is a unit. Conjugation fixes precisely two coefficient positions, giving rank \(n/2-1\). The per-pair bound is \((8/q)^{n/2-1}\). Both reduced arms have nonzero binary residue, and the same Gaussian ball count gives the displayed failure bound. In the referenced construction the factor with square \(-7\) was used for a particular positive Hermitian matrix; the probability estimate uses only the fixed multiplier's unit property and nonzero binary image. [Proof with constants](POSITIVE_HERMITIAN_MATRICES_BELOW_THE_GRAPH_MINIMUM.md#a-norm-constraint-on-the-slope)

For each of the \(2^n-1\) nonzero binary \(x\), the low graph really attains \((h,A\bar A h)\) at cost at most \(10n\). Each \(h\) has at most \(2n\,2^{n/2}\) integral realizations at that trace. A conjugate odd prime pair of exponent \(m_i\) admits at most \(m_i+1\) allocations, fixed primes have forced exponents and generators of one ideal differ by at most \(2n\) roots at fixed norm. Every odd prime ideal has norm at least \(2n+1\); since \(|Nh|\le n^n\), \(\sum_i m_i\le n\log n/(2\log(2n+1))\). Thus at least \((2^n-1)/(2n\,2^{n/2})\) distinct pairs survive **all** dyadic lifts and separate global arm norm tests. On the high event, for sufficiently large \(n\) every one costs strictly less than the first graph word. This count concerns enumeration by these projected criteria. The written \(H\) can still be used in a coupled global test. [Earlier local branches at a named scalar trace](LOCAL_HERMITIAN_PROFILE_PROJECTIVE_RESIDUES.md)

## Recovering a short global twist and completing its physical line

For dyadic-unit \(H\), try each dyadic-unit \(A\in R\) of coefficient grade \(q_0(A)\le s_0\). Let \(c=H/A\bmod Q\). A candidate twist is a field element \(g\) with \(g\bar g=1\) and \(g\equiv c\bmod Q\) locally at two. Its integral denominator ideal \(D\) is odd, \((g)=\bar D/D\), and \((D,\bar D)=1\). Write \(d=(ND)^{2/n}\) and \(s=1+\max_\sigma |\sigma A|^2\). Neither the denominator nor either arm profile is an input.

Find all such \(g\) with \(2d<Q\) by taking the first canonical filtration term of the rank-two polynomial module
\[
 R+Q^{-1}R(T-c),\qquad \|P\|_\sigma^2=2(|p_0|^2+|p_1|^2),
 \quad P=p_0+p_1T.
\]
Its squared normalized determinant is \(2/Q\) in the coefficient normalization. Evaluation at \(g\) contracts the metric and lands in \(D^{-1}\), since \(g-c\in QD^{-1}\). A nonzero image has squared normalized determinant at least \(1/d\). Hence every polynomial in the first term vanishes at all the desired roots. Take any nonzero polynomial, read its field root when it has one, and test the norm, congruence and denominator. This is the degree-one case of canonical-filtration interpolation. [Interpolation and its computational cost](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

For a verified twist, each graph word of grade at most \(B\) has
\[
 z=(g^{-1}y-Ax)/Q\in\bar D^{-1},\qquad
 q_0(z)\le sB/Q^2 .
\]
At odd places the ideal inclusion follows from \(g^{-1}R\subseteq\bar D^{-1}\); at two it follows from the graph. A nonzero \(z\) costs at least \(1/d\) by the norm inequality. Consequently \(dsB<Q^2\) places the whole ball on \(y=gAx\). Its first arms comprise \(I=\{x\in R:Ax\in D\}\) and their exact cost is \(q_0(x)+q_0(Ax)\). For any nonzero line incumbent of grade \(B\), \(q_0(Ax)\ge d\) and \(sB\ge4q_0(Ax)\) by Cauchy–Schwarz. Thus this certificate always lies in the acquired range \(2d<Q\).

The original graph filtration already finds this physical line under the same certificate. Its squared determinant scale is at most \(d\,\mathrm{GM}(1+A\bar A)\le ds\), since \(D\subseteq I\). A nonzero line incumbent has \(B\) at least the line scale. The strict certificate places the line scale below the graph scale \(Q\), and the quotient scale above \(B\). The twist description supplies the following two direct completion prices. [Projective determinant comparisons](PROJECTIVE_BRACKETS_ON_EVERY_COMPONENT.md)

* If \(I=(f)\) has a generator with \(f\bar f=t_0\in\mathbb Q\), then \(t_0=(NI)^{2/n}\) is a positive integer. Test this integer power and use prescribed-generator recovery for \((I,t_0)\). With such an \(f\), minimize \(q_0(u)+q_0(Au)\) over nonzero \(u\in R\). The trial \(u=1\) bounds \(\|u\|_1\le q_0(u)\le1+q_0(A)\). Multiply a minimizing \(u\) by \(f\) to get the first arm. [Prescribed generators](NAMED_PROFILE_FIELD_REALIZATION.md)
* Arbitrary \(I\) with \(\log NI=O(\log^2 n)\) also permits direct completion if \(s_0=O(1)\). For all sufficiently large \(n\), some \(t=O(\log n)\) satisfies \(\binom nt>NI\). Two distinct \(t\)-subset sums of the coefficient axes coincide modulo \(I\), so the line has a nonzero word of grade at most \(2st\). Here \(s\le1+s_0^2\). Search all signed coefficient sums through \(2st\), testing ideal membership and the actual cost. Fixed small degrees permit ordinary fixed-dimensional minimization. [Index-based sparse search](ODD_INDEX_AFTER_GAUSSIAN_CONTENT.md)

Use the exact line minimum as \(B\) and verify the strict certificate and the recovered word on the original graph. A successful test gives a true shortest word and both of its physical profiles. All trials of \(A\), including failures, cost \((2n+1)^{O(1+s_0)}\) times the rank-two filtration price, which is expected quantum \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) for input bitlength \(\beta\). The second completion adds \(n^{O(\log n)}\) at its stated index. Ideal arithmetic, the strict algebraic comparison and verification have polynomial bit cost. If no certificate passes, this procedure gives no global minimum. For example, for \(A=1+2X\) and \(g=(\bar a/a)^2\) with coprime Gaussian \((a),(\bar a)\), \(P=a\bar a\) odd and \((a,A)=1\), one has \(I=D=(a^2)\), \(d=P^2\) and line minimum \(6P^2\). Every \(Q>16P^2\) passes, with the written \(H\equiv gA\) sufficient for acquisition.

## One global test for an entire family of local profile pairs

Suppose only \(\rho=k/h\in F\) is given, totally positive, with \(H\) a dyadic unit. Put \(G=\mathrm{GM}(1+\rho)\). A mixed word of cost at most \(B\le Q^2\) has \(g=v_\pi(x)<e\) and slope \(r=y/x\) satisfying
\[
 r\bar r=\rho,\quad r\equiv H\bmod J=(\pi^{e-g})\text{ locally},\qquad
 N\operatorname{den}(r)\le (B/G)^{n/2}2^{-g}.                    \tag{3}
\]
Indeed \(q(x,y)\ge G|Nx|^{2/n}\); the denominator ideal of \(r\) divides \((x)\) and is odd. For each \(g\), use \(\bigoplus_{j=0}^l J^{-j}(T-H)^j\) with unshifted coefficient weights \((l+1)\rho^j\). Evaluation contracts the metric and lands in \(\operatorname{den}(r)^{-l}\). The determinant comparison used above therefore lists **every** field element satisfying (3) whenever
\[
       (l+1)\left[\frac BQ\,2^{-g/n}\,
                       \frac{\mathrm{GM}(\sqrt\rho)}G\right]^l<1.  \tag{4}
\]
Here \(\mathrm{GM}(\sqrt\rho)=(N\rho)^{1/(2n)}\) uses the full-field norm. Factor one nonzero first-term polynomial and apply all three exact tests (3). Empty lists certify absence simultaneously for every pair with this ratio. For nonempty lists an actual word requires optimizing the unary ideal in the recovered line. This test complements recovery from two individually supplied profiles. [Named two-profile list](LAURENT_DECODING_OF_TWO_ARM_PROFILES.md) · [Denominators of ratios](PROFILE_RATIO_DENOMINATOR_AUDIT.md)

On the preceding \(A=1+2X,\ Q=4n\) twists, set \(B=9Q/8\) and \(\rho=A\bar A\). Then \(G\ge1+\mathrm{GM}(\rho)>5\), while \(G\ge2\mathrm{GM}(\sqrt\rho)\) pointwise before taking geometric means. Degree \(l=2\) makes (4) at most \(243/256\). There are \(e\) first-term computations of fixed rank three, with total bounded-error quantum bit cost \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\). At weight \(\lfloor0.45n\rfloor\), the binary reference words still cost at most \(B\). The binomial count and the earlier multiplicity bound give more than \(2^{0.48n}\) distinct locally feasible pairs of this ratio for large \(n\).

With probability \(1-e^{-\Omega(n)}\) over the written twist, **every list after (3) is empty**, with no unary optimization needed. To see this, fix \(g\). For a particular denominator ideal, at a conjugate prime pair with \(v_{\mathfrak p}(\rho)=m_i\) the two orders of \(r\) sum to \(m_i\). If either order is negative, the denominator fixes both. Otherwise there are at most \(m_i+1\) choices. At self-conjugate primes the order is forced. As \(N\rho=(2^n+1)^2\) and all odd prime ideal norms are at least \(2n+1\), there are at most \(2n\exp(O(n/\log n))\) possible \(r\) per denominator, including the root-of-unity choices.

Uniformly for \(1\le Y\le(0.9n)^{n/2}\), the number of integral ideals of norm at most \(Y\) is at most \(Y\exp(o(n))\). Use \(Y^s\zeta_K(s)\) at \(s=1+(\log n)^{-2}\). Each possible odd prime ideal norm is \(1\bmod 2n\) and occurs for at most \(n\) prime ideals, so the Euler product gives \(\log\zeta_K(s)\le O(1)+2n\sum_{j\ge1}(1+2nj)^{-s}=O(\log^2 n)\).

For fixed \(r\), the chance of its congruence in (3) is at most \(O(Q)(4/Q)^{n/2}2^{g/2}\). Each full binary digit above modulus four fixes \(n/2-1\) independent twist bits. At a final partial digit of \(j\) ramified bits, reduction of \(c-\bar c\) modulo \(\pi^j\) has rank at least \(j/2-1\) by the distinct leading powers of \(\pi^i-\bar\pi^i\) for odd \(i\le j-2\). Multiplying the conditional probabilities loses at most one bit per full or partial digit. When \(e-g\le2n\) the displayed upper bound already exceeds one. Combining this estimate with (3), the ideal count and \(B/G<0.9n\), then summing \(2^{-g/2}\), bounds the chance of **any** retained slope by \(\exp(o(n))(0.9)^{n/2}\). The cap exceeds the graph determinant scale \(Q\). The separate high-minimum estimate above puts the entire cap below the actual first grade with high probability. The ratio test prices this specified family at that cap; it does not require separate tests for its exponentially many scale profiles.
