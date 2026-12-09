# Cheapest inputs in every syndrome of a native graph

Alexander Kolpakov

In a graph search one can keep a cheapest input for each observed output, then complete those inputs in the original metric. On the graphs below, even retaining **all ties in all states** misses every shortest word with high probability. The comparison takes place inside each winner's own state and allows exact pins on some input coordinates.

Let \(n\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), \(Q=n^2\), and \(q(x)\) the sum of squares of the power coefficients. Choose \(H\bmod QR\) uniformly subject to \(H\equiv1+2X\bmod4R\). Write
\[
  L_H=\{(x,y)\in R^2:y\equiv Hx\bmod QR\},\qquad B=1.8nQ/(\pi\mathrm e).
\]
The [native two-arm estimate](PHYSICAL_OUTPUT_PROJECTION_DECOYS.md) gives a nonzero minimum below \(B\) for all sufficiently large \(n\).

## Simultaneous completion in all attained states

Reveal \(H\bmod M_0 R\), with \(4\mid M_0\mid Q\). Let \(A:R/QR\to G\) be an additive surjection onto a group with at most \(k\) cyclic generators. The panel \(A\) can depend on this prefix. Let \(I\) be a set of \(t\) input positions and put \(m=n-t\). Fix a power of two \(s\) with \(2M_0\le s\mid Q\). On the \(m\) free positions sample \(v,w\) independently with coefficients uniform in \(\{0,\ldots,s-1\}\). Give them zero coefficients on \(I\). Put \(D=AH(v-w)\) and \(G_I=AH\{z:z_I=0\}\), computed modulo \(Q\). This attained subgroup can depend on the high digits.

For a given \(H\), set
\[
 S=\sum_{\substack{\chi\in\widehat G\\\chi|_{G_I}\ne1}}
             |\mathbb E_v\chi(AHv)|^2.
\]
Fourier inversion on the attained subgroup gives, for every \(g\in G_I\),
\[
 \big|\,|G_I|\Pr[D=g]-1\,\big|\le S .                         \tag{1}
\]
Indeed each character of \(G_I\) has \(|G|/|G_I|\) extensions. With \(J=2M_0\), and \(k\le m\), the following bound is uniform over the revealed prefix and the free-coordinate set:
\[
 \mathbb E_H S\le (\log_2 Q)\big[J^m s^{k-m}+Q^k s^{-m}\big]. \tag{2}
\]

Represent a character of order \(M>1\), after pullback by \(A\), by a coefficient row modulo \(M\) with at least one odd entry. Write \(a\in R/MR\) for its power-basis vector. The adjoint of multiplication by \(H\) is multiplication by \(\bar H\), so the row on the input is \(b=\bar H a\bmod MR\). When \(M>s\), its distribution is uniform on a coset of \(M_0 aR\) modulo \(M\). The latter subgroup contains \(JR\) modulo \(M\), since \(v_{1-X}(a)<n=v_{1-X}(2)\) and the quotient is dyadic. Conditional on \(b\bmod J\), the free coefficients therefore have independent uniform high digits. This conditioning is per character.

Write \(\phi_s(z)=s^{-1}\sum_{j=0}^{s-1}\exp(2\pi i jz)\). The Fourier mass for the difference is \(\prod_{i\notin I}|\phi_s(b_i/M)|^2\). For \(M\le s\), it vanishes unless all free coefficients vanish modulo \(M\), when the character is omitted. For \(M>s\), averaging one factor over any translate of a grid of size \(u=M/J\) leaves only pairs of summation indices equal modulo \(u\). Its value is at most \(1/\min(s,u)\), since \(s,u\) are powers of two. The expected product is at most \(\max(s^{-m},(J/M)^m)\). There are at most \(M^k\) characters of order \(M\). Summing over \(M>s\) and using \(M^{k-m}\le s^{k-m}\) gives (2).

If \(S<1/2\), each attained free state has at least \(s^{2m}/(2|G_I|)\) ordered pairs and at least \(s^m/(2|G_I|)\) distinct differences. Each has \(q(v-w)\le m(s-1)^2\). Translating the input on \(I\) shifts the state by a known element. Thus **the same event handles every choice of the pinned values**. If \(s^m>2|G|\), a nonzero completion remains even when zero must be discarded.

Take \(s=n/32\) for large \(n\), and let \(M_0\le n^\alpha\). For fixed \(\varepsilon>0\), assume
\[
 k\le \min\{m/2,(1-\alpha)m\}-\varepsilon n .                 \tag{3}
\]
The two terms of (2) are \(n^{-\Omega_\varepsilon(n)}\), and \(s^m>2Q^k\). Markov's inequality and a union bound allow \(\exp(o(n\log n))\) panels per prefix as well as all \(\binom nt\) choices of \(I\). Independent sampling of the bank conditional on the prefix is allowed. For \(M_0=4,t=0,k=O(\log n)\), even \(s=8\) suffices for a quasipolynomial bank. Directly sum \(M^k\max(8^{-n},(8/M)^n)\) over \(M\ge16\); the failure probability is exponentially small. Every completion then costs at most \(49n\). At \(Q=n^2\), a supplied panel with \(k=O(\log n)\) also admits an explicit dynamic program to find a bounded completion: process the free coordinates one at a time, keeping an attained group element, a nonzero flag and a predecessor for each stage. Its cost is \(O(ns|G|)\) group operations, with polynomial bit cost per operation.

## Energy outside the pinned sites

With probability tending to one exponentially fast, all nonzero words through \(B\) satisfy, in **both** arms,
\[
                 q(x_{I^c})>B/80 \qquad (|I|\le n/16).          \tag{4}
\]
Here \(x_{I^c}\) has zeros on \(I\). Use the valuation strata and covering cells of the [two-arm estimate](PHYSICAL_OUTPUT_PROJECTION_DECOYS.md). In its notation \(d\) is the ordinary common dyadic divisor of the first arm, \(b=Q/d\), and \(j=v_{1-X}(x/d)<n\). The bound there for \(b\le Q/32\) already excludes all nonzero words through \(B\) with exponentially high probability. For \(b>Q/32\), at fixed \(I\) the bad divided first arm belongs to the ellipsoid
\[
          q(z_{I^c})+\tfrac1{80}q(z_I)\le B/(40d^2).
\]
The divided output belongs to the ball of squared radius \(B/d^2\). A covering cell for the valuation lattice has Euclidean radius at most \(4\sqrt{2n}\), which bounds its radius also in the weighted norm of this ellipsoid. Since \(d<32\), thickening both factors costs a bounded volume ratio. Relative to balls with caps \(B/(40d^2)\) and \(B/d^2\), the ellipsoid costs \(80^{|I|/2}\). The covolume and incidence computation of the cited estimate gives, summed in \(j\),
\[
  \operatorname{poly}(n)\,80^{|I|/2}
       \left[\frac{3.6}{\sqrt{40}}\frac bQ\right]^n.
\]
Summing over all supports of size at most \(n/16\) keeps exponential decay because
\[
 (3.6/\sqrt{40})\exp\!\left(H_{\rm bin}(1/16)+\log(80)/32\right)<0.84 ,
\]
where \(H_{\rm bin}\) uses natural logarithms. Exchanging the two factors proves the output statement. This probability concerns the original mod-four ensemble. Equation (2) holds uniformly conditional on a deeper prefix, so one can impose both events on the same draw.

## Consequences for readout

Suppose the state records \(x_I\) and \(Ay\), with \(t\le n/16\) and (3). Take any global shortest word. In its state there is a nonzero input with the same pinned coordinates and free cost at most \(n(s-1)^2<B/80\). By (4) this strictly improves the original input cost. Therefore **every winner loses its own state**. Retaining all minimum-input-cost predecessors in all states and completing each by its exact cheapest output misses every global minimum. The proof also applies to a score that adds any function of the recorded state to input cost. A coarsening of a state, including a nonlinear function of its entries, keeps the competitor. Exchanging the arms works too, since \(H^{-1}\) is uniform over the inverse prefix and the physical tail estimate is symmetric.

All coordinate output panels are available simultaneously in (3). Thus an adaptive procedure, even one that knows the entire \(H\), can read its next input or output coordinate after seeing the previous values: on each path respecting these sizes there is a cheaper input following the winner's transcript. Output observations are residues modulo \(Q\), or their fixed centered representatives. A full-input choice from a predeclared dense bank is covered as well. Dense rows newly built from the high digits can behave differently: \(A=e_i^{\mathsf T}H^{-1}\) reads a prescribed input coordinate. Linear combinations of predecessors can generate new candidates.

At \(t=0\), the leading half-rank at small \(M_0\) is sharp for covering every state by cheap inputs. An input ball of squared radius \(C nQ\) contains at most \((C'\sqrt Q)^n\) integer points by unit-cube thickening. An onto map to \((\mathbb Z/Q)^k\) has \(Q^k\) states, so at \(k>(1/2+\varepsilon)n\) only a vanishing fraction can be covered for any \(H\). A search for the winning state above this threshold still requires a selection rule.

## An input-computable dual row when a completion is missing

Consider any supplied panel, including one chosen using the entire \(H\). Assume \(s^m\ge2|G|\). If some attained state has no nonzero completion in the free difference box, (1) gives \(S\ge1-|G_I|/s^m\): a single difference has at most \(s^m\) decompositions. Consequently there is a character nontrivial on \(G_I\) with
\[
          \prod_{i\notin I}|\phi_s(b_i/M)|^2\ge(2|G|)^{-1}.
\]
In particular its row satisfies
\[
 \sum_{i\notin I}\min\big(1,s^2\|b_i/M\|_{\mathbb R/\mathbb Z}^2\big)
                   \le C\log(2|G|).                            \tag{5}
\]
Indeed \(|\phi_s(z)|^2\le\exp[-c\min(1,s^2\|z\|^2)]\). For \(\|z\|\ge1/s\) use the geometric sum. Below \(1/s\) average \(1-\cos(2\pi(i-j)z)\) over differences with size between \(s/4\) and \(s/2\), a positive fraction of the \(s^2\) pairs. Thus at most \(O(\log|G|)\) free positions are exceptional, and the total squared centered coefficient on the remaining positions is \(O(M^2\log(2|G|)/s^2)\). Enumerating at most \(Q^k\) characters and testing the rational left side against a sufficiently large fixed multiple of \(\lceil\log_2(2|G|)\rceil\) finds a row satisfying (5) under this promise. At \(Q=n^2,\ k=O(\log n)\) this costs \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\). A row found this way expresses an actual constraint on the input; obtaining a globally minimizing input from its coefficients remains open.

## How much multiplier information a successful panel must carry

At \(M_0=4,t=0\) let an algorithm use the entire \(H\) and private randomness to output a panel \(A\) of at most \(k=O(\log n)\) ordinary rows. Let \(\rho\) be the probability that some state retains a global winner among its cheapest predecessors and that (4) holds. In bits, its output satisfies
\[
       I(H;A)\ge \rho\big[(n-2k)\log_2 n-O(n)\big]-1.        \tag{6}
\]
In the product distribution with the same marginals on \(H,A\) but independent draws, the probability of that event is at most \(p=2(\log_2 Q)[8^n s^{k-n}+Q^k s^{-n}]\) by (2). This bounds the intersection with (4) directly, so the probability of a geometric exception never enters \(p\). The relative entropy between the actual joint law and the product law is \(I(H;A)\). Applying the log-sum inequality on the event and its complement bounds this below by \(\rho\log_2(1/p)-1\), which gives (6). A menu can replace one panel at the cost of subtracting the logarithm of its maximum cardinality in the bracket. For a deeper prefix the same argument with conditional product marginals uses (2). Polynomial-time procedures can output this many bits.

Conversely, for every multiplier in this ensemble and large \(n\), there exists one rank-\(O(\log n)\) output panel for which keeping just one cheapest input per state recovers a shortest word. Given a winner \((x,y)\), expand \(x=\sum_\ell 2^\ell d_\ell\) in signed binary coefficient digits \(d_\ell\in\{-1,0,1\}^n\). Use the rows \(d_\ell^{\mathsf T}H^{-1}\bmod Q\), interpreting multiplication by \(H\) as an ordinary matrix. If \(x'\) shares this state and \(q(x')\le q(x)\), then
\[
 |d_\ell^{\mathsf T}(x'-x)|\le2\sqrt{nB}<Q .
\]
The strict inequality uses \(Q=n^2\) and \(4(1.8)/(\pi\mathrm e)<1\). Congruence forces every digit row to vanish integrally on the difference. Thus \(x^{\mathsf T}(x'-x)=0\), implying \(q(x')=q(x)+q(x'-x)\) and \(x'=x\). There are at most \(1+\log_2(1+\sqrt B)\) rows. This uses the signed-digit span from the [pointwise projection certificates](POINTWISE_CARRY_PROJECTION_CERTIFICATES.md) to isolate the first-arm predecessor.

For a supplied panel protecting a winner uniquely in this sense, the winning state need not be supplied. Use a dynamic program for squared input cost with state \(AHx\), scan integer coefficients of magnitude at most \(\sqrt B\), and keep one cheapest predecessor per state. Reconstruct those inputs, complete each by centering \(Hx\bmod Q\), discard the physical zero, and take the least physical grade. Pure axes exceed \(B\). The scan can use an integer upper bound such as \(nQ\) for its coefficient cutoff. This costs \(Q^k\operatorname{poly}(n,\beta)\), including all failed states. Hence on this native family, acquiring one such panel in the requested time is equivalent under search reductions to finding a shortest word. Equation (6) quantifies the dependence on the full input needed on the random ensemble.

## Panels rotated by arbitrary powers of the full multiplier

Take \(t=0,\ M_0=4,\ k=O(\log n)\). Allow every output panel of the form \(A(H)=A_0\operatorname{mult}_{H^{j-1}}\), with \(j\) any integer chosen *after* seeing all of \(H\), and \(A_0\) selected from a predeclared quasipolynomial bank. This includes inverse powers. With probability tending to one, every cheapest predecessor in every state of every such panel still misses the first shell.

First suppose \(j\ne0\) and \(v=v_2(j)\le(\log_2 n)/2\). The effective input map is \(A_0\operatorname{mult}_{H^j}\). The power \(H^j\) is uniform above its residue modulo \(4\cdot2^v\). Indeed the dyadic logarithm and exponential identify \(1+4\widehat R\) with \(4\widehat R\), compatibly with its deeper rational powers-of-two filtration. Multiplication by \(j\) on these logarithms pushes uniform measure to uniform measure on \(2^{v+2}\widehat R\); the same assertion holds on reduction modulo \(Q\). Equations (1)–(3) applied to this effective input map give nonzero predecessors through \(n(s-1)^2\) in every state, with failure \(n^{-\Omega(n)}\).

In the other range the effective input map itself is determined by the prefix \(H\bmod M R\) with \(M=\max(4,Q/2^v)\le Q/\sqrt n\); use \(M=4\) also for \(j=0\). This follows from the same power-map calculation. Conditional on that prefix, all minimum-input predecessors in all states belong to a fixed list of at most \(3^n Q^k\) vectors. Indeed in any coset of its full-rank integer kernel \(K_0\) the tied minimizers are distinct modulo \(3K_0\). If two distinct equal-length points \(u,v\) agree there, the point \((2u+v)/3\) belongs to the same coset, is strictly shorter and is nonzero. The argument covers a nonzero requirement in the zero state.

Remove once the exponentially unlikely event in the two-arm estimate containing an affordable nonzero input with ordinary dyadic divisor \(d\ge32\). For any fixed remaining nonzero candidate \(x\), \(xR\) contains \(2dR\) locally at two. Conditional on the prefix, \(Hx\bmod QR\) is uniform on a coset of \(MxR\). This contains a translate of \(64MR\) modulo \(Q\) through each element, and \(64M\mid Q\) for sufficiently large \(n\). Further conditioning on that residue gives independent uniform high coefficients. An integer ball of squared radius \(B\) meets a translate of the \(64M\) grid in at most \([C(1+\sqrt{B/n}/(64M))]^n\) points by cube thickening. Dividing by \((Q/(64M))^n\) bounds the probability that the prescribed \(x\) admits any cheap output by
\[
             [C'(1/n+M/Q)]^n\le n^{-n/2+o(n)} .
\]
This bound includes every centered tie in the output. It holds for the fixed list conditional on each prefix, without conditioning separately on a geometric event. The list and panel counts fit the exponent. Only polynomially many exponents need to be unioned: every unit modulo \(QR\) raised to \(n\) lies in \(1+2R\) modulo \(Q\), since \((R/2R)^\times\) has exponent dividing \(n\). Repeated squaring then shows that \(nQ\) is a period. Together with the small-\(v\) range this proves the claim. A genuinely new high-digit-dependent choice of \(A_0\) remains available to a general algorithm.

The prefix-list argument also applies to any procedure that produces at most \(\exp(o(n\log n))\) complete candidate inputs using a prefix \(M\le Q/n^\varepsilon\), for fixed \(\varepsilon>0\), with arbitrary further completion of their outputs from the full multiplier. The common high-divisibility exception is removed only once.

## Smooth coefficient dependence at every Jacobian rank

The power example extends to a full-input function \(W(H)\) whose \(n\) ordinary output coefficients are integral dyadic polynomials in the \(n\) input coefficients, or ratios of such polynomials with unit denominators on the chosen prefix. Fix a panel \(A_0\) of at most \(k=O(\log n)\) ordinary rows, with effective input map \(A_0\operatorname{mult}_{W(H)}\). Equivalently the output panel is \(A_0\operatorname{mult}_{W(H)H^{-1}}\). Here \(W\) may be singular and need not be a unit. The same conclusion about all cheapest predecessors holds for a quasipolynomial bank. The bank, including the formula for each \(W\), may be chosen after seeing the first \(u=\lfloor(\log_2 n)/4\rfloor\) binary digits of the multiplier. The proof is asymptotic, so take \(u\ge2\).

Conditional on that prefix, the ordinary Jacobian \(J_W\bmod 2^u\) is fixed. Write \(h\) for the number of Smith valuations of \(J_W\) below \(u\), counting only finite valuations. Suppose first that \(h\ge n/2\). For any character of order \(M>s=n/32\), condition further on \(H\bmod 2^b\) for \(b=\lceil(\log_2 M)/2\rceil\). Taylor's formula modulo \(M\) is exactly linear in the remaining perturbation \(2^b z\). This holds also for the stated ratios by expanding the inverse of a unit modulo \(2^{2b}\). In the expression for the row, the derivative is \(L=\operatorname{mult}_a\circ\mathrm{conj}\circ J_W\) with \(a\) primitive modulo two in the ordinary sense \(a\notin2R\). Its image over \(\mathbb Z_2\) contains \(2^u\) times a primitive rank-\(h\) submodule. Indeed the Jacobian image contains \(2^{u-1}\) times such a submodule. Conjugation is integral invertible, and \(2\operatorname{mult}_a^{-1}\) is integral at two. For a primitive submodule \(U\), the saturation of \(aU\) therefore satisfies \(2\operatorname{sat}(aU)\subset aU\). There are \(h\) ordinary coordinate positions giving an odd minor of the resulting saturated submodule.

On those \(h\) positions the linear image contains the full \(2^{b+u}\) grid modulo \(M\). After conditioning on their residues modulo this grid, these coordinates are independent uniform translates of a grid of size \(M/2^{b+u}\ge c n^{1/4}\). Bound the other Fourier factors by one. Equation (1) with the actually attained subgroup gives \(\mathbb E S\le Q^k(c'n^{1/4})^{-h}\) after changing an absolute constant. The low-order characters \(M\le s\) still vanish or have trivial restriction. This proves the cheap-cover conclusion in this case.

If \(h<n/2\), reveal the longer prefix modulo \(M_1=Q/2^u\). Taylor expansion modulo \(Q\) is again linear in the remaining digits. Its image size is at most \(2^{uh}\), by the Smith computation modulo \(2^u\). Thus, conditional on that prefix, at most \(2^{uh}\) possible effective maps have to be considered, each supplying at most \(3^nQ^k\) integral predecessors. The grid-ball calculation of the previous section bounds a cheap completion of each fixed candidate of ordinary dyadic divisor \(d<32\) by \(C^n2^{-un}\). The total probability for these candidates is at most \(C'^n Q^k 2^{-u(n-h)}\). Remove the \(d\ge32\) exception once over the original ensemble. Both cases allow a bank of size \(\exp(o(n\log n))\); at high Jacobian rank the geometric tail event is likewise removed only once. Thus full-precision polynomial dependence, including a choice of chart from the bank after seeing \(H\), need not identify a winner.

For a single arbitrary ordinary row the common-multiplier form is unnecessary. Apply the same proof to the coefficient vector \(W(H)\) of the effective input row itself. For a character of order \(M\) its derivative is an odd scalar times \(J_W\) at that precision. In the low-rank case the list of possible row vectors has the same size bound. Multiple unrelated smooth rows do not automatically have the required rank simultaneously for every nontrivial character combination. Nonintegral coefficient operations, data-dependent branching outside the bank, and integer lattice reduction can also evade this analysis.
