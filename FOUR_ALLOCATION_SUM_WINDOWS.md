# Four allocations at a common prime sum

Let \(\sigma:\mathbb Z^n\to\mathbb F_p\) be the original additive prime check. Write \(q(x)=\|x\|^2\) and let \(\mu\) be the squared length of a shortest nonzero word in its kernel. At a threshold \(B\le\mu\), a set of admissible half-allocations on a fixed parent has a superlinear prime sumset. This gives a uniform gap in its Hadamard comparison with the opposite half. At a looser cap the same argument constructs a shorter native difference on a sufficiently dense interval with a named-label decoder. The operation covers different physical parents whenever their records obey the two-set hypotheses below.

## Conditioning four actual lifts on one sum

Take finite nonempty **sets of distinct physical lifts** \(A,C\). Draw \(X,Y\) independently and uniformly from them. Put \(T=\sigma(X+Y)\). Draw \(X',Y'\) independently of the first pair conditional on that same \(T\), with the joint conditional law of \(X,Y\). The four records give the native word \(\Delta=X+Y-X'-Y'\). For \(V_A=\mathbb E\|X-\mathbb E X\|^2\) and \(V_C\) defined likewise, total variance gives
\[
 \mathbb E q(\Delta)=2\mathbb E\operatorname{Var}(X+Y\mid T)
 \le 2(V_A+V_C).
\]
Here vector variance means the trace of the covariance. The same identity holds for any fixed positive definite quadratic energy. Put \(\gamma=1-2(V_A+V_C)/B\). Markov's inequality gives \(\Pr[q(\Delta)<B]\ge\gamma\).

Let \(M=|\sigma(A)+\sigma(C)|\), \(P=|A||C|\), \(r(z)=|\{(x,y):x+y=z\}|\), and \(E(A,C)=\sum_z r(z)^2\) in the **physical** additive group. At a label \(t\), put \(m_t=\sum_{\sigma z=t}r(z)\), \(e_t=\sum_{\sigma z=t}r(z)^2\). Then
\[
 \Pr[\Delta=0]=\frac1P\sum_{m_t>0}\frac{e_t}{m_t}
       \le \frac1P\sum_{m_t>0}\sqrt{e_t}
       \le\frac{\sqrt{M E(A,C)}}P.                                  \tag{1}
\]
The first inequality uses \(e_t\le m_t^2\). We obtain
\[
 \Pr[0<q(\Delta)<B]\ \ge\
 \left[\gamma-\frac{\sqrt{M E(A,C)}}P\right]_+.                     \tag{2}
\]
A successful trial outputs the physical difference. It can be checked using the original norm and prime row.

For a subset \(A\) of an injective affine image of a Boolean cube, suppose its physical pair sums agree exactly when the original cube pair sums agree. Coordinatewise selection between two fixed values on each variable site has this property. The cube energy bound of Kane and Tao gives \(E(A,A)\le |A|^\lambda\) with \(\lambda=\log_2 6\). Two possibly different such cubes have \(E(A,C)\le\sqrt{E(A,A)E(C,C)}\), by Cauchy–Schwarz on the multiplicities of physical differences. Set \(\theta=4-\lambda=1.415037\ldots\). At \(B\le\mu\), if \(\gamma>0\), (2) proves
\[
 M\ \ge\ \gamma^2 (|A||C|)^{\theta/2}.                             \tag{3}
\]
For two subsets of a common cube the cube bound applies separately even if the subsets have very different occupancies. No assumption about the prime distribution or genericity of the embedding occurs in (1)–(3). [Kane and Tao, *A bound on partitioning clusters*](https://arxiv.org/abs/1702.00912)

## Uniform gap in the half-allocation comparison

Consider a represented nonzero coefficient word \(f\), \(q(f)\le B\), on \(m\) blocks, with the canonical split on a maximum-energy pivot of energy \(b_*>0\). Away from the pivot, the left allocation has each digit either \(0\) or the corresponding digit of \(f\). On the pivot its values are fixed. All allocations, and any subset \(A\) of them, lie on a sphere of squared radius at most \((q(f)-b_*)/4\) around the coordinate midpoint. Their variance is at most this squared radius. Distinct left allocations have difference of squared length at most \(q(f)-b_*<B\). Thus at \(B\le\mu\) their prime labels are distinct, on native and foreign parents alike. For \(C=A\), a valid uniform choice for \(\gamma\) is
\[
 \gamma_0=1-\frac{q(f)-b_*}{B}\ \ge\ \frac1m .
\]
The bound applies to every further subset of the retained allocations. [Construction of the pivot and the normalized splits](NORMALIZED_BLOCK_ALLOCATION_PHASES.md)

Write \(S\) for the complete left-label set on \(f\), \(D=|S|\). For any nonzero cyclic step \(d\), let \(L\) consecutive labels in that step be contained in \(S\), with \(L\le p\). Take the \(L\) corresponding lifts for \(A\) in (3). Their prime sumset has size at most \(2L-1\). Hence
\[
 L\le L_0=(2/\gamma_0^2)^{1/(\theta-1)}.
\]
In particular \(L_0\le (2m^2)^{1/(3-\log_2 6)}\). If \(p\le L_0\) the original residue register itself has this polynomial size. Otherwise \(S\) is proper and, in the cycle of any step \(d\ne0\), every run in \(S\) has at most \(L_0\) members. There are at least \(D/L_0\) runs. Each contributes one boundary point, proving \(|S\cap(S+d)|/D\le 1-1/L_0\). This bound holds for every step simultaneously.

For \(\delta=\sigma f\), the reflected right labels are \(S-\delta\). With \(\Phi_t=D^{-1}\sum_{s\in S}\exp(2\pi i ts/p)\), character orthogonality gives
\[
 \frac{D}{p}\sum_t|\Phi_t|^2\exp(2\pi i t\delta/p)
   =\frac{|S\cap(S+\delta)|}{D}.
\]
Thus the exact comparison is one on a native parent. It is at most \(1-1/L_0\) on every foreign parent in the large-\(p\) branch. An exact higher-copy version takes \(\ell=\lfloor L_0\rfloor+1\le p\). Its value
\[
                 D^{-1}\sum_{s\in\mathbb F_p}
                      \prod_{j=0}^{\ell-1}1_S(s+j\delta)
\]
is the native indicator. Freezing allocations on further complete blocks decreases the variable energy and strengthens the bound, at the cost of reducing \(D\). Both the overlap and the longer product require the different copies to meet on a common prime label. The local conditional phase factors alone price a named \(t\). Conditioning four copies at a jointly sampled *unnamed* sum is priced next on an input-accessible family.

## Dense decodable intervals can be processed before choosing a sum

Let \(W_A,W_C\) be known intervals in the same progression coordinate modulo \(p\). Assume membership of a label in the two selected sets can be tested at that label, returning its designated physical lift on acceptance. Use one lift per accepted label. The sets of these lifts must satisfy the variance and energy hypotheses above. They may be given by two independent tower decoders. Thus no common parent need be supplied. Write \(\alpha_A=|A|/|W_A|\), \(\alpha_C=|C|/|W_C|\). The cost of a named test and its returned physical lift is part of the algorithm.

First draw the two accepted labels independently by rejection. Given their sum \(t\), sample a uniform ordered pair in \(W_A\times W_C\) at that sum, repeating until both named tests accept. This is the required conditional second pair even if it is usually hard to hit that sum from independent unconstrained draws. Write \(M_t\) for the total number of window pairs at \(t\). Averaging over the first pair gives an expected number of proposals
\[
  \sum_{m_t>0}\frac{m_t}{P}\frac{M_t}{m_t}
        \le\frac{|W_A||W_C|}{|A||C|}
        =(\alpha_A\alpha_C)^{-1}.                                  \tag{4}
\]
The initial draws cost \(\alpha_A^{-1}+\alpha_C^{-1}\) in expectation. A conditional pair in two intervals can be sampled exactly in polynomial bit time. Subtract the two starts, divide by the progression step, and use representatives in intervals of lengths at most \(p\). The coordinate sum has at most two integer lifts at the requested residue. Each lift gives an interval of allowed first coordinates. Choose a lift in proportion to its interval length, then sample there uniformly. Equation (4) extends to any written containers with an efficient uniform conditional pair sampler.

For example take the same window \(W\) of length \(H\) on both sides, or a container with \(|W+W|\le K H\) and the stated sampler. For one designated-lift population in \(W\) assume a known density lower bound \(\alpha>0\), a certified variance gap \(\gamma>0\), and Boolean cube energy as above. An interval allows \(K=2\). Either
\[
 H\ \le\ \left(\frac{4K}{\gamma^2\alpha^\theta}\right)^{1/(\theta-1)}
\]
and the entire window can be priced by scanning its named labels, or (2) gives success probability at least \(\gamma/2\) per four-lift trial, since \(M\le KH\) and \(|A|\ge\alpha H\). The expected number of named tests to obtain a strictly shorter word in the second case is \(O(1/(\gamma\alpha^2))\). This uses independent restarts, and the expectation bound holds even when trial cost and success are correlated. Consequently this window has a quasipolynomial total price when its decoder, \(K,\gamma^{-1},\alpha^{-1}\) do. A claimed density or variance bound is an input hypothesis or requires its own certificate.

## Choosing a window from forward samples, with no supplied center

There is a second use of the growth bound in which the algorithm never tests membership in the cube cloud used to prove density. Suppose \(B\le\mu\). Let \(W\) be any arithmetic interval of length \(H\) and nonzero step \(d\) in \(\mathbb F_p\). Suppose \(W\) contains a winning key for an input-priced named-key completion, and contains at least \(\alpha H\) distinct labels from a two-valued physical cube cloud with \(4V\le(1-\gamma)B\) on the selected lifts in \(W\). The lifts, their parent, the interval endpoints and the winning key may all be unknown. For any subset of a canonical parent cloud one may take \(\gamma=1/m\); for a packet of variable energy at most \(B/5\) one may take \(\gamma=4/5\). By (3) on those actual lifts,
\[
                 H\le h=\left\lceil
                 \left(\frac{2}{\gamma^2\alpha^\theta}\right)^{1/(\theta-1)}
                 \right\rceil .                                      \tag{5}
\]
Indeed \(M\le2H\) while \(M\ge\gamma^2(\alpha H)^\theta\). Valid lower bounds on \(\alpha,\gamma\) give a usable upper bound \(h\).

Draw a label \(R\) from **any** input-priced forward law. For a given step \(d\), query named completions at \(R+jd\), \(|j|<h\), verifying the original word and energy at each hit. If \(R\in W\), a winning key is in this list even if \(R\) is foreign and the probability of drawing the winning key itself is zero. For an input bank of steps try them all. If the union of the favorable intervals of those steps has forward mass at least \(\beta\), one trial succeeds with probability at least \(\beta\). No individual interval needs appreciable mass. The cap \(h\) can be replaced by a direct scan when \(p\le 2h\).

Even the step need not be supplied for a **single** favorable interval of appreciable mass. Draw two independent forward labels \(R,R'\). If they are distinct and both in \(W\), then \(R'-R=jd\) for some \(0<|j|<h\). In the large-\(p\) case invert each such \(j\) modulo \(p\), try that step, and scan around \(R\) as above. The work is \(O(h^2)\) named calls, and the success probability is at least
\[
 \Pr[R\in W]^2\left(1-\sum_{a\in W}\Pr[R=a\mid R\in W]^2\right).
\]
Only two measured forward labels enter the choices. They can both miss the minimum. Multiple disjoint favorable intervals can be credited by adding their within-interval distinct-pair probabilities. These are quasipolynomial bounds when the stated success probabilities are inverse quasipolynomial and the densities, variance gap, sampler and named completions have the stated costs. The guarantee is for occupied grades. A proof applying it uniformly would need to force this mass on favorable intervals or an alternative cut on the other inputs.

## A constant gap retaining a fixed fraction of the allocation bits

There is an input rule that reduces the required number of matched copies to three while keeping many choices on the same parent. Suppose each nonpivot block contributes at most \(L\) allocation bits, as it does at local support cap \(L\). Let \(D\) be the original product of the local choice counts. Freeze each nonpivot block of energy greater than \(B/5\) at its lexicographically first admissible allocation. At most four such blocks occur. In their original order, pack the remaining nonpivot blocks greedily into packets of total energy at most \(B/5\), opening a new packet when the next block would overflow. Discard packets containing no choices if desired. The sum of the energies of any two consecutive nonempty packets in the original packing exceeds \(B/5\), since the first block of the second packet did not fit in the first. Ten packets would give disjoint pairs with combined energy greater than \(B\). The looser bound of ten packets suffices, also when zero-energy blocks are present.

Use ten fixed chart indices. In chart \(j\), allow all choices in packet \(j\) and freeze all other allocations at their first local choice. Use a singleton allocation if packet \(j\) is absent. Let \(D_j\) be the resulting multiplicity on a represented parent. Frozen choices preserve the original half caps by the canonical local grades. The packet formation needs only its index and current energy in the existing physical-block transfer. It requires neither \(f\) as advice nor advance knowledge of its support. Some chart on every represented \(f\) satisfies
\[
                      \log_2 D_j\ \ge\ (\log_2 D-4L)/10 .             \tag{6}
\]
Indeed the left sides sum over the charts to at least \(\log_2 D-4L\). All ten charts can be used before selecting a winning one.

Write \(S_j(f)\) for one chart's left labels. Suppose \(s,s+d,s+2d\) belong to it, with lifts \(u,v,w\). The word \(r=u-2v+w\) is native. Frozen sites cancel, and each variable digit in \(r\) has magnitude at most twice the corresponding parent digit. Therefore
\[
                  q(r)\le 4B/5 .
\]
If \(r=0\), then \(2v=u+w\) at every physical coordinate. A midpoint belonging to the same two-point coordinate set as its endpoints forces the two endpoints to coincide. Hence \(u=v=w\) and \(d=0\). At \(B\le\mu\) no nonzero-step progression of length three exists. At a looser cap every attained nonzero-step progression produces a nonzero original native word of energy strictly below \(B\).

For \(B\le\mu\) and \(p\) odd, each nonzero-step run now has at most two terms. The normalized comparison with the reflected half is one on every native parent and at most one half on every foreign parent, for every packet chart. The three-copy progression statistic is the exact native indicator. Equation (6) quantifies the representation entropy retained in obtaining this constant gap. At an unknown parent the common-middle constraint still needs a price. Replacing its second-difference congruence by the forced physical equality \(u=v=w\) leaves precisely the original row \(\sigma(f)=0\).

### The earlier almost-Hadamard estimate suffices at constant accuracy

Use the input-generated frequency law \(\nu\) with \(\max_t|p\nu(t)-1|\le\varepsilon\). Write \(D=|S_j(f)|\) on this chart and \(K_\nu(d)=D\sum_t\nu(t)|\Phi_t|^2\exp(2\pi i td/p)\). The exact uniform-frequency comparison is \(K(d)\). Parseval and label injectivity give \(D\sum_t|\Phi_t|^2/p=1\). Consequently, simultaneously in the parent and the displacement,
\[
                       |K_\nu(d)-K(d)|\le\varepsilon.
\]
In particular \(\varepsilon=1/8\) gives unnormalized native response at least \(7/8\) and foreign response of absolute value at most \(5/8\). Normalizing by this same parent's positive \(K_\nu(0)\) gives exactly one on native parents and at most \(5/7\) in magnitude on foreign parents. There is no loss proportional to the number of allocations in this relative frequency estimate. If only a pairwise column-coherence bound \(|\widehat\nu(a)|\le\eta\) for \(a\ne0\) is available, entrywise summation of the \(D^2\) pairs gives an error bound \(D\eta\) instead. The earlier light-difference tensor supplies the required relative frequency bound; an empirical small bank requires its own error proof. [Construction of the relative frequency law](DETERMINISTIC_LIGHT_HAAR_WINDOWS.md)

This also specifies the unnormalized price that would suffice for an initial state. At \(\varepsilon=1/8\), let \(N\) bound the number of represented parents in a chart, each with total input weight one from its block normalization. Set
\[
 \ell=\left\lceil\frac{\log(8N)}{2\log(7/5)}\right\rceil,\qquad
 W(f)=(8/7)^{2\ell}|K_\nu(\sigma f)|^{2\ell}.
\]
Every represented native parent has \(W(f)\ge1\). The total \(W\) on all foreign parents is at most \(1/8\). Hence an **unnormalized** \(W\)-sum on a physical prefix to additive error \(1/4\) decides whether it has a native extension: test whether the estimate exceeds \(1/2\). This gives a positive prefix descent on occupied grades and a root emptiness test on the chart. A preselected-parent pass circuit has a different cost. If a parent-diagonal verifier passes every native parent with probability one, applying it to a source of native mass \(g\) leaves the joint probability of obtaining and passing a native parent exactly \(g\). Repeating the verifier can improve the conditional purity while the initial sampling cost persists. [Explicit coherent comparison and its sampling cost](SIGNED_REFLECTED_ALLOCATION_STATES.md)

The full-entropy run bound and the packet constant gap hold unconditionally for each represented parent. The dense-interval search above concerns windows whose accepted lifts can be obtained before a winning parent is supplied. Coverage by such windows, or an affordable contraction of the common-label comparison over physical prefixes, remains necessary to bound the complete cycle search.
