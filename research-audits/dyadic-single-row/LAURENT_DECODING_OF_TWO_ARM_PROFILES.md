# Recovering a native graph line from its two arm profiles

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), with \(n\ge2\) dyadic, and write \(\pi=1-\zeta_{2n}\). In the coefficient metric \(q_0(x)=\operatorname{av}_\sigma|\sigma x|^2\), consider the graph \(y\equiv Hx\bmod QR\), \(Q=2^b\). Suppose its two Hermitian arm values \(h=x\bar x,\ k=y\bar y\) are supplied as field elements. At the native first-minimum cap one can compute a list containing **every mixed field line** that realizes these values, with no search over odd prime factors or allocations. The bounded-error quantum bit cost is \(2^{O(\log^8(2n))}\operatorname{poly}(\beta)\) for arbitrary binary \(Q\), and \(2^{O_\eta(\log^2(2n))}\operatorname{poly}(\beta)\) for \(Q\ge n^{1+\eta}\) at any fixed \(\eta>0\). The list may contain unoccupied lines. The last section gives the exact remaining norm equation and cases where it can be solved.

## An integral circle point in a dyadic residue class

Write \(\operatorname{GM}(t)=|N_{K/\mathbb Q}t|^{1/n}\) for totally positive \(t\in R\cap K^+\). Suppose \(J=(\pi^a)\), \(a>0\), and both \(t\) and \(u_0\) are units at \(\pi\). We seek all integral \(u\) with
\[
                   u\bar u=t,\qquad u\equiv u_0\bmod J.
\]
For \(l\ge1\) let \(D=2l+1\). A sufficient test for a list of at most \(2l\) elements is
\[
         D\,(\operatorname{GM} t)^{l(l+1)/D}(NJ)^{-2l/n}<1.       \tag{1}
\]
The ordinary coefficient lattice of \(R\) has covolume one. Use the free Laurent-polynomial module with basis \(1,T^j,t^jT^{-j}\) for \(1\le j\le l\). Evaluation on this basis gives \(1,u^j,\bar u^j\), integral away from \(\pi\). At \(\pi\) replace its localization by the lattice with basis
\[
             T^{-l}\pi^{-aj}(T-u_0)^j,\qquad 0\le j\le2l .
\]
The new local functions also evaluate integrally. Before the factors \(\pi^{-aj}\), the bases give the same local lattice by triangular translation and the unit property of \(t\). The enlarged global module therefore has index \((NJ)^{l(2l+1)}\) over the original one. It can be constructed by HNF between the original module and \(\pi^{-2al}\) times that module, imposing the displayed local basis condition at the required dyadic precision. This needs no factorization of \(t\).

At every embedding give the coefficient of the \(+j\) or \(-j\) basis function squared weight \(D\,t_\sigma^j\), including \(j=0\). At \(u\) the squared evaluation norm is exactly one. The squared normalized determinant of the free starting module is \(D(\operatorname{GM}t)^{l(l+1)/D}\). Its finite enlargement supplies the factor \((NJ)^{-2l/n}\). If (1) holds, evaluation vanishes on the first canonical filtration term of this module: a nonzero evaluated ideal is integral and has squared scale at least one. Multiply any nonzero Laurent polynomial in the term by \(T^l\); factor the resulting degree-\(\le2l\) polynomial over \(K\), and test its nonzero field roots against both input conditions. The exact Gram is rational by normalized trace. Integer powers clear the test, and all HNF, Gram, factoring and verification data have polynomial bit length in \(\beta,n,l\). The variable-rank filtration bound is \(2^{O((D^2\log(2n)+D^4)^2)}\operatorname{poly}(\text{written bits})\). [Canonical filtration evaluation](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration) · [Variable-rank cost](FOLDED_PHYSICAL_WORD_DECODING.md) · [Earlier positive-power phase interpolation](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

## The full range of native moduli

Set \(e=nb\) and \(v=\min(e,v_\pi H)\), with \(v_\pi 0=\infty\). Axes can be handled directly: \(x=0\) requires \(y\in QR\); \(y=0\) requires \(x\in\pi^{e-v}R\). The squared axis minima are \(Q^2\) and \(2^{\lceil2(e-v)/n\rceil}\), respectively. For the latter, write \(e-v=an/2+s,\ 0\le s<n/2\). The factor \((1+i)^a\) scales squared length by \(2^a\). If \(s>0\), all roots are excluded and \(1+i\) attains grade two. This also gives explicit axis witnesses. In particular a valid first-minimum cap is
\[
         B=\min\{Q^2,\;2^{\lceil2(e-v)/n\rceil},\;2nQ\},
\]
using the ordinary Hermite bound and graph covolume \(Q^n\). A smaller given incumbent is allowed. For the axis norm tests, through this cap all nonzero axis words have their exact minimum grade. A surviving axis of the second kind with \(s>0\) has, after scaling down, at most two signed unit coefficient positions; enumerate and verify them. In the other cases the normalized axis winners are roots. If \(Q=1\) the full coefficient lattice has only root axes at its minimum.

For a mixed word require both supplied values to be totally positive algebraic integers with \(\operatorname{av}(h+k)\le B\). Put \(g_x=v_\pi(h)/2\), \(g_y=v_\pi(k)/2\); reject nonintegral values. Both are below \(e\), since a nonzero arm in \(QR\) costs at least \(Q^2\). Consequently \(g_y=g_x+v<e\) is necessary. Normalize \(x'=x/\pi^{g_x},\ y'=y/\pi^{g_y}\), and put
\[
 \alpha=h/(\pi\bar\pi)^{g_x},\quad \beta'=k/(\pi\bar\pi)^{g_y},
 \quad t=\alpha\beta',\quad J=(\pi^{e-g_y}).
\]
Then \(u=y'\bar x'\) is an integral point of the preceding circle with \(u_0=(H/\pi^v)\alpha\bmod J\). This gives the original slope \(y/x=\pi^v u/\alpha\) on every true line.

Write \(S=(\operatorname{GM}t)^{1/2}\) and \(j=(NJ)^{1/n}\). From AM–GM on the named arm costs,
\[
 S\le (B/2)2^{-(g_x+g_y)/n},\qquad
 j=Q\,2^{-g_y/n}.
\]
With \(z=2^{v/n}\), the two axis bounds give \(\sqrt S/j\le \min(\sqrt{z/2},1/\sqrt z)\le 2^{-1/4}\). For \(K_0=2l\) and \(\theta=(K_0+2)/(2(K_0+1))\), the left side of (1) is \((K_0+1)(S^\theta/j)^{K_0}\). Since \(S\le Q^2\), taking \(K_0\) even of order \(1+\log Q\) with sufficiently large absolute constant makes (1) strict.

For \(Q\ge n^{1+\eta}\) there is a fixed-degree choice. From \(g_y=g_x+v\) and \(1-2\theta<0\),
\[
 S^\theta/j\le (B/2)^\theta z^{1-\theta}/Q
       \le n^{(3\theta-1)/2} Q^{(\theta-1)/2}.
\]
For the last bound maximize the minimum obtained from \(B/2\le nQ\) and \(B/2\le Q^2/z^2\); their crossing is \(z=\sqrt{Q/n}\). Any fixed even \(K_0>4/\eta\) works for all sufficiently large \(n\). Bounded exceptional degrees have fixed ordinary dimension and can alternatively use the written test with larger constant degree once \(Q\) is sufficiently large; finitely many remaining moduli are direct. In particular degree six suffices asymptotically at \(Q=n^2\). For \(Q<n^2\) use \(K_0=O(\log(2n))\). When \(H\) is a dyadic unit, \(v=0\) and \(K_0>2/\eta\) suffices in the fixed-degree regime.

One uniform choice is to try successive even \(K_0\) until the exact determinant comparison succeeds. For \(K_0=6\), the displayed bound gives \(7(S^\theta/j)^6\le7n^{15/7}Q^{-9/7}\). Failure implies \(Q\le7^{7/9}n^{5/3}\), so the \(O(1+\log Q)\) guarantee then costs only \(O(\log(2n))\) degrees. In a fixed \(Q\ge n^{1+\eta}\) regime the earlier constant-degree success applies to the same loop.

## Occupancy of a recovered line

For each original slope \(r\), compute by HNF
\[
 I_r=\{x\in R:rx\in R,\ (r-H)x\in QR\}.
\]
First verify \(r\bar r=k/h\). All the compatible physical lifts of the two profiles are exactly \(x\in I_r\) satisfying \(x\bar x=h\), paired with \(y=rx\). This last unary norm equation has its own complexity. The midpoint phase decoder covers a bounded residual normalized cofactor even with many prime factors. More generally, for each conjugate pair of odd primes let \(m,m'\) be the valuations of \(h,k\) at either prime and \(\nu=v_{\mathfrak p}(r)\). The permitted exponent of \((x)\) at \(\mathfrak p\) lies in
\[
       [\max(0,-\nu),\;\min(m,m'-\nu)]\cap\mathbb Z .
\]
The conjugate exponent is its complement in \(m\). Fixed primes have forced half exponents. Thus only prime pairs dividing **both** profiles can leave an allocation choice, and one prescribed-generator test per admissible ideal decides existence and gives its generators up to roots. The signed allocation relation and projected box solver give an alternative with integer dimension bounded by the number of overlapping pairs. [Projected allocation on a recovered slope](LIFTING_MULTIPLICATIVE_NORM_PROFILES_IN_A_DYADIC_GRAPH.md) If the odd profiles \(\alpha,\beta'\) are coprime, then \(x',y'\) are coprime and \((x')\) is exactly the denominator ideal of \(u/\alpha\). Here one prescribed-generator test for \((x'),\alpha\) per recovered line gives full named-profile feasibility and a witness, without factoring the odd support. [Prescribed generators and field realization](NAMED_PROFILE_FIELD_REALIZATION.md) · [Midpoint completion](PRESCRIBED_NORM_FROM_MIDPOINT_PHASES.md) · [Optimization on a supplied multiplicative family](JOINT_MULTIPLICATIVE_EXPONENTS_ON_A_DYADIC_GRAPH.md)

Even profile multiplicities need not be common scalar content. For example take distinct \(p_j\equiv1\bmod 2n\), \(n\ge4\), avoiding \(2^n+1\), put \(p_j=a_j\bar a_j\) in \(\mathbb Z[i]\), \(a=\prod_j a_j,\ A=a\bar a,\ f=1+2X\). Choose the Gaussian associates \(a_j\equiv1\bmod4\), possible since \(8\mid p_j-1\). Take dyadic \(Q>16A^2\) and \(H\equiv\bar a^2 f/a^2\bmod Q\). This has \(H\equiv1+2X\bmod4\). Through grade \(6A^2\), \(a^2y-\bar a^2 f x\in QR\) has length at most \(\sqrt{10}A\sqrt{6A^2}<Q\), hence vanishes. Coprimality forces \((x,y)=(a^2w,\bar a^2fw)\). Nonzero \(fw\) has squared grade at least five by \(|N(fw)|\ge2^n+1\) and AM–GM. Thus the minimum is \(6A^2\), attained only on root choices of \(w\). Both profiles contain the common square \(A^2\); neither winning arm is divisible by \(A\). Reversing any subset of the Gaussian choices gives \(2^{\#\{p_j\}}\) different primitive prospective lines with exactly the same two profiles and grade before applying the graph constraint. The graph itself selects its line. This example distinguishes marginal allocation lists from physical ambiguity.

## A supplied multiplicative family and a coverage bound

Suppose a coset of pairs of totally positive field elements is specified by a base pair and \(h_0\) multiplicative generators with signed exponents. Use the common coprime ideal blocks of the explicit factors and the archimedean logarithms as in the [joint exponent algorithm](JOINT_MULTIPLICATIVE_EXPONENTS_ON_A_DYADIC_GRAPH.md). The additive log-and-order image has rank at most \(h_0\) and nonzero minimum length at least an absolute constant. A nonzero order is integral. A positive unit whose absolute logs are all below \(\log2\) has \(|N(u-1)|<1\), hence is one. Positivity also makes the profile pair unique from this image. For each integral positive arm profile through \(B\), the sum of positive logs is at most \(n\log(nB)\), and the sum of negative log magnitudes is no larger by integrality. Its nonnegative ideal block orders sum to at most \(n\log(nB)/\log2\). Thus the joint affine image has to enter a ball of radius \(O(n\log(2nB))\), regardless of the number of odd ideal factors.

Use the certified image-basis and exponent bounds from that algorithm; approximate its basis and the target by rationals finely enough to preserve coverage in a unit enlargement of the ball and the basis metric within a fixed factor. LLL on the resulting rank-\(h\) basis, \(h\le h_0\), gives every Gram–Schmidt length at least \(2^{-O(h)}\) times its first minimum. Enumerating the translated ball from the last coordinate costs \(2^{O(h^2)}(1+n\log(2nB))^{O(h)}\operatorname{poly}(\beta)\), including rejected prefixes. Test integrality, materialize the bounded profiles by modular powers, and test their traces exactly. For \(h_0=O(\log n)\) and \(\log Q=\operatorname{poly}(n)\) this enumerates the named family in \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\); the circle readout and common-phase completion have their separate costs above.

At \(Q=n^2,\ B=2n^3\), a single positive integral first-arm profile has at most \(2n\,2^{(3/2+o(1))n}\) possible integral first arms. Indeed fixed primes have forced exponents, and a conjugate pair of odd primes of profile exponent \(a_i\) allows \(a_i+1\le2^{a_i}\) allocations. Every odd prime ideal has norm at least \(2n+1\), since reduction preserves the order of \(\zeta_{2n}\). Hence \(\sum a_i\le n\log B/(2\log(2n+1))\). At most \(2n\) roots of unity relate two generators with the same ideal and Hermitian value. For \(V\) preassigned multiplicative cosets of rank at most \(h_0\), packing the separated image bounds the number of affordable positive profiles per coset by \((1+C n\log n)^{h_0}\). For a random \(H\) of fixed mod-16 prefix, each fixed nonzero first arm can occur through \(B\) with probability at most \((C'/\sqrt n)^n\). Thus a quasipolynomial bank with \(h_0=O(\log n)\), chosen independently of the free digits, misses every affordable nonzero word with probability \(1-n^{-n/2+o(n)}\). The estimate permits arbitrarily large generator heights and support. An input-dependent family constructed from the full Gram still needs its own coverage or acquisition argument. [Native incidence and common finite data](ADELIC_BRACKETS_FOR_SIMULTANEOUS_CONGRUENCES.md#a-native-test-of-predictor-acquisition)

A Gaussian check at \(n=2,Q=16\) exhausted the 256 graph multipliers and their mixed words through \(B=\min(64,2^{8-v})\). The 3,816 occupied triples \((H,h,k)\) had 4,304 distinct slope occurrences in total. Direct integer-circle enumeration at each triple tested the normalized residue and contained every physical slope. The largest circle list had two elements; the largest degree required by the exact determinant inequality (1) was four. This tests normalization, inclusion and the list bound. It uses explicit circle enumeration in place of quantum filtration.
