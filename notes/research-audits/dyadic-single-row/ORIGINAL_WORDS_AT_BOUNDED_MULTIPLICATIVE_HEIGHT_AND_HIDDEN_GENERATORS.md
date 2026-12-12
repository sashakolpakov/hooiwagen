# Original words at bounded multiplicative height and a hidden-generator certificate

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), put \(M=K^+\), \(m=n/2\), and let \(R=O_K\). A unary marked rational lattice supplies a fractional ideal \(I\) and its original metric \(q_\alpha(x)=\operatorname{av}_{M}(\alpha x\bar x)\), with \(\alpha\in M\) totally positive. Write \(g=\operatorname{GM}_{M}\alpha\,(N_K I)^{1/m}\) for its squared determinant scale. A rational target is written as \(t\in K\) in this chart. A cyclic basis of the marking and the trace pairing give the chart in polynomial bit time.

For fixed rational \(C\ge1\), one can list **every original word** \(x\in I\) satisfying
\[
   \mathcal H_t(x)=\operatorname{GM}_{\sigma:M\hookrightarrow\mathbb R}
     \max\{1,\sigma(\alpha (x-t)\overline{(x-t)})/g\}\ \le C.       \tag{1}
\]
The list costs bounded-error quantum \(2^{O_C(\log^2(2n))}\operatorname{poly}(\beta)\) at fixed confidence, including its output and all rejected lines. Here \(\beta\) is the original binary input length. This is an application of the existing binary projective line theorem to a graph with a fixed second coordinate. The earlier [Weil-height enumeration](WEIL_HEIGHT_AND_THE_COST_OF_PROJECTIVE_CHOICES_DOWN_THE_FIELD_TOWER.md) already gives bounded absolute height over the standard cube. Here the target, nonfree ideal and place weights come from the marked input. The hypothesis is on a product over the places. Though the metric is used to define (1), the procedure outputs the words themselves and requires no norm allocation. Its least nonzero original grade gives exact SVP whenever at least one shortest word satisfies (1) at \(t=0\).

Choose a positive dyadic rational \(r\) with \(g\le r\le2g\), using the rational value of \(g^m\). Give \(P=I\oplus R\) the invariant squared norm
\[
       q_\alpha(u-tv)+r q_0(v).
\]
The shear has determinant one, so \(g(P)=\sqrt{gr}\). For \(x\in I\) the line through \((x,1)\) intersects \(P\) in exactly \(R(x,1)\), by its second coordinate. The squared determinant scale of that line is the geometric mean of \(p+r\), where \(p=\alpha(x-t)\overline{(x-t)}\). At each place \(p+r\le 3g\max(1,p/g)\), so (1) puts its line within \(3C g(P)\). Use the theorem listing **all saturated binary lines at a fixed multiple of the ambient determinant scale**, including lines with no short supplied generator. In every returned line with nonzero second component, divide its coordinates to obtain the candidate; check membership in \(I\), (1), and any requested original cap. This normalization restores \(x\) directly. Rational-only endpoints in the line routine may use a fixed outer slack with final exact filtering. For (1), decide every comparison of a conjugate of \(p\) with \(g\) by positive powers; the selected conjugates lie in the same real Galois field. Comparing their product to \(C^m\) times the appropriate power of \(g\) after raising to \(m\) costs polynomially many bits. All equality cases survive. [Binary projective line list](QUASIPOLYNOMIAL_AFFINE_IDEAL_BALLS_AT_EVERY_FIXED_DETERMINANT_MULTIPLE.md#rank-two-unary-flags-and-primitive-integer-grades) and [projective formation](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md)

For example, if \(p/g\le A\) at all but \(k\) places and \(p/g\le P_0\) everywhere, then \(\mathcal H_t(x)\le\max(1,A)\max(1,P_0)^{k/m}\). A constant \(A\), polynomial \(P_0\) and \(k=O(n/\log(2n))\) suffice with no enumeration of exceptional sites. At an original first and zero target, \(q_\alpha(x)\le ng\) and \(p\le mn g\) placewise. Conversely, at zero target the actual integral cofactor \(C_x=(x)/I\) satisfies \(\mathcal H_0(x)\ge (N_K C_x)^{1/m}\) for every nonzero word. This limits which ideals and which shortest words a fixed cutoff covers. For an output-size check in the coefficient cube, a word with \(j\) unit coefficients satisfies \(\mathcal H_0(x)\le1+j\) by arithmetic–geometric mean. If a proposed cutoff divided by \(\log n\) tends to infinity, already these words force more than \(2^{O(\log^2 n)}\) outputs by taking \(j\) between \(\omega(\log n)\) and \(\sqrt n\). This restriction concerns complete lists.

## One-sided generator recovery and exact certification

If \(vR=I\) then \(p_v=\alpha v\bar v\) has geometric mean \(g\). If \(p_v\ge g/C\) at every place, then \(\max(1,p_v/g)\le C p_v/g\), so (1) includes \(v\) regardless of its arithmetic mean. Exact equality of the ideals checks generation. This acquires every generator satisfying the one-sided bound even when its squared length is large. Given an already specified finite collection of invariant rational forms \(q_{w_j}\) on \(R\) for which one is proved shortest, one can further check
\[
         p_v=A+\sum_j B_j w_j,\qquad A>0,\quad B_j\ge0
\]
by rational linear feasibility in the field power basis. For every nonzero \(a\in R\), \(q_{p_v}(a)\ge q_{p_v}(1)\). Since the canonical coefficient norm has minimum one only at roots of unity, equality forces \(a\) to be a root; all roots attain equality. Thus an accepted generator and mixture prove the **entire original first shell** even outside any promise on how the input was presented. The proof of a positive result after this check is deterministic. The quantum enumeration supplies candidates with its stated confidence. The component minimum proofs and the size of any varying bank must be charged when using this certificate.

Here is a growing-minimum example. Fix a dyadic base degree \(s\ge4\), take \(n=s4^l\) and put
\[
    b=\prod_{k=0}^{2l-1}(3+\zeta_{2n}^{\,2^k}),\qquad
    \lambda=99^{-l},\qquad p=1+\lambda b\bar b .
\]
At each quadratic level multiplication by \(3+\zeta\) multiplies the child ideal's squared minimum by ten. In the cycle formula the two constants are \(D_0=4\) and \(p_0=3\): a one-difference word costs at least \((2D_0+p_0)\mu_{\rm child}=11\mu_{\rm child}\), and a single shortest child in one coordinate attains ten. The other multi-difference case has the lower bound ten. Thus \(q_{b\bar b}(a)\ge10^{2l}\) for every nonzero \(a\in R\), with equality at one. The mixture with the coefficient norm gives exactly the roots as the first shell, of squared cost \(1+(100/99)^l\). [Physical cycle for the binomial tower](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md#the-physical-cycle)

To estimate its determinant scale, group the factors into pairs. Conditional on one unit-circle value \(v\) downstairs, average over the four equally weighted lifts \(z^4=v\). For \(X(z)=|3+z||3+z^2|\), the average of \(X^2\) is 100, by averaging the opposite roots twice. Also
\[
   |X(z)-X(-z)|=
   |3+z^2|\frac{12|\Re z|}{|3+z|+|3-z|}\ge3|\Re z| .
\]
The other opposite pair gives \(3|\Im z|\). The average of the two within-pair variances is at least \(9/8\); hence \((\mathbb E X)^2\le100-9/8<99\), uniformly in the downstairs value. Iterating conditional means gives \(\operatorname{av}|b|\le99^{l/2}\), while \(\operatorname{av}|b|^2=100^l\). Therefore
\[
  1\le \operatorname{GM}p\le
    (1+\sqrt\lambda\,\operatorname{av}|b|)^2\le4 .
\]
On \((R,p)\) the squared minimum divided by its determinant scale grows at least as \((1+(100/99)^l)/4\). Every first satisfies (1) at \(C=4\), since \(p\ge1\) and its geometric mean is at most four.

Take any original marked presentation isometric to this example, with its scalar generator hidden. An orbit chart may multiply the ideal by a scalar, transporting the weight inversely. It preserves \(p_v\) for the image \(v\) of one, as well as \(g\). Run the list at four and test generation and the displayed mixture with the computed \(b\bar b\); the native mark fixes the interpretation of \(\zeta\). If the base degree is unspecified, try the at most \(1+\log_2 n\) possible base degrees and the indicated integral number of pairs. The weights and powers have polynomial binary height, even if the presented basis or scalar is tall. This yields a checkable original-metric answer on a class whose normalized minimum need not fit any fixed arithmetic-mean radius. There may be other exact solvers for the same class.

There is another reason to distinguish the graph search from finding a generator by an arithmetic-mean bound. The one-sided bound on \(p_v\) above also puts the reciprocal generator within a fixed dual ball, because \(g\operatorname{av}(1/p_v)\le C\). In the first tower example that alternative already acquires the chart. The following variant makes both arithmetic-mean costs of the named primal and reciprocal generators unbounded.

Let the base degree now grow, for example \(s=4^l\) with \(l\ge1\) and \(n=s4^l\). In the base \(E=\mathbb Q(\zeta_{2s})\) put \(c=1-\zeta_{2s}\), using \(\zeta_{2s}=\zeta_{2n}^{n/s}\), and in the upper field use weight
\[
     p'=c\bar c\,(1+99^{-l} b\bar b).
\]
The previous bounds on the two conditional moments of \(b\) hold **over every base place**. Thus \(1\le g'=\operatorname{GM}p'=2^{2/s}\operatorname{GM}(1+99^{-l}b\bar b)\le8\). The squared minimum in the starting ideal \(c O_E\) is two: this ideal cuts out even parity in the integral coefficient cube, and its firsts are all pairs of distinct signed basis taps. After extension without \(b\) the ideal is an orthogonal sum of copies of this base ideal. With \(b\) the strict quadratic cycle argument at every level gives all its firsts as one occupied lane times a base first: two occupied lanes with at least two nonzero differences cost at least \((2D_0+2p_0)\mu_{\rm child}>10\mu_{\rm child}\), and the one-difference case costs at least eleven. The two metrics therefore share the full upper single-lane shell. The mixture has squared minimum \(2(1+(100/99)^l)\), attained at one and at the other common firsts. For each such input word \(a\), the absolute value of every conjugate of \(ca\) is at most two. Consequently
\[
     \mathcal H_0(a)\le\operatorname{GM}\big(4(1+99^{-l}b\bar b)\big)\le16.
\]
This gives simultaneous coverage of the whole original first shell even when a generator and its reciprocal cannot be located by their own fixed-multiple squared arithmetic means.

Indeed, conditioning on a base embedding, Markov's inequality applied to \(99^{-l/2}|b|\) puts at least half the upper places at value at most two. On those places the reciprocal of \(1+99^{-l}|b|^2\) is at least one fifth. Hence \(\operatorname{av}(1/p')\ge\tfrac1{10}\operatorname{av}_E(1/|c|^2)\ge s/(10\pi^2)\), using the place \(\zeta_{2s}=e^{\pi i/s}\). In the chart where the original generator is one, its normalized squared primal cost is \(q_{p'}(1)/g'\); its reciprocal generator in the metric dual is \(1/p'\), of normalized squared cost \(g'\operatorname{av}(1/p')\). Both diverge. The statement concerns these particular generators. In this example \(c/p'\) is in the metric dual and has normalized squared cost \(g'\operatorname{av}(|c|^2/p')\le8\). A complete dual list followed by inversion with the known numerator \(c\) can therefore also recover the hidden generator. The example separates the two named arithmetic-mean costs, and does not establish a lower bound against this combined solver.

On an arbitrary scalar presentation run (1) at sixteen and verify \(vR=I\) and \(p_v=A c\bar c+B c\bar c b\bar b\) for positive rational \(A,B\) and one of the written tower choices. This equality implies the same common shell and exact grade \(2(A+B100^l)\) in the original lattice. The base parity description and the pure-lane recursion enumerate every physical tie using polynomially many words. The norm inequalities, field identity and ideal equality certify every accepted chart. Numerical root or inverse weights are unnecessary inputs to the search.

## Scalar profiles with a bounded mean absolute deviation

Write \(Y=\alpha x\bar x\) for the physical profile of a nonzero original word and \(J=\alpha (N_{K/M}I)R\). Its ideal norm root is \((N_K J)^{1/n}=g\); it is the original-type unary source for the profile. At squared metric one, apply (1) on \(J\) at a scalar center \(b\) in place of \(t\), so that the new squared determinant scale is \(g^2\). If \(\operatorname{av}|Y-b|\le A g\), Jensen gives
\[
  \operatorname{GM}\max\{1,|Y-b|^2/g^2\}
        \le (1+\operatorname{av}|Y-b|/g)^2\le(1+A)^2 .
\]
This lists all profiles with the stipulated mean absolute deviation at any fixed \(A\); for real profiles the deviation test is exact by sign determination and arithmetic in \(M\). For a first, its mean \(t_0=q_\alpha(x)\) lies in \([0,ng]\). Without knowing \(t_0\), use a grid of \(O(n)\) rational scalar centers of mesh between \(g\) and \(2g\) to approximate it within \(g\), increasing \(A\) by at most one. Compute and test the actual mean for every returned positive real profile.

In particular any fixed bound on \((t_0^2-(\operatorname{GM}Y)^2)/g^2\) suffices for this profile acquisition. Indeed Cauchy–Schwarz on \(|\sqrt Y-\sqrt{t_0}|(\sqrt Y+\sqrt{t_0})\) gives
\[
 (\operatorname{av}|Y-t_0|)^2
   \le 4t_0\big(t_0-(\operatorname{av}\sqrt Y)^2\big)
   \le4(t_0^2-(\operatorname{GM}Y)^2).
\]
This extends the earlier unique-profile cutoff with a complete projective list and permits several profiles on the same trial. With a given cofactor floor \(N_K C_x\ge D\) one may instead use the known cap \(U\) as center: \(t_0\le U\) and \(\operatorname{GM}Y\ge gD^{1/m}\); if \(U^2-(gD^{1/m})^2\le A g^2\), both the deviation from \(t_0\) and the shift \(U-t_0\) are bounded by a constant depending only on \(A\) times \(g\). This version needs a single profile list and no full real parity. Profile realization on the actual ideal retains its separate class and output costs; direct word lists in (1) avoid that inverse step. [Earlier sharp uniqueness and grade grid](POSITIVE_PROFILE_LIFT_AT_THE_UNIQUENESS_THRESHOLD.md#searching-near-a-positive-profile-ray-without-a-residue-or-a-known-grade) and [original norm realization](ONE_LIST_FOR_ORIGINAL_HERMITIAN_PROFILES_OF_PRESCRIBED_REAL_IDEAL_PARITY.md)

A cofactor floor alone does not generally put a first in the last test. For example, in the canonical unitary class ensemble, outside a proportion exponentially small in \(n\), every original word through squared grade \(n\) has mean absolute profile distance at least \(cn\) even from its best scalar. This follows from the earlier distance theorem for proper CM subfields, which include scalars in their real spans. For a first this puts the squared mean–GM gap above \(c^2 n^2/4\) by the displayed Cauchy–Schwarz bound, whereas \(g=1\). Even the exact cofactor of that first would not make a fixed-gap test pass there. [Distance of canonical profiles from proper subfields](../../IDEAL_CLASS_MINIMUM.md#distance-from-every-proper-cm-subfield)
