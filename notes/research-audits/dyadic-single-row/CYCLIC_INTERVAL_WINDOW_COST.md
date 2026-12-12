# Interval lower bounds for the original scalar search in a cyclic cube

Alexander Kolpakov

In a unary cyclic-cube compiler output write \(V=F^{-1}L=\mathbb Z^n+\mathbb Z v\), with prescribed generator \(v=F^{-1}de\) of order \(Q\) modulo the cube. For \(0<k<Q\) the least squared cost at integer label \(k\) is \(\sum_i\operatorname{dist}(kv_i,\mathbb Z)^2\). The zero label has nonzero minimum one. Here intervals are consecutive integers in the **original generator label**; identifying signs and restricting to the positive half is allowed. [Compiler and original labels](SAME_RANK_CYCLIC_CUBE.md#recovering-the-original-shortest-word)

On each interval grant an exact joint minimum for every chosen set of sites \(T\), \(|T|\le h\). All sites of \(T\) use one integer label, and are scored with a PSD form \(Y_T\). The argument covers both minimization over integral representatives there and scoring their coordinatewise centered representatives. Sum any of these minima subject to \(\sum_T E_T^{\mathsf T}Y_TE_T\preceq I\), where \(E_T\) extracts the sites. The sets and forms may depend on the input and the interval. Different sets minimize separately.

**Theorem.** For every dyadic \(n\ge4\) and \(1\le h\le n-2\), there are polynomial-bit accepted compiler inputs and scales \(s\ge2^n\) on which a complete exclusion by these interval floors at half the true squared minimum needs \(\Omega(s^{(n-h-1)/2})\) intervals. At the true minimum, every interval containing three of the addresses constructed below has lower floor less than one hundredth of that minimum. The source is the coefficient cube with known minimum one, and the entire compiled first shell has \(2n\) words. Thus the bound is for this certificate even on an input permitting direct recovery.

## An accepted pencil on the cube

Put \(R=\mathbb Z[X]/(X^n+1)\), \(e_i=X^i\), \(m=(2n)!\), and
\[
 Y=\frac2{1-X}=1+X+\cdots+X^{n-1},\qquad W=1-m+mY.
\]
Supply the basis \(W,e_1,\ldots,e_{n-1}\) of \(L=R\), of ordinary determinant one. The first local tuple \(W_0=W\) generates at every prime over \(E_0=m\), since \(W\equiv1\bmod mR\); it can be retained by the local CRT step. Multiplication by \(W\) has distinct eigenvalues across all embeddings because it is a nonconstant Möbius function of \(X\). Every eigenvector has nonzero value on every ordinary coordinate and \(e=1\) evaluates to one at every embedding. Thus the first generic perturbation coefficient, zero, passes both the original right-cyclicity test and the optional all-coordinate left-cyclicity tests. [All-coordinate variant](POLYNOMIAL_BIT_PATH_CHARTS.md#a-single-path-for-the-all-input-reduction)

We have \(d=1\), \(F=s+W\), \(v=F^{-1}1\), \(Q=N(F)\), and \(\|W\|_{\rm op}\le w=1+mn\). Enlarge \(s\) on the compiler's coprime arithmetic progression as specified below. Its least-scale convention can instead be forced above the same cutoff by supplying a larger valid binary incumbent. At \(s\ge200w\),
\[
 (s+w)^{-2}\le\mu(V)\le(s-w)^{-2}.
\]
Every source axis has the same transformed cost by rotation, and every other nonzero source word has grade at least two, so the transformed axes are the complete first shell. With \(A=s+1+m\), \(A'=s+1-m>0\) we have \(F=(A-A'X)/(1-X)\) and \(Q=(A^n+(A')^n)/2\ge(s+1)^n\). For every integral polynomial \(P\), the source word \(P(W)\) gives original label \(P(-s)\bmod Q\), since \(W=-s\) in \(R/FR\).

## Interpolation on any chosen sites

For \(j\ge1\), the coefficient of \(Y^j\) at site \(i\in\{0,\ldots,n-1\}\) is a polynomial in the integer \(i\), of degree \(j-1\) and leading coefficient \(2^{j-1}/(j-1)!\). The case \(j=1\) is constant one. At \(i\ge1\), consecutive coefficients of \(Y^j\) differ by twice the coefficient of \(Y^{j-1}\) at \(i\), because \((1-X)Y^j=2Y^{j-1}\). Discrete antidifferentiation with the actual constant at \(i=0\) gives the assertion.

For \(T=\{i_1<\cdots<i_b\}\), \(1\le b\le h\), the integer matrix of site coefficients of \((mY)^j\), \(1\le j\le b\), has determinant
\[
 D_T=\prod_{j=1}^b\frac{m^j2^{j-1}}{(j-1)!}
                 \prod_{a<c}(i_c-i_a)\ne0 .
\]
Every \(D_T\) divides \(M=(2m)^{n(n+1)}(n!)^{n^2}\), as its numerator before the factorial divisions divides \(M\). Consequently any source word with all coefficients divisible by \(M\) agrees on \(T\) with an **integral** polynomial \(P_T(W)\) of degree at most \(b\). Solve the evaluation system by Cramer's rule and substitute \(mY=W+m-1\).

Uniform bounds can be fixed without listing the subsets. Put
\[
 Z_*=nM w^n,\qquad C_*=n!(mn)^{n^2} Z_*,
 \qquad K=10n^2 C_*(2m+2)^n(2w+2)^n .
\]
A zero-one sum of at most \(n\) signed powers \(MW^j\), \(0\le j<n\), has Euclidean norm at most \(Z_*\). Each entry in the interpolation matrix has absolute value at most \((mn)^n\) by the convolution bound. The adjugate formula with \(|D_T|\ge1\) bounds each coefficient in the \((mY)^j\) basis by \(C_*\). Expanding the binomials therefore bounds the coefficient \(\ell_1\) norm of \(P_T\) by \(K\), and the physical Euclidean norm of the source difference by \(K\). For nonnegative digits bounded by \(d_0\), the two bounds scale by \(d_0\) by linearity. The logarithm of \(K\) is polynomial in \(n\).

## Separated addresses at the first minimum

Take the first accepted progression member above \(\sqrt s\ge1000nwK\), \(s\ge2^n\), and put \(d_0=\lfloor\sqrt s\rfloor\). The progression modulus, requested lower bound and resulting member have polynomial bit length. For digits \(0\le d_j\le d_0\) construct
\[
 z=M\sum_{j=h+1}^{n-1}d_j(-W)^j,\qquad
 k_z=M\sum_{j=h+1}^{n-1}d_j s^j .
\]
These actual addresses satisfy \(0\le k_z<Q/4\) since \(k_z\le2M\sqrt s\,s^{n-1}\) and \(\sqrt s>8M\). They are distinct by radix uniqueness and have separation at least \(M s^{h+1}\). Discard zero.

If an interval contains three such addresses, take a middle one, \(k_z\). Given any \(T\) as above use its interpolant. The source word \(z-P_T(W)\) has label \(k'=k_z-P_T(-s)\), with \(|k'-k_z|\le K\sqrt s\,s^h<s^{h+1}/4\). Hence the actual integer \(k'\) belongs to the same interval of nonzero labels. The source difference has zero coefficient on every site in \(T\). Consequently each such coefficient of the physical representative \(F^{-1}(z-P_T(W))\) has magnitude at most
\[
 \|F^{-1}-I/s\|_{\rm op}\,K\sqrt s
 \le\frac{wK\sqrt s}{s^2(1-w/s)}
 <\frac{1}{500ns}.
\]
These coordinates already are their centered representatives. The squared Euclidean norm on \(T\) is at most \(1/(250000ns^2)\). For each local PSD form the attained score is at most this quantity times \(\operatorname{tr}(Y_T)\); the trace budget sums to at most \(n\). Thus all the local floors together are strictly less than \(\mu(V)/100\).

There are \((1+\lfloor\sqrt s\rfloor)^{n-h-1}-1\) nonzero addresses. Each interval certified through the smaller cap \(\mu(V)/2\), where there are no affordable nonzero labels, contains at most two. At the first minimum each interval containing three requires a further split or a different certificate. Whole-word carry conditions, input recognition and algorithms that act jointly across the different scalar minimizers used above remain outside the count.

## Source digits that certify whole original-label intervals

This test applies to any prescribed-generator cyclic pencil. In the general notation \(D=rn\), let \(d=[R^r:L]\), \(F=sI+W\), and \(C=[e,We,\ldots,W^{D-1}e]\) in ordinary coefficients. Put \(\Delta=|\det C|>0\), \(\delta=d\Delta\), and \(A_0=\operatorname{sign}(\det C)\operatorname{adj}(C)=\Delta C^{-1}\). For a source word \(x\in L\), its label \(k\) means \(x\equiv k d e\bmod FR^r\). Then \(a=A_0x\in\mathbb Z^D\) satisfies
\[
             \delta k\equiv f(x)=\sum_{i=0}^{D-1}a_i(-s)^i\pmod Q .
\]
Indeed \(d\Delta x=dCa\), and each \(dW^ie\) has label \((-s)^i\). The generator has order \(Q\). The pencil's exceptional-prime removal gives \(\gcd(\delta,Q)=1\).

Let \(H\ge1\) bound \(\|A_0x\|_\infty\) throughout the cap. For source squared radius \(B\) take \(H=\lceil\sqrt B\,\max_i\|(A_0)_{i,*}\|_2\rceil\), increased to one if necessary. For a requested compiled squared cap \(b\) use \(B=(s+\|W\|_{\rm op})^2 b\), with any certified upper bound for the operator norm. Require
\[
                 s>8H+2,\qquad 2Hs^{D-1}<Q/2 .
\]
They can be tested on the actual data. With a fixed source cap, both can be enforced at polynomial bit cost in the compiler by also taking \(s\ge 2D\|W\|_{\rm op}\) and \(s>8dH+2\), since \(Q\ge(s-\|W\|_{\rm op})^D/d\ge s^D/(2d)\). Consequently the *centered integer* representing \(\delta k\bmod Q\) equals the literal evaluation \(f(x)\). Its signed radix-\((-s)\) digits are exactly the \(a_i\): repeated centered remainders recover them uniquely since \(|a_i|<s/2\).

In particular, if \(x\ne0\) and its highest nonzero digit is \(a_j\), the lower powers contribute less than \(s^j/2\), giving
\[
              s^j/2<|f(x)|<2H s^j .
\]
These bounds permit rejecting any original-label interval whose centered, multiplied image misses all the displayed bands. In the cube example above one can use \(\|x\|_2\le2\) even at the true minimum. By Hadamard's bound on the columns \(W^ie\), both \(\Delta\) and the row norms of \(A_0\) are at most \(n!w^{n(n-1)/2}\) times \(n\). Our \(M\) gives \(\delta M>2H\); increase \(s\) on the same progression if necessary until \(2\delta M\sqrt{s}<s/2\) and \(2\delta M\sqrt{s}\,s^{n-1}<Q/2\). Every nonzero constructed address with highest index \(j\) lies in
\[
                 [M s^j,\, 2M\sqrt s\,s^j] .
\]
After multiplication by \(\delta\), the entire interval lies strictly between \(2Hs^j\) and \(s^{j+1}/2\) and undergoes no wrap. Thus only \(n-h-1\) original-order intervals certify the exclusion of **all** the preceding addresses by the source test. Other parts of the original label space still require their own test.

**Exact interval optimization when a few low digits are unknown.** Fix an inclusive integer interval \(I=[l,u]\subseteq[1,Q-1]\), span \(w_I=u-l\), and choose \(0\le t\le D\). Split the real interval \([\delta l,\delta u]\) at the boundaries for centered reduction modulo \(Q\). There are \(O(1+\delta w_I/Q)\) pieces. For a piece with wrap index \(j\), write \(f=\delta k-jQ\) and use its centered endpoints. Enumerate every integer within \(1/2\) of the resulting interval of \(f/(-s)^t\), ordering endpoints after division. For an affordable \(x\), nearest-integer rounding gives precisely
\[
 p=\sum_{i=t}^{D-1}a_i(-s)^{i-t}
\]
because the omitted lower terms have magnitude less than \(s^t/2\) (zero if \(t=0\)). Decode the balanced digits of \(p\), rejecting excess length or a digit outside \([-H,H]\). With \(t=D\) only \(p=0\) has admissible length. Over all pieces the number of wrap-and-prefix trials is \(O(1+\delta w_I/Q+\delta w_I/s^t)\), counting empty pieces and failed digit checks.

Each surviving prefix fixes the last \(D-t\) integer linear readings of \(A_0 x\). On the source impose \(x\in L\) and \(f(x)\equiv-jQ\bmod\delta\); Smith or Hermite normal form either rejects these equations or gives the full solution as a translated lattice of rank at most \(t\). Impose the piece's two exact linear inequalities on \(f(x)\), with endpoint conventions enforced by integer rounding. These conditions ensure \((f(x)+jQ)/\delta\) is an integer in \(I\). Include the actual source or compiled cap being used and minimize the corresponding positive quadratic cost on this translated lattice. There is no zero word on such an interval, since \(\gcd(\delta,Q)=1\) and label zero was excluded. If the original request includes label zero, decide its nonzero compiled optimum separately as the known cube grade one; for a *source* cap the generous digit-scale condition above itself excludes a nonzero source word of label zero, because \(f=0\) forces all digits zero.

All transformed coefficients have polynomial bit length. The cap is a bounded ellipsoid, with a binary radius bound in the integral parameter chart obtained from its positive definite Gram and its rational center. After clearing denominators, bounded quasiconvex integer minimization therefore costs \(2^{O(t\log(2+t))}\operatorname{poly}(\mathrm{input\ bits})\) per trial, with rank zero checked directly. A graded binary decision search gives the same price for optimal value and a witness. For \(\delta w_I=O(s^t)\), \(t<D\), and \(Q\ge s^t\), only constantly many trials are needed regardless of the numerical length of the interval. At larger widths the full trial count above is part of the price. This computes a true source-constrained optimum on the interval, without an assumed completion procedure or a claim that a short list of such intervals covers a winning label. [Hildebrand and Köppe, bounded quasiconvex integer optimization](https://arxiv.org/abs/1006.4661)

## Intervals in a normalized terminal coordinate

Rotate the terminal to site zero. Its centered label satisfies \(t/Q=e_0^\mathsf T v\) for the centered representative \(v\); unit cyclicity makes this another bijective ordering. For the same accepted cube pencil let \(N=1+mn\), \(s\ge200N\), and enlarge the legal scale so that \(L_*=\lfloor ms/(100nN^2)\rfloor\ge10\sqrt n\). Form the disjoint intervals
\[
 I_l=[(l-1/4)m/s^2,(l+1/4)m/s^2],\qquad 1\le l\le L_* .
\]
For every \(j\ne0\), the integral source word \(y=-l\operatorname{sign}(W_{0j})e_j\) gives \(v=F^{-1}y\), already centered since \(\|v\|\le l/(s-N)<1/2\). Here \(|W_{0j}|=m\). The first two terms of the Neumann series place \(v_0\) within \(lN^2/[s^3(1-N/s)]<m/(4s^2)\) of \(lm/s^2\). Thus every such word has an actual positive terminal label in \(I_l\).

Any window of at most \(n-2\) coordinates omits a site \(j\ne0\). Use that site's word. Its restriction to the window has norm at most \(lN/[s^2(1-N/s)]\), by subtracting \(y/s\). The trace budget gives a summed PSD floor of at most
\[
 n\bigl(lN/[s^2(1-N/s)]\bigr)^2 < (100(s+N)^2)^{-1}\le\mu(V)/100 .
\]
This holds on every interval containing all the witness labels in that core. A partition proving exclusion at half the true minimum must split inside each of the disjoint cores or process it separately. It takes \(\Omega(L_*)\) pieces, exponential in \(n\) for suitable polynomial-bit scales. [Exact cost of the local bounds](NEGACYCLIC_PATH_INTERVAL_AUDIT.md)

### A single source reading excludes the long range

Every actual physical word of energy at most \(b=(s-N)^{-2}\) satisfies
\[
 y_0\in\mathbb Z,\qquad |y_0-st/Q|\le\|e_0^\mathsf TW\|\sqrt b\le m\sqrt n/(s-N).
\]
From the start of \(I_{\lceil2\sqrt n+1\rceil}\) to the end of \(I_{L_*}\), we have \(0<st/Q<1/4\) and the right side is less than \(1/4\). Only the integer zero could work. Already at the lower endpoint, \(st/Q>m\sqrt n/(s-N)\). This one polynomial-bit test excludes the whole range at an upper bound on the true minimum. It handles all but \(O(\sqrt n)\) of the displayed cores. Other addresses still require a search.

### Common integer readings and an exact terminal completion

On a compiled \(V=\mathbb Z^D+\mathbb Zu/Q\), choose a unit terminal coordinate \(e\), a valid squared incumbent \(b\), and independent dual rows \(A_i\in V^\#\). Source readings are available as \(A=PF\) when \(PL\subseteq\mathbb Z^h\). For \(H=(AA^\mathsf T)^{-1}\), orthogonal decomposition of a single physical vector with \(Av=a\) gives
\[
 a^\mathsf T H a\le b,\quad
 |t-Qe^\mathsf TA^\mathsf T H a|\le
 Q\sqrt{(b-a^\mathsf THa)\|(I-A^\mathsf T HA)e\|^2}.
\]
Compute the integral image \((A,Qe^\mathsf T)V\subseteq\mathbb Z^{h+1}\) by Hermite form. Its last-coordinate values above a feasible \(a\) are one arithmetic progression of stride \(d_A\), or a singleton if the kernel image vanishes. Obtain its residue from the same normal form. Intersect with the displayed interval and the centered label range. Each surviving nonzero terminal label yields its exact physical minimizer by coordinate rounding, with the unit terminal coordinate determining the common residue in every track. Compare also with the zero-label nonzero minimum one. Rounding may change the named readings. It minimizes at that terminal label, which suffices for the global search. This tests the entire word at every final label.

An advance bound is the product of the coordinate widths \(2\lfloor\sqrt b\|A_i\|\rfloor+1\) times \(1+\lfloor 2Q\sqrt b\|(I-A^\mathsf T HA)e\|/d_A\rfloor\), using one for singleton fibers. All costs per trial are polynomial in the input and row bits, including rejected tuples and exact endpoint comparisons by squaring. With a polynomial-size catalogue of computed rows, compare all independent subsets of size at most \(O(\log D)\) in \(2^{O(\log^2 D)}\operatorname{poly}(\beta)\) time for polynomial-bit rows. Use the cheapest advance bound or decline before running over budget. This produces an exact minimum when the test passes. There is no all-input quasipolynomial bound here on the combined widths and remaining terminal count. The affine strides and conditional centers already occur in Gram-flag search. Here the terminal congruence gives complete and inexpensive recovery of an actual word. [Gram flags](../../AFFORDABLE_GRAM_FLAGS.md) · [Signed readings](COMPLEMENTARY_SIGNED_READINGS.md) · [Interval pricing](../../NATIVE_JOINT_INTERVAL_PRICE.md)

### How many distinct terminal labels pass common readings?

Fix any \(h\) independent rows \(A_i\in V^\#\), chosen with full knowledge of the input. Let \(c=Qe\), \(U=\operatorname{span}_{\mathbb R}(A_1,\ldots,A_h,c)\), and \(k=\dim U\le h+1\). The unit terminal gives \(e^{\mathsf T}V=Q^{-1}\mathbb Z\) and \(V\cap e^\perp=\mathbb Z^D\cap e^\perp\). Write \(0<r=\sqrt b\le1/2\).

The preceding *width-times-spacing* advance bound is at least \(Qr^k\). Put \(S=V^\#\cap\operatorname{span}_{\mathbb R}\{A_i\}\), \(S'=V^\#\cap U\). The product of the first \(h\) widths is at least \(r^h\operatorname{covol}(S)\) by Hadamard on the chosen rows. If \(k=h+1\), the class of \(c\) in \(S'/S\) is \(d_A\) times a primitive generator: complete a basis of the saturated \(S\) to a basis of \(V^\#\) and take the gcd of the remaining coordinates of \(c\). Therefore \(\operatorname{covol}(S')=\operatorname{covol}(S)\|\operatorname{proj}_{S^\perp}c\|/d_A\), giving the additional factor required from the endpoint bound. In the singleton case \(S'=S\). Finally \(S'\subset\mathbb Z^D\), \(S'\cap\mathbb Re=\mathbb Zc\), and deleting the terminal coordinate projects \(S'\) to an integral lattice of covolume at least one in its span. Hence \(\operatorname{covol}(S')\ge Q\), including \(k=1\).

More strongly the exact integer image and the common real quadratic constraint admit at least
\[
   \frac{1+\lfloor Qr/2\rfloor}{(1+4\sqrt{k-1}/r)^{k-1}}-1
\]
**distinct positive centered terminal labels**. The denominator is one at \(k=1\). Write \(D_0=U\cap e^\perp\) and \(K_0=\operatorname{proj}_{D_0}(\mathbb Z^D\cap e^\perp)\). The space is rational, so \(K_0\) is a lattice. Projected nonterminal unit vectors generate it and have length at most one. An independent subset spanning \(D_0\) generates a sublattice of covering radius at most \(\sqrt{k-1}/2\), by nearest-plane rounding and the Gram–Schmidt length bound. This radius also suffices for \(K_0\).

For every integer \(0\le t\le\lfloor Qr/2\rfloor\), take a word of \(V\) with terminal coordinate \(t/Q\), subtracting an integral nonterminal vector so that its \(D_0\) projection has norm at most \(\sqrt{k-1}/2\). Cover this ball by at most \((1+4\sqrt{k-1}/r)^{k-1}\) balls of radius \(r/4\) via a maximal separated set and a volume comparison. Within a most populated ball subtract the word of least \(t\) from every other word. The differences have distinct positive terminal coordinates \(t'/Q\le r/2\) and their \(D_0\) projections have norm at most \(r/2\). The full \(U\) projections have norm below \(r\). The differences belong to \(V\), so the readings and labels pass the exact HNF image. Their projections provide real completions satisfying those same readings through the cap. Discounting the zero difference gives the count.

On the actual coefficient compiler take the empty cap \(b=\mu(V)/2\). The prescribed scale \(s=td\) satisfies \(s\ge d\), \(s\ge200\), \(\|W\|_{\rm op}/s\le1/200\). The integral source has squared minimum at least one, giving \(r\ge1/(\sqrt2(201/200)s)\); the compiler's upper bound also gives \(r<1/2\). Further \(Q=|\det F|/d\ge((199/200)s)^D/s\). Thus the number above, plus one, is at least
\[
 s^{D-k-1}(199/200)^D\exp[-O(k\log(2+k))].
\]
For \(h=O(\log D)\) this is exponential already at the ordinary permitted scales, on easy cubes as well as high-normalized-minimum unary sources. Raising the cap to the first minimum retains every counted label. The bound covers optimal fixed rows and caching by terminal label. If a collection of possible rows has small **total** real span, impose that span at once to get the same conclusion in its dimension. Changing to unrelated rows in different intervals, requiring an integral residual completion, or processing many surviving labels implicitly calls for a separate argument.

### Interval-dependent common readings at high normalized minimum

Put \(g=(\det V)^{2/D}=Q^{-2/D}\), using ordinary covolume. Suppose \(\mu/g\ge\alpha D\) for fixed \(\alpha>0\), \(\mu<1/4\), and take the empty cap \(b=\mu/2\). Each reached test space \(H\) contains the terminal coordinate and every row used for its common projected energy. A terminal label passes if compatible integral readings have a real completion through the cap. Permit different rows on each interval, several such necessary tests on the same label, and separate exact evaluations of named labels.

Let \(X\) have mathematical test distribution proportional to \(\exp(-\pi\|X\|^2/\sigma^2)\) on \(V\), where \(\sigma=2^{1/D}\sqrt g\). By Poisson summation the unnormalized mass is at least two. Completing the square and bounding the Gaussian mass of a translate by the centered mass gives \(\Pr[\langle X,v\rangle\ge t]\le e^{-\pi t^2/\sigma^2}\) for each unit \(v\) and \(t\ge0\). With probability at least \(1/2-2D e^{-\pi/(4\sigma^2)}=1/2-o(1)\), \(X\ne0\) and every coordinate lies strictly between \(-1/2\) and \(1/2\). Such points have distinct nonzero terminal labels: the unit terminal residue determines the entire word modulo \(\mathbb Z^D\).

A half-net of the unit sphere of a rank-\(k\) test space has at most \(5^k\) elements. Thus
\[
 \Pr[\|\operatorname{proj}_H X\|^2>b]\le5^k e^{-\pi b/(4\sigma^2)} .
\]
Outside the exception, the integral readings of \(X\) pass the HNF image test. Its projection provides a real completion within the cap at the same terminal value. This argument supplies the same label across all the tests. One centered nonzero label has mass at most \(e^{-\pi\mu/\sigma^2}/2\), and its negative costs at most as much. Consequently every complete exclusion using \(M\) reached spaces of rank at most \(k\) and \(P\) individual label evaluations satisfies
\[
 M 5^k e^{-\pi b/(4\sigma^2)}+P e^{-\pi\mu/\sigma^2}\ge1/2-o(1).
\]
For \(k=o(D)\) this forces exponentially many tests or labels. For quasipolynomially many tests alone, positive constant mass, hence exponentially many distinct labels, passes all of them. The spaces may depend on the input and on previous answers: apply the inequality to the realized transcript. A separate space computed afresh for each of exponentially many labels is charged each time. No Gaussian sampling is required by the proof.

Canonical high-minimum unary ideal classes provide source examples. Clearing denominators preserves the squared minimum divided by the squared determinant scale. The near-isometric compiler loses at most the squared singular-value ratio in that statistic, and gives \(\mu(V)<1/4\). These properties already imply \(1/\sigma^2=\Omega(D)\), as used above. The Gaussian bound is an application of the earlier convex-certificate method. The additional point here is simultaneous survival of compatible integral labels. The statement concerns separate necessary cap inequalities. A large-trace sum of many energies, an exact integral completion, implicit arithmetic processing of the surviving labels, and winner-only selection require other arguments. [High-minimum classes](../../IDEAL_CLASS_MINIMUM.md) · [Gaussian certificate argument](CONVEX_CERTIFICATE_COST.md) · [Cyclic transport](SAME_RANK_CYCLIC_CUBE.md)

### Exact finite check

On a degree-eight input with a 560-bit modulus, all 1,024 cores pass the small-window bounds for each of the 246 nonempty windows of up to six sites. One source reading excludes a single interval from core 3 through core 1,024. Two smaller radices check the HNF stride against exhaustive label search. At modulus 257 the calculation makes 52 nonzero label visits and retains all eight labels through the cap. [Check](../../../code/research-audits/dyadic-single-row/cyclic-window-check/check.py) · [Exact output](../../../code/research-audits/dyadic-single-row/cyclic-window-check/result.txt)
