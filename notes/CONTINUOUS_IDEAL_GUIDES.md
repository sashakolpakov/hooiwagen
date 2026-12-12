# Searching all principal guides from a small rational space

For a chosen rational space of seeds one can run the tower simultaneously for all bounded integral linear combinations. The cost depends on the dimension of the space and the logarithm of the energy cap. No coefficient of the winning combination needs to be guessed. This addresses a different acquisition problem from fitting the prime layers of a single seed. [Divisor windows and their transfer](WEIGHTED_DIVISOR_DESCENT.md)

## Guarantee

Let \(K=K_0\supset\cdots\supset K_s=\mathbb Q(i)\) be the standard dyadic cyclotomic tower, let \(n=[K:\mathbb Q]\), and write \(R=O_K\). Let \(L\) be a rank-one lattice with integral invariant metric \(q(x)=\operatorname{Tr}(\alpha x\bar x)/n\) in a fractional-ideal chart. The input also gives a rational subspace \(V\subset K\) of dimension \(k\), a nonzero fractional ideal \(J\) of \(R\), and an integer seed energy bound \(G\ge1\). One can always take \(J=R\). Fix \(1<c_0<c_1<\sqrt e\).

For a prospective nonzero \(a\in V\cap L\) with \(q(a)\le G\), equip \(J\) with the pullback metric \(q_a(y)=q(ay)\). For an original minimum \(f\), put \(y=f/a\) and \(D_j=J\cap K_j y\). Write \(g_a(D)\) for the squared normalized determinant in \(q_a\). The following is sufficient:
\[
                \frac{g_a(D_{j+1})}{g_a(D_j)}\le c_0
                         \qquad(0\le j<s).                               \tag{1}
\]
Here \(D_0=J\). There is no requirement that \(y\in J\) or \(f\in aJ\). If there exists **any** such \(a,f\), the algorithm computes an original shortest vector in quasipolynomial time for \(k=\operatorname{polylog}(S)\), where \(S\) is the full written input length. The construction works for positive bounded search as well, returning a word of energy at most that of the qualifying \(f\). In the native coefficient metric and at polynomial numerical \(G\), direct enumeration of bounded integral seeds in a known \(k\)-space already has \(n^{O(k)}\) cost, by choosing injective physical coordinate projections. The additional range here is large binary-encoded caps and, for nonreal pencils below, unbounded coefficients.

## Covering all pullback metrics

For a fixed basis of \(V\), write \(a=\sum_{j=1}^k t_j a_j\). At each embedding \(\sigma\), the weight
\[
            \lambda_\sigma(t)=\sigma(\alpha)|\sigma(a)|^2
\]
is a real quadratic polynomial in \(t_1,\ldots,t_k\). At every eligible \(a\) one has
\[
           (nG)^{-(n-1)}\le\lambda_\sigma(t)\le nG .
\]
The upper bound follows from the trace. For the lower bound, the product of the weights is the Gram determinant of \(Ra\) in its power basis. This is a positive integer since \(a\in L\) and the metric on \(L\) is integral.

Take a geometric grid with constant ratio sufficiently close to one over this interval. For every embedding and every grid endpoint include the polynomial comparing the weight to that endpoint. Enumerate the realizable sign patterns of this polynomial system. Endpoints can be assigned to either adjacent closed bin. The algebraic coefficients share the real field \(K^+\). Equivalently, introduce a single extra real variable for \(2\cos(\pi/n)\), impose its defining polynomial and rational isolating interval, and express every coefficient in its power basis. This gives \(O(n^3\log(2G))\) polynomials of degree \(O(n+2)\) at fixed grid ratio. The coefficient bit lengths are polynomial in the input. Singly exponential sign sampling costs \((n^3\log(2nG))^{O(k+1)}\operatorname{poly}(S)\), with fixed constants for the slack. The sign lists can include bins attained only by real parameters. They increase the list size within the stated bound. [Basu, Pollack and Roy, sampling realizable sign conditions](https://www.sciencedirect.com/science/article/pii/S0885064X97904349)

For each sign pattern choose one positive conjugate-symmetric vector of bin midpoints. Approximate it by the embedding vector of a single totally positive element of \(K^+\) with rational power-basis coefficients. Inverse cyclotomic Fourier transformation followed by coefficient rounding achieves absolute error below a fixed small multiple of \((nG)^{-(n-1)}\) at every embedding. Conjugate symmetry may also be enforced by averaging the resulting field element with its complex conjugate. The required precision is polynomial in \(n,\log G\). This gives a rational invariant metric \(\widetilde q\) on \(K\). For every eligible \(a\) in the bin and every \(y\in K\),
\[
            \theta^{-1}q_a(y)\le\widetilde q(y)\le\theta q_a(y),
            \qquad \theta^2c_0<c_1.
\]
The same two-sided bound holds for every squared normalized sublattice determinant, independent of the sublattice dimension. Thus (1) implies the stepwise bound \(c_1\) for the one rational metric used throughout that bin.

## Pricing all the seed choices in one leaf

Start at \(D=J\). The intrinsic binary-form algorithm under \(\widetilde q\) lists all half-field lines satisfying \(g_{\widetilde q}(D\cap W)\le c_1g_{\widetilde q}(D)\). Recurse on \(D\cap W\), using the same metric and checking the ratio exactly. The span of \(D_j\) on a true path is \(K_jy\) since \(J\) is a full lattice in \(K\). Every edge on this path survives. Absolute energy pruning on \(y\) would be unjustified because \(y\) can be fractional. [Intrinsic binary-form bound](BINARY_FORM_DESCENT.md#intrinsic-line-bound-and-an-example)

At a Gaussian leaf choose any nonzero \(w\) in its rational line. Compute by HNF the lattice
\[
                  L\cap w(V+iV).
\]
Its integer rank is at most \(2k\). On the qualifying path \(f=a y\) belongs to this lattice, since \(y\in w\mathbb Q(i)\). Solve exact SVP in the restricted **original** metric on each nonzero leaf intersection. Extra combinations admitted by the span are original lattice vectors. Minimizing these outputs therefore preserves the exact optimum.

At each node the degree-\(O(\log n)\) form gives \(O(\log n)\) children. Over \(O(\log n)\) edges their count is \(\exp(O(\log n\log\log(n+2)))\) per sign pattern. Multiply the root metric by a common integer to make its Gram on \(J\) integral. Along every retained path the squared normalized determinant stays below \(c_1^s g_{\widetilde q}(J)\), in the same scaling. LLL refresh bounds all retained coordinates in the root basis of \(J\) with polynomial bit length. Intersections with \(L\) at leaves use rational linear algebra. For a leaf of dimension \(l\le2k\), ordinary \(3/4\)-LLL followed by enumeration through its first basis length takes \(2^{O(l^2)}\) nodes. Indeed each squared Gram–Schmidt length is at least \(2^{-(l-1)}\) times that first squared length, bounding the number of integer choices at each coordinate. Together with the short-form calls this gives the asserted quasipolynomial bound. A finite menu of seed spaces or auxiliary ideals costs the sum of these bounds.

Two variants broaden the available choices.

* **Pencils without a seed height cap.** If \(V=\mathbb Qa+\mathbb Qb\) with \(a/b\notin K^+\), each real quadratic \(\lambda_\sigma\) has zero kernel on the real parameter plane. Normalize the parameters to the real unit circle. The largest and smallest eigenvalues of the resulting two-by-two matrices have uniform upper and lower bounds \(2^{\operatorname{poly}(S)}\) and \(2^{-\operatorname{poly}(S)}\). For the lower bound use their nonzero positive determinants in the common real field, clear denominators and bound the other conjugates in the field norm. Normalize by the same scalar at every embedding. This does not change any ratio in (1), and the original rational seed still belongs to the space used at the leaf. The grid construction now covers every rational choice of coefficients, regardless of height. [Spectral bounds and subspace construction](ANCHOR_SUBSPACE_RECOVERY.md#common-real-kernels-give-homogeneous-walls-at-arbitrary-height)
* **Independent guide metric.** The metric used for guidance can be chosen independently of the metric used for the final original SVPs. For example one may run both the original metric and the coefficient metric, bounding seed lengths in the corresponding guide chart for each run. The proof applies once explicit upper and lower bounds for the embedding weights are supplied. In a fractional chart denominators of a rational guide Gram may first be cleared.

## Recovering the actual seed in a nonreal pencil

For two short integral generators the edge-ratio hypothesis bounds the actual integer coefficients of the seed. This gives a direct search for its prime factors, including a prime that occurs at only one split place. It uses the cofactor estimate for primitive pencil combinations and the index of the terminal line.

Write \(I=L\) in an ideal chart, let \(a,b\in I\), and write \(h=xa+yb\) with coprime integers \(x,y\). Every rational combination has such a representative up to rational scaling, which preserves the edge ratios. Put \(E=\mathbb Q(i)\), \(m_v=\sqrt{q(v)/g(I)}\), and suppose \(a/b\notin K^+\). If \(a/b\in E\), every nonzero \(h/a\) is in \(E^\times\). Multiplying the guide by this scalar preserves every edge ratio on the path of \(f\), so the single guide \(aJ\) suffices.

Otherwise choose \(\rho\in\operatorname{Gal}(K/E)\) moving \(a/b\). For fractional ideals \(U\) define
\[
 \epsilon_\rho(U)=N\big(U(U+\rho U)^{-1}\big)^{1/n}.
\]
It is at least one. Its logarithm is the sum of the positive valuation differences, weighted by \(\log N\mathfrak P/n\). Thus it is submultiplicative and \(\epsilon_\rho(U^{-1})=\epsilon_\rho(U)\).

If \(hJ\) qualifies along the \(s=\log_2(n/2)\) standard edges for \(f\), then
\[
 \begin{split}
   |x|&\le 4m_a m_b^2 m_f\,c_0^{s/2}\epsilon_\rho(J),\\
   |y|&\le 4m_a^2 m_b m_f\,c_0^{s/2}\epsilon_\rho(J).                \tag{2}
 \end{split}
\]
For an unknown minimum use \(m_f\le\sqrt n\) by Hermite's bound. For polynomially bounded normalized seed lengths and \(\epsilon_\rho(J)\), the whole integer rectangle in (2) has polynomial size, including failed choices. In particular \(\epsilon_\rho(J)=1\) for a Galois-stable auxiliary ideal such as a power of the dyadic prime. Factor or test the ideal of every actual seed in this rectangle. Large binary-encoded energy ratios can make the rectangle expensive. The sign-pattern method above still has logarithmic dependence on the cap.

To prove (2), put \(T=(h/f)J\), \(T_E=(T\cap E)R\), and \(e_T=[T:T_E]\). The ratio of the terminal physical determinant on \(Ef\) to the root determinant on \(hJ\) is
\[
            \frac{q(f)}{(N_{K/\mathbb Q}(\alpha f\bar f))^{1/n}}\,
                    e_T^{2/n}.
\]
The leading factor is at least one by AM–GM. Multiplying the \(s\) edge inequalities gives \(e_T^{1/n}\le c_0^{s/2}\). Both \(T\) and \(\rho T\) contain \(T_E\) with equal index. Hence \(\epsilon_\rho(T)^n=[\rho T:T\cap\rho T]\le e_T\) and \(\epsilon_\rho((h/f))\le c_0^{s/2}\epsilon_\rho(J)\). If the first conductor involution already moves \(a/b\), its fixed field can replace \(E\) in this argument: the archimedean ratio is still at least one and the first edge alone gives the factor \(c_0^{1/2}\).

Let \(G=(h)I^{-1}\), \(A=(f)I^{-1}\), \(D_\rho=a\rho(b)-b\rho(a)\), and \(D'_\rho=(D_\rho)(I\rho I)^{-1}\). The identities \(xD_\rho=h\rho(b)-b\rho(h)\) and \(yD_\rho=a\rho(h)-h\rho(a)\), with \(\gcd(x,y)=1\), imply \(D'_\rho\subseteq G+\rho G\). Locally the positive part of \(v(G)-v(\rho G)\) is bounded by \(v(A)\) plus the positive part of the valuation difference for \((h/f)\). Applying norms gives
\[
       (NG)^{1/n}\le (ND'_\rho)^{1/n}(NA)^{1/n}\epsilon_\rho((h/f)).
\]
The determinant is nonzero by choice of \(\rho\). AM–GM and Cauchy–Schwarz at the embeddings give \((ND'_\rho)^{1/n}\le2m_a m_b\): for the term \(\sigma(a)\sigma\rho(b)\) use the weights \(\sqrt{\sigma(\alpha)\sigma\rho(\alpha)}\), and sum over \(\sigma\). Also \((NA)^{1/n}\le m_f\).

Finally \(D_{\rm bar}=a\bar b-b\bar a\ne0\) by the nonreal slope hypothesis. Because \(x,y\) are real, at each embedding \(|x D_{\rm bar}|\le2|h||b|\). Taking norms and using that \((D_{\rm bar})(I\bar I)^{-1}\) is a nonzero integral ideal yields
\[
                    |x|\le 2(NG)^{1/n}\big(N((b)I^{-1})\big)^{1/n}
                           \le2(NG)^{1/n}m_b .
\]
Interchanging \(a,b\) proves the other bound. The proof uses no invariance assumption on \((h/f)\) and no height bound on \(x/y\).

## Acquisition and its limit

This procedure becomes input-dependent even if no individual seed has the prime factors needed by a minimum. For the degree-64 instance \(p=78977,\omega=51892\), take the two energy-five basis rows \(a,b\) from the divisor-window example. One finite input menu is \(V_s=\operatorname{span}_{\mathbb Q}(a,\zeta^s b)\) for \(0\le s<n\), with \(J=(1-\zeta)^{-1}R\). At \(s=14\), the combination obeys
\[
          a-\zeta^{14} b=(\zeta^{20}-\zeta^{19}) f,\qquad
          f=1+\zeta+\zeta^4-\zeta^{46}.
\]
It has energy six. Thus with seed cap six its guided ideal is \(fR\), and all the correct determinant ratios in (1) are below \(13/8\). One may take \(c_0=13/8\) and \(c_1\) strictly between \(13/8\) and \(\sqrt e\). There is no need to know \(s\) or the coefficients of the combination to generate this search. The winning plane also has nonreal slope, so it qualifies for the height-free variant. On this input the elementary rotated difference and a binomial division also suffice. The numerical checks certify the hypothesis for the sign-pattern algorithm, without running the sign-pattern enumeration. [Original minimum and edge determinants](../code/experiments/divisor_edge_certificate.py) · [Independent input-only mixed-minor and pencil replay](ORBIT_MINOR_PANELS.md#an-exact-degree-64-search)

The dyadic correction to \(J\) matters in this example. With the same seed and \(J=R\), the physical guided ideal is \((1-\zeta)fR\) and its intersection with \(Ff\) is \((1-\zeta^2)fO_F\). Here \(F=K_1\). With \(s_F=\det\operatorname{Gram}(fO_F)=46504058178816016\), the raw first-edge ratio is \((s_F/(p\,257^2))^{1/32}=1.6488888231\ldots>\sqrt e\). The corrected ratio is \((s_F/(2p\,257^2))^{1/32}=1.6135565358\ldots<13/8\). The comparisons follow with integers using \(e<87/32\).

The sufficient condition can fail even for every principal guide in the original metric. For \(L=R\) use the weight \(\alpha=1+n^3(2-\zeta-\bar\zeta)\). The shortest words are exactly the signed monomials. Indeed \(q(x)=\|x\|_2^2+n^3\|(1-\zeta)x\|_2^2\) in coefficient coordinates. For each nonzero \(x\), the second squared norm is at least two by even coefficient-sum parity. Every monomial attains two and has the least possible first squared norm. For the standard first edge and a monomial \(f\), put \(\delta=(1+2n^3)/(N\alpha)^{1/n}\). In any fractional ideal guide \(fA\), the ratio on \(Ff\) equals
\[
          \delta\,\left(\frac{N(A\cap F)^2}{NA}\right)^{2/n}\ge\delta.
\]
The fraction is the index of the extension of \(A\cap F\) in \(A\), also valid for fractional ideals. Since \(N(1-\zeta)=2\) and every conjugate of \(1-\zeta\) has squared modulus at least \(4/n^2\), one has \((N\alpha)^{1/n}\le n^3\,2^{2/n}(1+1/(4n))\). Thus \(\delta\) tends to two. This limits a guarantee using the original metric at every edge. The coefficient metric readily handles the monomials in this example. A universal choice of seed spaces and guide metrics for dense prime inputs remains open.

## An exact obstruction in the native prime range

The same failure occurs with the ordinary coefficient metric and a single native prime. Take
\[
       n=128,\qquad p=6394600193\in(2^{32},2^{33}),\qquad
       \omega=2277866849 .
\]
Every minimum has energy five and is a signed rotation of
\[
                    f=1+X+X^{10}+X^{14}+X^{106}.
\]
To certify the whole shell, pin a unit coefficient to \(+1\) by signed rotation and join disjoint signed supports on the other positions. Through energy five, the only additional types to check are one double coefficient alone or one double with one unit. The exact counts of pinned words at energies one through five are \(0,0,0,0,5\). All five belong to the displayed orbit, which contains 256 distinct words.

Write \(f=A(X^2)+XB(X^2)\), \(m=64\), \(F=\mathbb Q(\zeta^2)\). For the unweighted coefficient metric the purely archimedean part of the first-edge ratio is
\[
 \delta_0(f)^m=
    \frac{N_{F/\mathbb Q}(A\bar A+B\bar B)}{|N_{K/\mathbb Q}f|}
    =\frac{373481947529429498680049902698141931009}
           {378237111323794174433537}.
\]
Thus \(\delta_0=1.7150988197\ldots>\sqrt e\). The replay checks the strict inequality with integers, using \(e<87/32\). For **any** fractional ideal guide \(D\), put \(C=D\cap Ff\). One has exactly
\[
               \frac{g(C)}{g(D)}
                 =\delta_0(f)\,[D:C\oplus\zeta C]^{2/n}.
\]
Indeed choose an integer \(b\ne0\) with \(bf\in D\). The ratio for \(bfR\) and \(bfO_F\) is \(\delta_0(f)\). The quotient of the indices \([D:bfR]\) and \([C:bfO_F]^2\) is \([D:C\oplus\zeta C]\). The profile \(f\bar f\) is unchanged by signed rotation. Therefore on this native input **every** minimum misses the sufficient first-edge threshold in the original metric for **every** fractional ideal guide. Even perfect finite-place predictions leave the same archimedean factor in the directional score.

An auxiliary metric changes the result. Try the input-independent menu \(\beta=1+|1\pm\zeta^j|^2\) over odd \(j\), always evaluating the leaves with the original coefficient metric. Every choice satisfies \(q\le q_\beta\le5q\). For \(\beta=3-\zeta^9-\zeta^{-9}\), the first guided ratio on \(fR\) drops to \(1.57045\) or less, and **all six** ratios are below \(8/5\). The terminal original lattice \(f\mathbb Z[i]\) has Gram \(5I_2\). The native LLL basis on this example already contains \(f\), so \(fR\) is among the guides obtained from input basis rows. The metric calculation demonstrates a successful change in the sufficient test on the very input that defeats the original one.

The prime was found retrospectively by screening sparse words and factoring a promising norm. The independent verifier only uses \(n,p,\omega\) to enumerate the shells and checks the proposed orbit afterward. The example establishes existence, without a claim about the frequency of such inputs or the probability that LLL finds a minimum. [Whole-shell and norm certificate](../code/experiments/native_first_edge_certificate.py) · [Guide-metric experiment](../code/experiments/native_first_edge_metric.py)

The obstruction also persists at a later edge in arbitrarily large degree for extended ideals. For \(N=128d\) with dyadic \(d\), take \(PR_N\) in the coefficient metric. Its coefficient blocks at exponents modulo \(d\) are orthogonal copies of \(P\). Every minimum has exactly one nonzero block and is a rotation of \(f(X^d)\). Its squared embedding profile is the old \(f\bar f\) lifted to the larger field, so the same \(1.71509\ldots\) factor appears at degree \(128\to64\) after the initial halvings. This extended ideal imposes several congruences in the larger ring. The degree-128 instance itself imposes just one.

## Why the standard native basis does not supply the spaces in general

There is a separate limit on **choosing the seed space** that already applies in the original coefficient metric. Fix the degree, a polylogarithmic support bound \(k\), a quasipolynomial menu of auxiliary ideals \(J\) independent of the native prime, and fixed slack \(c_0<c_1<\sqrt e\). Allow a seed to depend arbitrarily on \(p,\omega\). Suppose it has support at most \(k\) and embedding weights with \(\log(\max_\sigma\lambda_\sigma/\min_\sigma\lambda_\sigma)\le H=\operatorname{poly}(n)\). This includes integral seeds of energy at most \(2^{\operatorname{poly}(n)}\). Arbitrary combinations of \(k-1\) rows of the standard basis \(p,\ X^i-[\omega^i]_p\) have support at most \(k\).

Only quasipolynomially many native primes \(2^{n/4}\le p<2^{n/4+1}\) can have **any** nonzero word of energy at most \(n\) satisfying (1) for such a seed. To prove it, take every coordinate space on at most \(k\) sites, independently of \(p\). Run the bin and line construction on that space before imposing any native congruence. Normalize the largest embedding weight to one for binning, using real parameters. The weights are then in \([e^{-H},1]\), for which a grid with \(O(1+H)\) rational thresholds suffices. Common rescaling leaves (1) unchanged. The original rational seed still belongs to the coordinate space used at the leaf. Choose valid short forms throughout this one tree, with no dependence on \(p\). Every passing word must belong to one of its leaf spaces.

Over all supports and all auxiliary ideals the number of leaf spaces is quasipolynomial. A rational space of dimension \(l\le2k\) has an injective projection onto \(l\) physical coordinates. It therefore contains at most \((2\lfloor\sqrt n\rfloor+1)^{2k}\) integer vectors of energy at most \(n\). For each nonzero vector \(f\) in the combined list, \(|Nf|\le n^{n/2}\), so at most \(2\log_2 n\) distinct rational primes in the native interval divide its norm. These are the only possible primes for which this word satisfies a native check. This proves the bound. Every native prime in the interval at sufficiently large degree has a word of energy at most \(n\), by comparing the \(2^n\) binary vectors in the \(p\) residue classes. Thus the failure outside the exceptional prime list applies at the true minimum. The usual split-prime count in this interval is exponential in \(n\). [Native prime range and density](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

This argument concerns the sufficient edge-ratio condition under the stated guide and embedding ranges. It explains why embedding the input prime in a few coefficients of otherwise sparse seed rows does not resolve general acquisition. Dense input-dependent seed spaces and auxiliary ideals derived from mixed minors escape the fixed-space counting argument.
