# Native differences from an allocation phase comparison

Let \(p\) be odd, \(\sigma:\mathbb Z^n\to\mathbb F_p\) the original additive prime evaluation, and \(q(x)=\sum_i x_i^2\). Work on nonzero integral words of energy at most a decision cap \(B\). For \(x\), a monotone allocation writes \(x=u-v\), with each \(u_i\) an integer between \(0\) and \(x_i\), including the endpoints and allowing negative \(x_i\). One may enforce fixed individual grades \(q(u)\) and \(q(v)\). Let \(S_x\) be the resulting set of left allocations and \(W_x=|S_x|\). Each \(u\) determines its unique right allocation.

### The physical diagonal

For *any* two allocations \(u,u'\) of one fixed word at the same two grades, \(\langle x,u\rangle=\langle x,u'\rangle\), by subtracting the right grade from the left grade. Consequently

\[
                 q\big(u-(u'-x)\big)=q(x)+q(u-u').
\]

This part only requires a common positive quadratic metric and equal grades. At cap \(q(x)\) the physical recombination test accepts exactly the diagonal on the two lists of allocations of \(x\). At cap \(q(x)+T\) the only additional pairs have squared distance at most \(T\). An interleaved coordinate-energy transfer enforces this simultaneously across unknown \(x\)'s in the coefficient metric. An unrestricted Cartesian product of the two marginal lists retains the off-diagonal combinations.

### A prime measurement whose foreign collisions give witnesses

Let \(e_p(z)=\exp(2\pi iz/p)\) and \(t\) be uniform in \(\mathbb F_p\). Give \(u\) the phase \(e_p(t\sigma(u)^2)\) and \(v\) its conjugate phase with \(v\) as argument. The coherent sum on a word is

\[
 F_t(x)=\sum_{u\in S_x}e_p\!\left(t\,[\sigma(u)^2-\sigma(u-x)^2]\right)
       =e_p(-t\sigma(x)^2)\sum_{u\in S_x}e_p(2t\sigma(x)\sigma(u)).
\]

In particular a supplied \(x\) permits a grade-indexed allocation transfer at a single additive frequency. There is no prime-size counter in that transfer. Without the two grade constraints it factors into one finite geometric sum per coordinate. Working precision must account for the required absolute error and the bit length of \(W_x\).

For every admissible \(x\), character orthogonality gives the **nonnegative integer** identity

\[
   \mathbb E_t |F_t(x)|^2-W_x
   =
   \#\{(u,u')\in S_x^2:u\ne u',\
                       \sigma(x)\sigma(u-u')=0\}.
\]

Every tuple on the right supplies a verified witness through \(B\). If \(\sigma(x)=0\) take \(x\). Otherwise take \(u-u'\), which has nonzero physical value, zero original prime value and \(|u_i-u_i'|\le |x_i|\) for every \(i\). On a subminimum cap the left side therefore vanishes for every word. On a native word the unsubtracted second moment is \(W_x^2\). On a foreign word it is \(\sum_r n_r(x)^2\), where \(n_r(x)=\#\{u\in S_x:\sigma(u)=r\}\). This conclusion holds at all original primes and all grades. If \(W_x\ge2\) and the off-diagonal excess is at least \(\alpha W_x(W_x-1)\) for an actual supplied foreign \(x\), sampling two distinct uniform allocations finds a native word with probability at least \(\alpha\) per trial. Their ordinary allocations and residues can be computed from the physical word.

There is a stronger bound at the *exact first shell*. If \(q(x)=\mu\) and \(d=u-u'\) is nonzero native, then \(q(d)=\mu=q(x)\). The coordinatewise inequalities therefore have equality at all sites. Both allocations are endpoints at every occupied site and \(u'=x-u\). Each allocation of a foreign \(x\) has at most one distinct colliding partner. Thus

\[
  \mathbb E_t|F_t(x)|^2
    \ \le\ W_x+\min(W_x,2^{|\operatorname{supp}x|})
    \ \le\ 2W_x
           \qquad (\sigma(x)\ne0,\ q(x)=\mu).
\]

Each off-diagonal ordered collision actually gives a distinct minimizing sign variant \(d\) of \(x\), because \(x,d\) determine the ordered endpoints uniquely. If both individual allocation grades are fixed, a collision also forces the two individual grades equal, since \(u'=x-u\) interchanges them. None of these claims requires a bound on individual prime-fiber multiplicities.

### A uniform tensor bound before selecting a window

Use all monotone allocations, dropping the two individual child grades in the phase sum. The physical word still has its requested original grade. Thus \(W_x=\prod_i(1+|x_i|)\), even in the presence of any additional *physical-word* restriction. At any trial \(1<B\le\mu\), on the shell \(q(x)=B\) take independent uniform \(t_1,\ldots,t_r\) and define

\[
   K(x)=\prod_{j=1}^r F_{t_j}(x)/W_x .
\]

This kernel equals 1 on every native word. On a foreign word the expected squared modulus is at most \((2/W_x)^r\) by independence and the preceding first-shell estimate. Below the first shell the sharper bound is \(W_x^{-r}\). The use of independent dilations on the *same* physical word is essential in this estimate.

Put \(s=|\operatorname{supp}x|\) and \(A=2n\max(1,\lfloor\sqrt B\rfloor)\). For \(s\ge2\) one has \(2/W_x\le 2^{1-s}\le 2^{-s/2}\). At most \(A^s\) integer words on \(s\) sites can be present. At \(s=1\) either the grade is not a square or \(W_x\ge3\), yielding at most \(2n\) contributions bounded by \((2/3)^r\). Consequently

\[
   \mathbb E\sum_{\substack{x\ {\rm foreign}\\q(x)=B}}|K(x)|^2
        \ \le\ 2n(2/3)^r
                  +\sum_{s=2}^n(A\,2^{-r/2})^s .
\]

Taking \(r\) with \(2n(2/3)^r\le1/32\) and \(A\,2^{-r/2}\le1/8\) makes the right side strictly less than \(1/16\). This is \(O(\log(n(B+1)))\) dilations. Grade 1 is checked directly. No candidate list or bound on the number of minima enters the construction. With probability at least \(3/4\) the total squared foreign mass is below \(1/4\). This single event controls all physical prefixes and all bounded signs at once. If the normalized prefix masses \(\sum_{x\in\pi}|K(x)|^2\) can be contracted to additive error below \(1/4\), nearest-integer rounding gives their exact native counts on that event. Multiple independent banks and a median can be used for a prescribed bounded decision error. With access to nonnegative-weight state preparation, native verification succeeds with probability at least \(M/(M+1/4)\) on that event for \(M>0\) native records.

### A fixed family of physical differences for general calibrated inputs

For a full integral lattice with arbitrary positive rational invariant metric, let \(A\) be the known integral square reading frame of dimension \(D\). Write \(lq\le\|A\,\cdot\,\|^2\le hq\), \(C=h/l\), and \(G=\mathbb Z^D/AL\). Smith coordinates give the quotient and its dual characters with polynomial-bit descriptions. The published calibration gives \(C=25/9\) and a polynomial reading-energy cap up to the incumbent. [Calibrated reading frame](TIGHT_ORBIT_READINGS.md)

Consider any input-derived positive integer reading cap \(s\le h\mu\). In particular \(s=\lfloor h\mu\rfloor\) is among the polynomially many caps up to the calibrated incumbent, even when \(\mu\) is unknown. Put \(S=\min(D,s)\) and \(k=\lfloor S/(2C)\rfloor\). If \(S<4C\), direct enumeration of at most \(S\) nonzero reading digits with absolute value at most \(\sqrt{s}\) has polynomial cost for fixed \(C\). Otherwise fix **any** \(k\) distinct reading sites before seeing a word. The binary cube \(U\) on those sites has \(2^k\) distinct images in \(G\). A collision would give a nonzero integral reading difference \(d\in AL\) whose original energy is at most \(\|d\|^2/l\le k/l\le\mu/2\). This argument applies without an invariant metric on the quotient itself.

Encode \(g\in G\) by the ordinary bits \(b_j(g)\) of canonical nonnegative Smith coordinates. Choose independent uniform dual characters \(\chi_j\) and put \(\chi_g=\prod_{j:b_j(g)=1}\chi_j\). This is the trivial character for \(g=0\) and a uniform character for each fixed \(g\ne0\). The input need not assign independent characters to different \(g\)'s. Define

\[
   P(y)=2^{-k}\sum_{u\in U}\chi_{[y]}([u])
       =\prod_{i\ {\rm selected}}\frac{1+\chi_{[y]}([e_i])}{2}.
\]

On an actual lattice reading \(P=1\) identically. On each fixed foreign reading, orthogonality and injectivity of the cube give \(\mathbb E|P|^2=2^{-k}\). With \(r\) independent repetitions, the expected total squared foreign mass on **all** integral readings of norm squared at most \(s\) is at most

\[
              (1+2D\lfloor\sqrt s\rfloor)^S\, 2^{-kr}.
\]

Indeed each vector has at most \(S\) occupied sites and can be represented by \(S\) symbols from a padded alphabet of the displayed size. Since \(k\ge S/(4C)\), it suffices to take \(r\ge 4C\log_2(1+2D\lfloor\sqrt s\rfloor)+5\) to make the bound below \(1/16\). All masks are selected from the input, and pointwise evaluation uses the displayed product. For an elementary abelian quotient one can instead send \(g\) through a uniform linear map to the dual. Then the exponent is bilinear and there are no Smith digit carries. In the scalar prime case this is multiplication by a uniform field scalar. The composite construction pays for the Smith coordinate bits when aggregating the mask.

This is uniform separation of valid and invalid *lattice readings*, also on any restriction of the reading ball. The ball at \(s=\lfloor h\mu\rfloor\) can contain valid words with original energy above \(\mu\). Recovering an original minimum requires the original metric test within the priced source or a further optimization. Quasipolynomial contraction on all unknown readings in a physical prefix remains to be proved. A claim about the ordinary coefficient energy alone would not account for either requirement on general inputs.

### Three ordinary half-ball responses suffice

There is a smaller bank in which even the allocation dictionary has no dependence on the unknown physical word. Write \(\mathcal B_D(s)=\{z\in\mathbb Z^D:\|z\|^2\le s\}\). For positive integers \(v,k\) put \(R=\lceil v/k\rceil\). Then

\[
                   \mathcal B_D(v)\ \subseteq\
                       \underbrace{\mathcal B_D(R)+\cdots+\mathcal B_D(R)}_{k}.
\]

To see this, process each coordinate, distributing its absolute digit \(c\) among \(k\) summands with that coordinate's sign. The remaining sum of the integer capacities \(C_i\) is at least the sum of the squares of the unprocessed digits, since distributing a digit never increases its total squared cost. One has \(\sum_i\lfloor\sqrt{C_i}\rfloor\ge c\) whenever \(\sum_i C_i\ge c^2\). Indeed with \(a_i=\lfloor\sqrt{C_i}\rfloor\), a contrary bound \(\sum_i a_i\le c-1\) gives \(\sum C_i\le\sum(a_i^2+2a_i)\le(c-1)^2+2(c-1)<c^2\). Distribute \(c\) within those individual limits. In particular \(|\mathcal B_D(v)|\le|\mathcal B_D(R)|^k\). [Balanced integer split at \(k=2\)](BALANCED_SPLIT_SHELL_COUNT.md)

In the ordinary native coefficient metric take \(1\le B\le\mu\), \(k=2\), \(R=\lceil B/2\rceil\), and \(U=\mathcal B_n(R)\). Any two distinct points in one native coset in \(U\) have inner product at most \(\lfloor R-\mu/2\rfloor\le0\). At most \(2n+1\) points from one coset are present, by the obtuse-set bound including a possible zero. To verify the bound, normalize nonzero points, with Gram matrix \(G'\). Each off-diagonal entry lies in \([-1,0]\), so its square is at most its negative. Since the sum of all entries is nonnegative, \(\operatorname{tr}((G')^2)\le2\operatorname{tr}G'\). Rank at most \(n\) then gives at most \(2n\) normalized points. Thus the additive Fourier response

\[
         p_t(y)=|U|^{-1}\sum_{u\in U}e_p(t\,\sigma(y)\,\sigma(u))
\]

is one on every native word and, for each fixed foreign word, has \(\mathbb E_t|p_t(y)|^2=\sum_r |U_r|^2/|U|^2\le(2n+1)/|U|\), with \(U_r=\{u\in U:\sigma(u)=r\}\). The balance bound gives \(|\mathcal B_n(B)|\le|U|^2\). For the product of **three independent dilations**, total expected squared foreign mass on the entire ball is at most \((2n+1)^3/|U|\). If \(|U|\le16(2n+1)^3\) then the entire candidate ball has polynomial size and its elements can be enumerated by the grade transfer. Otherwise the bound is strictly below \(1/16\). The pointwise half-ball response is a single ordinary additive-character evaluation with its small energy counter.

For the general calibrated input take \(s\le h\mu\), \(D\) its reading dimension and \(C=25/9\). If \(s\le75\), sparse enumeration has polynomial cost. For \(s>75\) use \(k=6\), \(R=\lceil s/6\rceil\) and \(U=\mathcal B_D(R)\). The strict inequality \(2R\le s/3+2<s/C\le l\mu\) makes the points of each \(AL\)-coset in \(U\) pairwise obtuse. Their count is at most \(2D+1\) by the same Gram argument. At a fixed foreign \(y\), evaluating the half-ball character sum \(p(y)=|U|^{-1}\sum_{u\in U}\chi_{[y]}([u])\) with the preceding random dual map gives mean squared modulus at most \((2D+1)/|U|\). Since \(|\mathcal B_D(s)|\le|U|^6\), **seven independent responses** have total expected foreign mass at most \((2D+1)^7/|U|\). If this upper bound is at least \(1/16\), direct enumeration costs polynomial time by the same cardinality comparison. Thus the constant number of auxiliary ball factors does not depend on the dimension, quotient height or Smith rank. Native versus foreign refers here to valid readings in \(AL\). Selecting a minimum among valid readings through \(s\) still requires the original metric as described above.

For inverse-polynomial native mass the numbers of factors drop to **two and six**, respectively. On the ordinary ball the expected total squared foreign mass is at most \((2n+1)^2\). On the calibrated reading ball it is at most \((2D+1)^6\). With probability at least \(3/4\) the realized mass is at most four times its bound. If the source contains at least one genuine reading, the probability of obtaining some genuine reading under the normalized squared weights is at least the reciprocal of one plus that polynomial. The zero reading can be excluded in the source. Original-energy restrictions must be imposed for a statement about genuine shortest words in the general metric. No small-fiber promise needs to be decided before drawing these dilations.

If the same contraction admits one additional small raw-modulus counter, it can measure a nonnegative error certificate. Let \(w\) be zero on genuine records and between \(1/c\) and 1 on foreign records. In the native case \(c=2\) suffices from the small-prime divisor filter. For an arbitrary Smith quotient average the corresponding filters on all nontrivial Smith rows, giving \(c\) at most twice their number. Reduce each row coefficient modulo its row modulus first, so the possible integer carries at a bounded reading-square cap \(s\) have magnitude \(O(s+1)\). Each summand of \(w\) needs only one small counter. For the product \(K\) of two or six masks, \(\sum w|K|^2\) then bounds the foreign mass to a factor \(c\). Disjoint heavy prefixes cost polynomially many visits on a successful bank, as in the [exact signed-count correction](HADAMARD_SHARED_KEY_WINDOWS.md). For approximate contractions use certified intervals of inverse-polynomial width, widening the split threshold by that error, since a genuinely heavy prefix has a positive lower bound independent of its number of completions.

### What the transfer must still price

The ordinary **two-response bound extends to the full metric** by tightening the calibrated frame to \(C=h/l\le 1+1/(100D)\). To see that this is affordable, use subdivision parameter \(\eta=1/(10^4D)\) in the rational quadrature and round the unscaled model \(TC_0\), where \(C_0\) is the rational orbit basis. The model's singular values in the dual metric belong to \([\pi/2-2\eta,(1+\eta)^2\pi/2]\). Round at the least dyadic scale \(\rho\) for which \(D^{3/2} b/(2\rho)\le\eta\), using the earlier short dual basis of maximum norm \(b\). The scaled rounding error has operator norm at most \(\eta\). A rational \(\gamma\) within \(\eta\) of \(\pi/2\) follows, for example, by upper and lower Riemann sums for \(2/(1+t^2)\) on \([0,1]\) using \(O(1/\eta)\) intervals. The rational bounds \(l=\rho^2(\gamma-4\eta)^2\), \(h=\rho^2(\gamma+8\eta)^2\) give the required ratio by \(\gamma>1.49\). The number of quadrature steps increases by a polynomial factor, and \(\rho\sqrt U=O(D^{3/2}b\sqrt U/\eta)\) is still polynomial. [Original quadrature and rounding bounds](TIGHT_ORBIT_READINGS.md)

At \(s\le h\mu\) put \(R=\lceil s/2\rceil\), \(\delta=1-1/C\). Distinct points in any one \(AL\)-coset in \(\mathcal B_D(R)\) have squared separation at least \(s/C\). If \(\delta s<1\), integer squared distances are at least \(s\), so each distinct pair has nonpositive integral inner product. Otherwise discard at most one point of squared norm below \(s/(4C)\). The triangle inequality proves uniqueness of such a point. Normalize the remaining \(m\) points to unit vectors. Their distinct inner products lie in \([-1,\alpha]\), with \(\alpha=4C\delta\le 1/(8D)\), since the unnormalized inner product is at most \((1+\delta s)/2\). On that interval \(t^2\le -(1-\alpha)t+\alpha\). As the sum of all entries of their Gram matrix \(G'\) is nonnegative, this yields
\[
      m^2\le D\operatorname{tr}((G')^2)\le D(2m+\alpha m^2).
\]
The coset contains at most \(3D+1\) points. Thus with this input frame, two independent ordinary half-ball responses have total expected squared foreign mass at most \((3D+1)^2\); three give at most \((3D+1)^3/|\mathcal B_D(R)|\). The original-metric and normalization requirements below apply.

The same estimate can incorporate an exact original-energy threshold into the mask. With a trial \(B\le\mu\), set \(s=\lfloor hB\rfloor\). Append to the Smith bits of \([y]\) the single bit \({\bf1}_{y=0\ \mathrm{or}\ q(A^{-1}y)>B}\). Associate a fresh independent uniform character of the original quotient \(G\) to this additional bit in each response. An eligible nonzero lattice reading now has total mask exactly one; every other reading induces a uniform character of \(G\), including a genuine reading above the original-energy threshold. Orthogonality and the coset-size proof use only the sampling ball \(U\) in the character argument, so both bounds hold on the entire reading ball in this version. Its joint contractions must price that additional word-dependent bit. At a named word it uses a rational quadratic comparison with polynomial bit cost.

For a single physical \(x\) each factor can be evaluated by a reversible computation using its known syndrome, or by the geometric sums. This yields a filter with rejection on an already prepared word. Its absolute success mass on native words is equal to the original native mass, and normalizing the filtered state has a separate cost. The unsolved price is a prefix sum over *unknown words*: the additive frequency \(2t_j\sigma(x)\) depends on that same unknown \(x\). Direct expansion of an additive Fourier representation of a quadratic chirp can require \(p\) terms. Dropping each child's individual grade in the theorem permits all monotone allocations of a word and is needed for the displayed uniform \(W_x\) bound. The recombined physical grade and all constraints used to define its source must be retained. A quasipolynomial normalized preparation or signed aggregate for this tensor on the ordinary native shell would exploit the uniform separation bound. The pointwise evaluator alone does not provide it.

Consider two complementary lanes with attainable key sets \(R_1,R_2\subseteq\mathbb F_p\), each equipped with a unique bounded-distance inverse on a named key. Take the second lane's sign so equality gives original membership. Even if the Fourier-weighted displacement is supplied already normalized, \(d\sim |K(d)|^2/Z\), \(K(0)=1\), \(Z=\sum_d|K(d)|^2\), drawing a uniform first key \(r\in R_1\) and inverting \(r-d\) in lane two has unconditional probability
\[
             \frac{|R_1\cap R_2|}{|R_1|Z}
\]
of producing a native pair. Conditioned on finding any second key the probability can be much higher. The unconditional expression charges the preparation that supplies the first key and the failure of the second inverse. An additional physical grade test can only decrease it. For any proposal distribution on \(r\), and even when the displacement depends on \(r\), the native probability in this sampling scheme is bounded by that proposal's mass on \(R_1\cap R_2\).

For a Cartesian child-grade cell and a physical prefix imposing separate conditions on those children, let \(L_\pi(r),R_\pi(s)\) be their attained multiplicities. Set \(C_{rs}=K(r-s)\). The desired joint mass is exactly
\[
     \big\|\operatorname{diag}(\sqrt{L_\pi})\,C\,
              \operatorname{diag}(\sqrt{R_\pi})\big\|_F^2 .
\]
For two half-ball factors \(C\) is a circulant whose eigenvalues are \(p\) times the probability masses of the convolution of the two dilated auxiliary syndrome distributions (up to the Fourier sign convention). A joint trace to small *absolute* error, for example under all prefix restrictions, addresses the required normalization. Separate inverses and pointwise Fourier transforms supply neither this trace nor its scale.

There is a black-box distinction from the arithmetic problem. Give two parties arbitrary private subsets of a \(K_0\)-element universe embedded in \(\mathbb F_p\), with \(\log p=O(\log K_0)\). Each can implement the named inverse and arbitrary private Fourier evaluations locally, with the number of returned bits charged. A joint method using \(Q\) local queries on registers of \(\operatorname{polylog}K_0\) qubits and no further large communication gives a two-party quantum protocol with \(Q\operatorname{polylog}K_0\) communicated qubits, by sending the query registers to their owner and back. If it returns a verified common key with bounded success whenever one exists, it decides set disjointness. The \(\Omega(\sqrt{K_0})\) communication bound already applies with an exact public equality predicate replacing the chirp. A quasipolynomial-in-\(\log K_0\) price for the native arithmetic instances consequently needs more input structure than this black-box interface. This argument imposes no such lower bound on the arithmetic instances themselves. [Razborov, *Quantum communication complexity of symmetric predicates*](https://arxiv.org/abs/quant-ph/0204025)
