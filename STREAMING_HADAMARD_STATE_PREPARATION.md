# Preparing a signed physical state from one streaming field register

Let $x=(x_1,\ldots,x_d)$ be a physical output with integer digits bounded by $H$. Choose an odd prime $\ell>\max(2H,d+1)$ of polynomial numerical size in these parameters. Regard the digit arrays as distinct points of $G=\mathbb F_\ell^d$. Write $w_x$ for real or complex amplitudes, with equal physical addresses aggregated, and put $T=\sum_x |w_x|^2$. The desired normalized state for $T>0$ is $T^{-1/2}\sum_x w_x|x\rangle$.

Suppose a reversible sum over the physical outputs can include a unary phase depending on the current digit and one running residue in $\mathbb F_\ell$. More precisely, for supplied arrays $r_i\ne0,t_i,b_i,c_i\in\mathbb F_\ell$, the price below suffices:
$$
 S_i(x)=\sum_{j\le i}r_jx_j,\qquad
 F(r,b,c;t)=\sum_x w_x\,\chi\left(\sum_{i=1}^d
              [t_ix_i+b_ix_i^2+c_i S_i(x)^2]\right),
 \qquad \chi(u)=\exp(2\pi i u/\ell).
$$
A layered digit transfer already summing $w_x$ in a common physical order implements this by adjoining $S_i$ to its state and multiplying the transition weight by the displayed phase. To keep integer histograms, adjoin the accumulated phase residue as a second register and evaluate the $\ell$-point cyclotomic sum at the root. This increases the number of states by at most $\ell^2$. Multiple paths for the same physical output are allowed when their weights add to the intended amplitude and they report the same ordered physical digits. Independently priced signed populations on the same addresses may be combined linearly if each admits this same marked price.

A fourth-moment bound valid for *every* such measure gives state preparation at cost polynomial in $d$, $\ell$, $1/\varepsilon$ and the precision, times the cost of this one marked sum. It requires no bound on the pointwise ratio of the largest Fourier reading to the root-mean-square reading.

## Parallelograms in a streamed fourth moment

Draw $r_i$ independently uniform in $\mathbb F_\ell^*$, and $b_i,c_i,t_i$ independently uniform in $\mathbb F_\ell$. At fixed $r,b,c$, character orthogonality in $t$ gives $\mathbb E_t |F|^2=T$. We claim
$$
                  \mathbb E_{r,b,c,t}|F|^4
                       \le 2(1+1/(\ell-1))^d T^2
                       \le 2e\,T^2.                                      \tag{1}
$$
In the fourth moment label the two positive terms by $x,y$ and the two conjugated terms by $z,v$. Averaging $t_i$ and $b_i$ enforces the two scalar equations
$$
          x_i+y_i=z_i+v_i,\qquad x_i^2+y_i^2=z_i^2+v_i^2 .
$$
Since $\ell$ is odd, the unordered pairs at each coordinate coincide. For fixed $x,y$, at a site where $x_i\ne y_i$ there are exactly two choices for $z_i,v_i$, distinguished by which side gets $x_i$. Inactive sites contribute one choice. For a chosen assignment let $A_i=S_i(x)-S_i(z)$ and $B_i=S_i(x)-S_i(v)$. Their increments at an active site are $(g,0)$ or $(0,g)$ with $g=r_i(x_i-y_i)$. Averaging $c_i$ sets $S_i(x)^2+S_i(y)^2=S_i(z)^2+S_i(v)^2$. By the linear sum relation this is precisely $2A_iB_i=0$.

At every stage a valid state therefore has at most one nonzero entry. When that entry is nonzero, only adding $g$ to the same entry is valid, and it resets to zero with probability $1/(\ell-1)$ since $g$ is independently uniform nonzero. From $(0,0)$ both choices lead to nonzero states. Count distinct partial assignments even if they reach the same state. Write $P_j$ for their number after $j$ active sites and $Z_j$ for the number at zero. Then $P_0=Z_0=1$, $P_1=2$ if there is an active site, and $P_{j+1}=P_j+Z_j$. For $j\ge1$, $\mathbb E Z_j\le\mathbb E P_{j-1}/(\ell-1)\le\mathbb E P_j/(\ell-1)$. Thus $\mathbb E P_j\le2(1+1/(\ell-1))^d$. The bound includes the case $x=y$, which permits just one complete assignment.

For fixed $r$ the surviving ordered pair-of-pairs relation is symmetric under exchanging $(x,y)$ with $(z,v)$. On its entries bound $|w_x w_y w_z w_v|$ by $(|w_x w_y|^2+|w_z w_v|^2)/2$. Summing, averaging $r$ and using the bound on the number of partners of each fixed $(x,y)$ proves (1). No assumption on the support, native prime, energies or weights entered the argument.

## Reading one supported word without a normalization

Put $\tau=\sqrt T>0$. On uniform $r,b,c,t$, apply the unit-modulus phase of $F$, with any fixed convention at zero. Define the ideal state on those same registers by replacing each unit phase with $F/\tau$ in the uniform amplitude. This ideal state has norm one by the second moment. Its overlap with the phase-only state is exactly $\mathbb E|F|/\tau$. Applying Hölder to $|F|^{2/3}|F|^{4/3}$ gives
$$
     \mathbb E|F|^2\le (\mathbb E|F|)^{2/3}(\mathbb E|F|^4)^{1/3},
       \qquad \mathbb E|F|/\tau\ge(2e)^{-1/2}.
$$
Invert the Fourier transform in $t$, using its negative-character convention on readout, and cancel the known phase $\sum_i[b_i x_i^2+c_iS_i(x)^2]$ on the returned $x$. For the ideal state these two operations give the uniform superposition of $r,b,c$ times $\tau^{-1}\sum_x w_x|x\rangle$. Thus the phase-only procedure measures a member of the nonzero support with probability at least $1/(2e)$ regardless of $\tau$, the root total $\sum w_x$, or the size of the support. Verification that a candidate is useful, or is an actual member of a required underlying domain, remains part of the operation. For exact histogram coefficients in $\mathbb Q(\zeta_\ell)$ of polynomial bit length, an arbitrarily accurate phase can be computed in polynomial bit time. For example, after one common denominator clearing, the norm of a nonzero algebraic numerator is an integer of magnitude at least one; bounds on all other conjugates give a polynomial-bit lower bound on its absolute value. For approximate real or complex input amplitudes the needed phase accuracy or an adequate small-value threshold must be charged.

## Preparing the normalized signed state

With exact values, independent estimates of $|F|^2$ have expectation $T$ and second moment at most $2e T^2$. Means of a constant number of samples give a multiplicative factor-two estimate with constant success, and the median of $O(\log(1/\xi))$ such means succeeds with probability at least $1-\xi$. The zero source gives zero identically. Evaluation at finite precision can use the bit length of a positive known lower floor for $\tau$ (one for a nonzero integral signed word measure). More generally the numerical oracle must price its stipulated precision.

With the resulting constant-factor estimate of $\tau$, fix $\Lambda$ within constant factors of $C\tau/\varepsilon$, with $C$ a sufficiently large absolute constant. In the uniform probe superposition compute $F$ and flag an amplitude $\operatorname{clip}_\Lambda(F)/\Lambda$, where clipping replaces magnitudes greater than $\Lambda$ by $\Lambda$ without changing phase. Compute, rotate and uncompute reversibly. Relative to the ideal unnormalized amplitudes the root-mean-square clipping error divided by $\tau$ is at most
$$
    \left(\frac{\mathbb E[|F|^2\,1_{|F|>\Lambda}]}{T}\right)^{1/2}
        \le \sqrt{2e}\,\tau/\Lambda .
$$
Thus the flag probability is $\Theta(\tau^2/\Lambda^2)=\Theta(\varepsilon^2)$. On acceptance, normalization increases the Euclidean error relative to the ideal unit state by at most a factor two. Apply the inverse transform and the phase cancellation above. The joint output is within $O(\tau/\Lambda)$ of the clean uniform probe registers tensored with the signed physical state. Undo preparation of the uniform probe registers. If a pure physical output is wanted, project these registers onto zero; this succeeds with probability $1-O(\varepsilon^2)$ and the normalized result still has error at most $\varepsilon$ with sufficiently large $C$. Standard rotation and Fourier approximation errors are budgeted in the same norm. A logarithmic number of independent batches in the inverse failure probability suffices at the stated per-trial acceptance rate.

In particular, on a common physical address space $E$ with two passing sets $A,B$, take $w=1_A+1_B-1_E$. This is $+1$ on $A\cap B$, $-1$ on $E\setminus(A\cup B)$, and zero elsewhere. All marked sums are obtained from the three **separate** root sums, with the same streaming mark in their common digit order. When $|A|+|B|\ge|E|$, at least half of the squared mass is on true joint addresses, even if there is only one. A constant-accuracy signed state therefore finds a verified joint address with constant probability, without one simultaneous range price, exact cardinalities of the two rare sets, or a named shared key. If the intersection is empty under that premise the signed source is identically zero. The proof specifically requires root-only marked sums on the three indicated populations; separately priced sums over different address domains or digit orders need a reconstruction of the common mark. [Failure-count identity](EQUIVARIANT_PREFIX_PARITY_ISOLATION.md#independent-marginal-parity-prices-can-detect-an-arbitrarily-rare-intersection)

## Tensor powers on a fixed coded frame

In a fixed integral Reed–Solomon frame a digitwise mark alone gives higher moments. Let the physical message be the $d$ systematic field readings $x\in\mathbb F_\ell^d$, which identify the original word under their digit bound. The ordinary digits at the $N$ outer positions yield the known evaluations $P_x(\alpha_j)$ after twiddling, with distinct $\alpha_j$ and $\deg P_x<d$. Take an integer $K\ge2$ with $\ell>K$ and $N>K(d-1)$, increasing the number of calibrated parity banks if necessary. For uniform independent $a_{j,s},t_i\in\mathbb F_\ell$ replace the streaming transform by
$$
     F(a;t)=\sum_x w_x\chi\left(t\cdot x+
           \sum_{j=1}^{N}\sum_{s=1}^K a_{j,s}P_x(\alpha_j)^s\right).
$$
This is one additive scalar phase made up of unary functions of the reported digits. An integer implementation can use a single residue counter of size $\ell$. Native eligibility and any other restrictions on the underlying signed population still have to be priced. [Coded integral frame](CODED_PRIMITIVE_DUAL_FRAMES.md)

At a fixed node $\alpha_j$ the average of the $2K$th moment enforces equality of the first $K$ power sums of the two tuples of $K$ evaluated values. Newton's identities determine all elementary symmetric functions in characteristic greater than $K$. Therefore the two monic polynomials in $Y$ whose roots are those values agree at every node. Before evaluation, their coefficients are polynomials in the outer variable $X$ of degree at most $K(d-1)<N$, so their products $\prod_i(Y-P_{x_i}(X))$ agree identically in $\mathbb F_\ell[X,Y]$. Unique factorization and message injectivity give equality of the two **multisets of complete physical messages**. There are at most $K!$ ordered partners for a fixed ordered tuple, with equal product of squared weight magnitudes after pairing. Hence
$$
                          \mathbb E |F|^{2K}\le K!\,T^K .
$$
The same reasoning at orders $2$ and $4$ gives the second moment $T$ and fourth moment at most $2T^2$. In particular phase-only support detection succeeds with probability at least $1/2$. For state preparation take $\Lambda$ between sufficiently large constant multiples of $\tau\sqrt K$ after constant-factor calibration. The relative squared tail lost to clipping is bounded by
$$
           \frac{\mathbb E|F|^{2K}}{T\Lambda^{2K-2}}
                      \le K! (T/\Lambda^2)^{K-1}\le e^{-\Omega(K)} .
$$
Choosing $K=O(1+\log(1/\varepsilon))$ gives trace or Euclidean accuracy $\varepsilon$ at flag probability $\Omega(1/K)$ and polynomial numerical and bit cost in $d,H,\log(1/\varepsilon)$ times the single marked root-sum cost. Twiddle factors and all powers of a digit can be compiled as a single scalar lookup on its ordinary residue. The inverse Fourier and unchirping require no population lookup.

These bounds implement the same-parent tensor test using random diagonal phases followed by a Fourier transform. The streaming construction pays one small fingerprint register on a common physical order. The coded construction pays redundant integral readings and uses one digitwise mark. The argument gives no bound on an intrinsically expensive unmarked native comparison, nor can it supply a missing marked sum on a separately presented marginal.

## Approximate probes and several separate failures

The phase-only readout is stable in mean square. If a computed value $\widetilde F$ has $\mathbb E|\widetilde F-F|^2\le\eta^2 T$, then pointwise
$$
  \operatorname{Re}(\overline F\,\operatorname{phase}(\widetilde F))
       \ge |F|-2|\widetilde F-F|.
$$
This follows by subtracting $\widetilde F$ in the inner product and using the triangle inequality, with the same bound at zero. Therefore the physical support probability in the streaming construction is at least $(1/\sqrt{2e}-2\eta)_+^2$. On the coded degree-two chart replace $2e$ by $2$. For a stochastic estimate, the same overlap is obtained with its coherently prepared coins and their uniform ideal state. The error criterion concerns the *combined signed probe*. Independent absolute errors on the larger uncancelled marginals may exceed it. Parseval in $t$ gives exactly this criterion if the oracle instead computes the transform of a known proxy measure with ordinary amplitude error at most $\eta\sqrt T$.

For $m$ separately priced failure indicators on the same addresses, use the signed weight $w=1-F$, $F=\sum_{j=1}^m f_j$. Suppose $\sum_E F\le|E|$ and let $J=\#\{x:F=0\}$. The squared mass on the sought words is $J$. The other squared mass is
$$
       \sum_{F\ge2}(F-1)^2\le (m-1)\sum_{F\ge2}(F-1)\le(m-1)J .
$$
Thus, when $J>0$, the normalized signed state has at least $1/m$ true mass. Preparing it with Euclidean error at most $1/(4\sqrt m)$ preserves a constant multiple of this success rate by the projection norm inequality. All oracle calls remain a sum of separate root-only marked prices. This gives a polynomial transition from two checks to any polynomial family with the same marginal failure bound. For an odd integer $h$, the higher-order guard $w=-\binom{F-1}{h}$ similarly gives true mass at least $1/(1+\binom{m-1}{h})$ whenever its signed total is nonnegative, using intersections of at most $h$ failure marks per term.

## Higher moments in the original digit order

The single-register stream can trade its field size for higher accuracy without changing presentations. For an integer $K\ge2$, use $\ell>K$ and introduce independent uniform coefficients on all powers $1,\ldots,K$ of each digit and each running fingerprint at the corresponding step. The original linear Fourier parameter $t$ can still be kept independent of these masks. The price uses the same register $S_i$, with one unary lookup of each polynomial. Put
$$
            C_K=K!\exp(dK^3 K!/(\ell-1)).
$$
Then $\mathbb E|F|^{2K}\le C_K T^K$ for every signed source.

To prove it fix the ordered $K$ original words. Newton's identities imply that at each step a surviving tuple of partner words has both the same multiset of current digits and the same multiset of current fingerprints. Let $P_i$ be the number of admissible partner prefixes. Let $M_i$ be the product of factorials of the multiplicities of equal current fingerprints of the originals. Thus $P_i M_i$ counts admissible partner prefixes with a specified matching of current fingerprints to original indices. At time zero it equals $K!$.

Condition on the previous $r$ values and write $A_j$ for an original old fingerprint, $a_j$ for its next digit. Exclude the choices of $r\ne0$ for which
$$
                   A_s+r a_j=A_l+r a_l,\qquad A_s\ne A_l
$$
for some $s,j,l$. There are at most $K^3$ such choices, since any solution requires $a_j\ne a_l$ and that triple determines $r$. At a good $r$, every partner label matched to original index $l$ at the new time must have had old fingerprint $A_l$ and used next digit $a_l$. Therefore each old partner prefix has at most $M_{i-1}$ extensions **including the new matching**, even if many actual prefixes share an old fingerprint. At a bad $r$ it has at most $K!$ extensions with matching: the chosen new matching uniquely determines the required next partner digits by dividing each difference of new and old fingerprint by $r$. Since $M_{i-1}\ge1$, the conditional expected multiplier of $P_{i-1}M_{i-1}$ is at most $1+K^3K!/(\ell-1)$. Iteration gives $\mathbb E P_d\le C_K$. The surviving relation on ordered original and partner tuples is symmetric, so the same arithmetic–geometric mean bound as for (1) proves the moment inequality for arbitrary complex weights.

With $\ell-1\ge d K^3 K!$ one has $C_K\le eK!$, yielding the same $O(\sqrt K\,\tau)$ clipping threshold as on the coded frame. Field-register size is quasipolynomial when $K$, $\log H$ and the desired accuracy's negative logarithm are polylogarithmic with $H$ at most quasipolynomial. For fixed $K=2$ the original sharper fourth-moment estimate already needs only $\ell>\max(2H,d+1)$.

For a very large numerical digit bound, stream a fixed-length injective binary encoding of each digit instead. This changes $d$ to the total physical address length and the digit bound in the hash to one. A transition that already supplies a complete written integer can apply the fingerprint updates for its bits in order, given just its incoming register and the integer, without adding any branches. Thus at fourth order the field and transfer overhead are polynomial in the *bit length* of this address. A compressed transition summing many different digit values at once must price its marked action or refine it explicitly. Any two separate pricers combined in the signed measure must use the same address encoding.

## Combining the same mark on different tower decompositions

Fix a physical address order. A tree node emitting an interval of this order can return two field residues and a phase weight. Within the interval compute its total $S=\sum r_i x_i$, local prefix sums $s_i$, and
$$
       C=\sum c_i,\qquad U=\sum c_i s_i,\qquad V=\sum c_i s_i^2 .
$$
The constant $C$ is input data. For successive intervals $A,B$ their combined values obey
$$
 S=S_A+S_B,\quad U=U_A+U_B+C_BS_A,\quad
 V=V_A+V_B+2S_AU_B+C_B S_A^2 .
$$
Thus a product transition multiplies the two local phase weights and the character of the displayed cross term, indexed only by $S_A,U_B$. The ordinary unary phases multiply as well. A sum transition adds weights with the same residue pair. Exact integer implementation can instead carry $V$ as a third residue. This gives a polynomial lift of an existing tree transfer at fixed field size measured numerically. Bit-reversed coefficient order puts every standard disjoint dyadic conductor subtree in one interval.

More generally, if each subtree of each separately used decomposition covers at most $b$ disjoint intervals in the chosen physical order, keep the two residues for each interval. Merge adjacent intervals by the same rule and retain the total phase. With fixed physical scopes and bounded arity, this costs $\ell^{O(b)}$ additional states and transitions per previous joint operation. This also covers different orders in two externally supplied pass sets, provided each has the stated run bound. An algebraic root pricer that does not expose these summaries must still supply the equivalent marked sum. For an explicitly given small matrix-product state, conventional exact norm contraction is also available. The single-register readout primarily reduces the requirements on separately supplied transfers and avoids a new same-word product of two such root prices.

Random diagonal preconditioning before a Fourier or Hadamard transform is a classical ingredient of fast Johnson–Lindenstrauss embeddings. Fourier fourth moments over finite fields are also studied by counting additive coincidences on curves. The explicit prefix-fingerprint recurrence above addresses an additional computational constraint: the diagonal phase must be evaluable on the same physical source using a bounded transfer register. [Ailon and Chazelle, *The Fast Johnson–Lindenstrauss Transform and Approximate Nearest Neighbors*](https://doi.org/10.1137/060673096) · [Mockenhaupt and Tao, *Restriction and Kakeya phenomena for finite fields*](https://arxiv.org/abs/math/0204234)

On binary addresses the linear parameters already distinguish the unordered pair of two bits, since their sum in odd characteristic is zero, one or two. The separate diagonal-square parameters can then be omitted from the fourth-order construction.

## Literal Walsh masks and Gaussian integer sums

There is a version of both moment proofs with a binary Walsh transform on the systematic physical address and fourth roots of unity for every other phase. For the original stream choose independent tables $g_i$ on the emitted digit alphabet and $h_i$ on the possible prefix fingerprint values, with every table entry uniform in $\mathbb Z/4$. The mark is
$$
       (-1)^{t\cdot\operatorname{bits}(x)}
       \prod_i \mathrm i^{\,g_i(x_i)+h_i(S_i(x))}.
$$
The Walsh bits need no injective map into the fingerprint field; they are simply the original fixed binary address. Averaging any table in the fourth moment tests equality modulo four of the multiplicities of each symbol on the two sides. All these multiplicities are zero, one or two, so the two digit multisets and the two running-fingerprint multisets agree exactly at every site. These conditions imply the same cumulative swap restriction used in (1). The proof of the bound is unchanged. At fixed tables Parseval over $t$ still gives exactly $T$. With integer weights all probe values are Gaussian integers, exactly computable by a signed transfer whose only new field register is the fingerprint. The inverse transform on the full output address consists of ordinary Hadamard gates. Unused binary encodings may be assigned arbitrary phases on unchirping and rejected on verification.

For order $2K$, take tables modulo a power of two $M>K$. The same multiplicity argument enforces the unordered $K$-tuples of digit and fingerprint values and the higher-order matching proof applies. The coded-frame version needs only one independent table on each outer symbol, since the multiset polynomial argument already ensures equality of complete message multisets. Binary address length, the numerical field, the table sizes and the reversible lookup costs are part of the marked-price implementation.

In fact the literal Walsh implementation on binary output digits needs no prime. Use the fingerprint group $G_0=(\mathbb F_2)^m$ with $Q=2^m\ge d+1$, choose independent uniform nonzero $r_i\in G_0$, and take $S_i(x)=\bigoplus_{j\le i:x_j=1} r_j$. Exact equality of the two fingerprint multisets at a given prefix implies $S_i(z)$ equals either $S_i(x)$ or $S_i(y)$ over *any* abelian group. The complementary difference is then zero in the latter case, because the local digit multisets already agree at all processed sites. Thus the two cumulative differences again have at least one zero entry. At a differing bit the active increment is the uniform nonzero $r_i$, giving the same reset probability $1/(Q-1)$, independent of the past. This proves (1) with $Q$ in place of $\ell$ and a single $\lceil\log_2(d+1)\rceil$-bit XOR register. At higher order the good-step argument also holds: a crossed equality with different old fingerprints forces different next bits, whose XOR is one, so it uniquely specifies the bad $r_i$. Taking $Q-1\ge dK^3 K!$ gives the same higher-order estimate. These binary implementations rely on the independent table phases, which test full multiset equality.

## Real signs on an uncoded stream

A single XOR register also suffices when every marked integer transition must have sign in $\{+1,-1\}$. Let $x$ be the injective binary physical address of length $d$. Set $Q=2^m$ with $Q>1$. Take independent uniform nonzero $r_i\in\mathbb F_2^m$ and put $S_i(x)=S_{i-1}(x)+r_i x_i$, $S_0=0$. Independently draw uniform signs $e_i(b)$ and $h_i(s)$ for each bit $b$, register value $s$, and position $i$. Define
$$
 F=\sum_x w_x(-1)^{t\cdot x}\prod_i e_i(x_i) h_i(S_i(x)).
$$
At any fixed mask the uniform binary Walsh address $t$ gives $\mathbb E_t|F|^2=T$. For $K\ge2$, write $M_K=(2K-1)!!$ and $A_K=\binom{2K}{2}$. Then
$$
  \mathbb E|F|^{2K}\le
     M_K\big(1+M_K^2 A_K/(Q-1)\big)^d T^K.                         \tag{2}
$$

To prove (2), expand the moment on $2K$ words. Averaging the digit and register signs leaves only tuples for which every bit value and every register value occur an even number of times at every corresponding step. Fix the words. Call position $i$ exceptional if $r_i=A+B$ for any two distinct previous register values $A,B$ among the $2K$ words. Conditional on the past its probability is at most $A_K/(Q-1)$. For any specified set $E$ of positions the probability that all are exceptional is at most $(A_K/(Q-1))^{|E|}$.

On a consecutive stretch without exceptional positions, two matching final registers must have been equal immediately before the last update and must have used the same bit there. Indeed a collision between unequal previous registers would require their difference to equal the nonzero $r_i$, and unequal bits cannot collide from the same register. Iterating backwards proves that those words had identical bit strings on the whole stretch. Since every final register value has even multiplicity on a surviving tuple, there is a perfect matching of its $2K$ word indices for which both words in each pair agree throughout the stretch. At every exceptional site the even digit multiplicities admit a perfect matching for that site as well. Thus for an exact exceptional set $E$, all survivors are covered by at most $M_K^{2|E|+1}$ schedules of matchings on the bit positions.

For each fixed schedule, the sum of absolute weight products over all respecting tuples is at most $T^K$. Set unsupported weights to zero. At each position choose one independent bit for each matched pair. This parametrizes all compatible tuples and each free bit occurs in precisely two word factors. Sum that variable and apply Cauchy–Schwarz to those two factors, replacing each by its partial Euclidean norm. Repeating over all variables leaves $2K$ copies of $\sqrt T$. This proof allows arbitrary dependence of each word weight on its own complete address. For fixed $E$, discard the constraints on nonexceptional sites after imposing a schedule and use the uniform probability bound for all sites of $E$ to be exceptional. Summing the resulting bound over $E$ proves (2).

Taking $Q-1\ge dM_K^2A_K$ gives $\mathbb E|F|^{2K}\le e M_K T^K$. For $K=2$ one can take $A_2=1$ in (2): conditioned on all parity constraints through the previous step, the four previous registers have either one value or only two distinct values. Bounding the conditional probability of the nominated exceptional positions along surviving histories gives the same product bound. Equivalently one can define this smaller exception indicator to be zero when the previous register multiset fails parity; this agrees on every surviving history. Thus $Q-1\ge9d$ gives a fourth moment at most $3eT^2$ and a phase-only verified support probability at least $1/(3e)$. For real signed inputs the root-only probe is real and its nonzero phase is exactly its sign. The only alphabet stored in the transfer beyond its original state is the $m$-bit register. If complex physical weights are supplied, the diagonal masks still take only real signs, while the final phase may be complex.

At higher order $M_K\le(2K)^K$. The same clipping proof gives exponentially small squared tail at threshold $C\sqrt K\,\sqrt T$, with flag probability $\Omega(1/K)$ after fourth-moment calibration. The register and the $O(dQ)$ random signs have quasipolynomial cost for polylogarithmic $K$. All statements presume coherent access to the single marked root sum on the indicated stream. A common integral coded frame offers an order-independent alternative with only unary masks and a separate direct guarantee for balanced joint verification. [Unary Hadamard masks on native words](UNARY_HADAMARD_MASKS_ON_NATIVE_WORDS.md)

## Normalizing a vector of marked sums in the copy register

Suppose a single marked transform has the form
$$
     F_g(t)=\sum_x w_x m_g(x)\chi_t(x),\qquad |m_g(x)|=1,
$$
on a finite abelian address group with an efficiently invertible unitary Fourier transform. Extend $w$ by zero at unused addresses. Let $T=\sum|w_x|^2>0$. Parseval gives $\mathbb E_t |F_g(t)|^2=T$ for every mask $g$. Assume the priced mask family satisfies $\mathbb E_{g,t}|F_g(t)|^4\le C T^2$. These hypotheses hold for the real and complex constructions above. They allow a preparation with no acceptance flag and no estimate of $T$.

Take $m$ copies, implemented as basis states $j$ of one register. Choose independent uniform frequency shifts $s_1,\ldots,s_m$ and one common mask $g$. For each $t$ compute the vector
$$
            v(t)=(F_g(t+s_1),\ldots,F_g(t+s_m)).
$$
On the uniform superposition of $t$, prepare the copy register in $v(t)/\|v(t)\|_2$, using any unit vector at zero, then erase the computed list reversibly. This uses $m$ single marked root sums at each coherently queried frequency, with the original signed measure and the same diagonal mask. Compare against the ideal amplitudes $v(t)/\sqrt{mT}$ on the same registers. This ideal state is globally normalized even with $g$ and all shifts fixed. Inverting the transform on $t$ and undoing the known factors $m_g(x)\chi_{s_j}(x)$ yields exactly
$$
           \frac{1}{\sqrt m}\sum_j |j\rangle
              \ \otimes\ \frac{1}{\sqrt T}\sum_x w_x |x\rangle .
$$

Write $U=\|v(t)\|^2/(mT)$. Conditional on any $g,t$, the $m$ squared magnitudes use independent uniform shifted frequencies, and their conditional mean is $T$. Therefore $\mathbb E U=1$ and $\mathbb E(U-1)^2\le(C-1)/m$, where the expectations include the mask and shifts. The squared Euclidean error between the implemented and ideal rows is exactly $(1-\sqrt U)^2$, including at a zero row. Since $|1-\sqrt U|\le|1-U|$, the full output with coherent uniform seeds has Euclidean error at most $\sqrt{(C-1)/m}$. Equivalently, with classical random seeds this bounds the root-mean-square state error. The inverse transform and all unchirp operations preserve this bound. Discarding the copy and seed registers gives the same bound in trace distance for the physical output. A comparison to a pure *joint* reference also permits undoing the ideal uniform registers without measuring them.

If the computed vector $\widetilde v$ satisfies $\mathbb E\|\widetilde v-v\|^2\le m T\eta^2$, the Euclidean error rises by at most $2\eta$. Indeed compare the unit vector prepared from $\widetilde v$ first to $\widetilde v/\sqrt{mT}$, then to $v/\sqrt{mT}$. The first distance is $|1-\|\widetilde v\|/\sqrt{mT}|$, whose $L^2$ norm is at most $\sqrt{(C-1)/m}+\eta$ by the reverse triangle inequality. The second has $L^2$ norm at most $\eta$. Any error of the vector preparation circuit is added separately. Exact signed integer values permit a zero test and the usual computation of rotations from the written list in polynomial bit time. Small $T$ need never be supplied to the circuit.

Consequently a true event of ideal squared mass $p$ is reached with probability at least $(\sqrt p-\sqrt{(C-1)/m}-2\eta)_+^2$, with gate errors budgeted in the same norm. For a balanced two-test intersection take $p\ge1/2$ and $m\ge16(C-1)$ to obtain a constant success probability from the individually marked sums. For $h$ separate tests satisfying the failure-count premise above, $m\ge4h(C-1)$ yields success at least $1/(4h)$ at exact precision. This holds for diffuse and complex signed weights as well as integral unit weights. The construction pays for a vector preparation on $m$ entries and for the separate marked sums. Its use of parallel shifted frequencies dispenses with a simultaneous price of two native records.

On a binary Walsh address, an input-independent random subspace gives the same bound using only an $h$-dimensional bank of shifts for $m=2^h\le2^d$. Use every $s\in H$ for a uniformly sampled $h$-dimensional subspace $H\subset\mathbb F_2^d$. For fixed $g$, averaging $|F_g(t)|^2/T$ over $t+H$ retains precisely its Fourier coefficients indexed by $H^\perp$. Any fixed nonzero lag lies in $H^\perp$ with probability $(2^{d-h}-1)/(2^d-1)\le1/m$. Parseval, followed by the average over $g$, proves the same variance bound. At full dimension every row has its ideal norm. In this subspace construction $U(t)$ is constant on $t+H$. Choosing the uniform copy state on zero rows makes the implemented component at $(t,s)$ a single function of $t+s$ divided by $\sqrt m$. After the inverse Walsh and shift correction the copy register thus factors out *exactly* for every fixed mask and subspace, including when some coset has zero Fourier mass.

## A two-frequency test with a uniform contraction on the perpendicular space

The universal fourth-moment property gives logarithmic precision cost even for the original uncoded stream. Let $N=2^d\ge2$, write $U_g$ for multiplication by $m_g$ followed by the normalized Walsh transform, and assume that for **every** unit vector $u$ on the full address group,
$$
      \mathbb E_{g,t}\,|\sqrt N (U_g u)_t|^4\le C .
$$
The universal quantifier permits unused addresses and arbitrary phases on a trial vector. The streaming and coded masks above satisfy this on their respective message domains when the unitary maps and the moment bound extend to the whole employed address space. In particular the binary stream meets it on all $2^d$ addresses. A code with unused binary encodings requires a separate bound on their masking or a projection onto the valid domain before each test.

Let $w\ne0$ be the signed source and $u=w/\|w\|$. Choose an independent $g$ and a uniform nonzero shift $h$. Transform by $U_g$, and on each unordered pair $\{t,t+h\}$ project onto the direction $(F_g(t),F_g(t+h))$, using the zero projector if both entries are zero. Undo $U_g$ on acceptance. These are simultaneous orthogonal block projections in the quantum state, implemented with two coherent marked root sums at the two class addresses, a two-component rotation, and uncomputation. Their directions need no source norm. Write $P_{g,h}$ for the accepted projector back on original addresses. Every such projector fixes $u$.

For unit $v\perp u$ let $a_t=\sqrt N(U_g u)_t$, $b_t=\sqrt N(U_g v)_t$. At fixed $g$ and independent uniform $t,s$, orthogonality gives
$$
     \mathbb E_{t,s}|a_t b_s-a_s b_t|^2=2 .
$$
Set $D_{ts}=|a_t b_s-a_s b_t|^2$. On $L_t=\{|a_t|^2>B\}$ the mean of $D_{ts}$, including the indicator, is at most
$$
  2\mathbb E(|a_t|^2 1_{L_t})+2\mathbb E(|b_t|^2 1_{L_t})
          \le 4C/B .
$$
The first inequality uses conditional Parseval for the other independent frequency. For the second term use Cauchy–Schwarz, $\mathbb E|b_t|^4\le C$, and $\Pr(L_t)\le C/B^2$. All these latter estimates include the mask. The same bound holds for $L_s$. Take $B=8C$. Outside $L_t\cup L_s$ at least one unit of mean determinant energy remains and the denominator $|a_t|^2+|a_s|^2$ is at most $2B$.

Orthogonal projection in each two-component block rejects squared norm at least $D_{ts}/[N(|a_t|^2+|a_s|^2)]$, with a zero lower bound for a zero denominator. Averaging all $N/2$ blocks over nonzero shifts amounts to one half of the mean quotient over distinct oriented pairs. Passing from independent pairs to distinct ones can only increase this mean since the diagonal numerator vanishes. Consequently
$$
 \mathbb E\|(I-P_{g,h})v\|^2\ge\frac1{32C},\qquad
 \mathbb E P_{g,h}\preceq uu^*+
                 (1-1/(32C))(I-uu^*) .                              \tag{3}
$$
For a valid-domain subspace in a larger Walsh group, it suffices that the moment estimate holds on this subspace and $u$ belongs to it. Require a valid starting state, or project onto that domain once at the start. Reject a projection outside the valid domain after undoing $U_g$; this further contraction fixes $u$ and prevents leakage into unbounded directions on the next round.

Starting with any physical density matrix $\rho$ of overlap $a=\langle u,\rho u\rangle>0$, use fresh tests and retain the path only on acceptance. The absolute target mass stays exactly $a$ in the averaged unnormalized output. Conditional on every earlier path, the surviving orthogonal squared mass contracts by the factor in (3), hence after $k$ tests its total is at most $(1-a)(1-1/(32C))^k$. Acceptance probability is at least $a$. The normalized accepted state has trace distance to $uu^*$ at most $\sqrt{(1-a)(1-1/(32C))^k/a}$. The constant-overlap phase-only or copy-register sources above therefore give arbitrarily accurate signed-state preparation at constant batch acceptance and $O(C\log(1/\varepsilon))$ two-frequency tests using only fourth moments. A zero source rejects deterministically at the first test. With finite arithmetic, bound the accumulated norm error of the implemented tests and budget it relative to the acceptance floor. Exact integer signed probes admit the required zero tests and rotations to the indicated precision. Each test still needs the signed root sum to the precision necessary for its two-component direction. Equation (3) does not itself provide that root sum for an arbitrary native predicate.

## A single differing local mark in a two-frequency test

For an order-independent real-sign mask with six-wise independent word signs, the phase shift between the two prices can be only one literal mark. Let $\ell(x)\in\{0,1\}$ come from a written ensemble of binary readings that separates every two distinct valid physical addresses with probability at least $\rho>0$. The reading can be nonlinear in the address. Embed the word reversibly as $|x,\ell(x)\rangle$ for this one test, then apply the common random word sign $m_x$ and the binary Walsh transform. Pair frequencies differing only on the appended bit. As before, reject the complement of the valid embedded space after undoing the transform, then uncompute the extra bit. The prior physical state and all signed pricers use the same reading. The real unary tables on more than $5(d-1)$ coded sites give the sufficient six-wise independence at polynomial price in the written table size. [Unary masks in independently ordered presentations](UNARY_HADAMARD_MASKS_ON_NATIVE_WORDS.md)

Fix orthogonal unit physical states $u,v$, a reading $\ell$, and a physical Walsh address $t$. Let $a,a'$ denote the two unnormalized frequency amplitudes from $u$, and $b,b'$ the corresponding amplitudes from $v$. Write $\chi_x=(-1)^{t\cdot x}$ and $\xi_x=(-1)^{\ell(x)}$. The determinant $D=ab'-a'b$ is the quadratic sign polynomial
$$
   D=\sum_{x<y} c_{xy}m_x m_y,\qquad
   c_{xy}=\chi_x\chi_y(u_xv_y-u_yv_x)(\xi_y-\xi_x).
$$
Averaging the signs gives $\mathbb E|D|^2=\sum |c_{xy}|^2$. Averaging readings gives at least $4\rho$, since $\sum_{x<y}|u_xv_y-u_yv_x|^2=1$.

For any unit linear form $A=\sum_x \lambda_x m_x$, one has
$$
           \mathbb E |DA|^2\le5 \sum_{x<y}|c_{xy}|^2 .
$$
Indeed the coefficient of $m_i$ in the multilinear product is $\sum_{j\ne i} c_{\{i,j\}}\lambda_j$. The sum of their squared magnitudes is at most $2\sum_{i<j}|c_{ij}|^2$ by Cauchy–Schwarz. Each cubic coefficient has three terms; its squared magnitude is at most three times the sum of their squared magnitudes, giving a total at most $3\sum_{i<j}|c_{ij}|^2$. Six-wise independence makes distinct monomials of degrees one and three orthogonal. This proves the bound also for complex word amplitudes.

Taking $A=a$ and $A=a'$ and using Cauchy–Schwarz at each fixed $\ell,t$ gives
$$
 \mathbb E\frac{|D|^2}{|a|^2+|a'|^2}\ \ge \frac{(\mathbb E|D|^2)^2}{\mathbb E[|D|^2(|a|^2+|a'|^2)]}
 \ \ge\ \frac1{10}\sum_{x<y}|c_{xy}|^2 ,
$$
with zero lower bound when the determinant vanishes identically. The factor of one half converting oriented pairs to physical rejection yields a uniform gap $\rho/5$. A uniform systematic bit on $D_0$ address bits gives $\rho\ge1/D_0$, even with an arbitrarily interleaved tape. A random coded position followed by a random binary Walsh bit of its injectively encoded field symbol has $\rho\ge(1-(d-1)/N_{\rm code})/2$. Only one of these extra bits is used per test.

The actual two components are proportional to $(Z_0+Z_1,Z_0-Z_1)$, where $Z_i$ is the signed root response with the one reading fixed to $i$ and all remaining phases common. Thus only the projective pair $[Z_0:Z_1]$ on nonzero blocks is necessary for filtering a known occupied source. A zero-pair detection allows the zero projector there and gives a separate empty-source rejection rule. A single nonzero unknown complex factor multiplying both conditional prices can depend arbitrarily on the reading, masks and other frequencies. It cancels in the projector. Two unrelated factors do not give this response. Equation (3)'s logarithmic-precision filtering proof then applies with $\rho/5$ in place of $1/(32C)$, from an initial state with positive overlap at the stipulated cost. This removes a dense *difference* between the marked prices. The shared marked restrictions defining their ratio still need an implementation.

A projective supplier may explicitly return no equation on some pairs. Use the identity on each such pair, preserving the target. Let $\theta$ be the probability of this outcome for a uniform pair, including the masks and reading. For any unit trial state $v$, the lost expected rejection is at most the averaged trial mass of the failed blocks. In oriented-frequency notation this is $\mathbb E[1_{\rm fail}|b_t|^2]\le\sqrt{C\theta}$ by the universal fourth moment, since failure status is shared by both orientations of a pair. Thus the gap remains at least $\rho/5-\sqrt{C\theta}$ in the six-wise case, or $1/(32C)-\sqrt{C\theta}$ in (3). The failure rate can be upper-bounded directly by independent uniform pair trials, including bounded work caps in the definition of failure. This does not require a physical target or a sample from its squared mass. If the available readings are chosen before the independent word signs and the Walsh frequency, a sharper version incorporates eligibility into $\rho$: the probability of an eligible reading distinguishing each pair of valid addresses suffices, by applying the coefficient-square proof only to those readings. On a known occupied source the freely chosen direction of a proved zero block is harmless. A pair supplier with a possible numerical or randomized false equation must also budget its error in the test.

## Starting from single-bit ratios along a path

Exact projective responses for adjacent physical Walsh frequencies suffice for initialization when the supplier also accepts a small unary rational perturbation of the weights. This avoids needing an absolute marked sum to seed the spectral test. On $D$ systematic binary bits take independent uniform $j_i\in\{1,\ldots,S\}$ with $S\ge 2^D D/\xi$, and put $z_i=1+j_i/(DS)$ for $D\ge1$. Use the positive tilt $r(x)=\prod_{i:x_i=1}z_i$, so that $1\le r(x)\le e$. Each local factor has $O(D+\log(2D/\xi))$ bits. All products can be cleared by one common denominator of polynomial bit length. Although the interpolation alphabet has exponentially many options, only one binary integer per position is sampled and its written value is used as a scalar transition weight.

Use a classically sampled efficient diagonal mask $g$. Conditional on $g$, for each $t$ the raw transform $F_{g,z}(t)$ of $w(x)r(x)$ is a nonzero multilinear polynomial in the $z_i$ when $w\ne0$. Each physical word gives its own monomial with a nonzero coefficient. The polynomial identity bound on this Cartesian grid gives $\Pr_z[F_{g,z}(t)=0]\le D/S$. Thus with probability at least $1-\xi$ every one of the $2^D$ frequencies has nonzero transform. The estimate also bounds the joint probability over independent $g,z$. [Finite-grid identity bound](SIGNED_ROOT_WINDOW_SELECTION.md#one-measurement-after-an-exactly-cancelled-root)

For fixed good $g,z$, reconstruct the relative amplitude $F_{g,z}(t)/F_{g,z}(s)$ along a path of at most $D$ single-bit changes from an anchor $s$ to $t$. The local oracle supplies the projective zero/one sums for the bit changed at each step, under the common remaining masks. Their sum and difference give the two neighboring frequencies up to the same factor. Multiplying their ratios telescopes exactly. The deterministic path and its arithmetic can be implemented coherently. For rational signed root sums of bounded bit length the intermediate products and their precision have polynomial cost; recomputing and cancelling the common phase of the anchor is unnecessary. A supplier limited to the untilted weights must separately justify its action on the perturbed weights. A Gaussian-rational unit-circle grid using the injective parametrization $j\mapsto(1+\mathrm i j)/(1-\mathrm i j)$ yields the same nonvanishing result without changing magnitudes when the supplier prices those complex unary marks.

The copy-register construction or the ordinary phase-only readout can now use these anchored relative amplitudes in place of absolute amplitudes; at every frequency they differ by the same nonzero scalar. For a common fixed mask the normalized copy vectors acquire only a global phase. With classical random masks this phase does not affect the physical density matrix. The universal moment bound applies to the tilted vector conditional on the tilt, since the mask is sampled independently. The two-frequency filtering proof prepares the normalized tilted vector to the chosen accuracy; resampling masks for its tests requires projective prices of only the tested pairs, even if some pairs happen to be zero. Finally flag amplitude $1/r(x)$ on the physical register. On the ideal tilted state this succeeds with probability $\sum|w|^2/\sum|w r|^2\ge e^{-2}$ and gives exactly the original normalized signed state. This operation and its acceptance floor are independent of the target mass. Failed rational-grid trials or arithmetic errors have their stipulated contribution to the output error budget.

For the phase-only initialization there is also a bound when the projective method reports explicit failures. Use an independent uniform anchor $s$ and a fixed order of changing the bits on the path to uniform $t$. The displacement $t+s$ is independent of $s$, so every intermediate vertex is uniform even after conditioning on that displacement. If the average failure probability on a uniform vertex and a uniform systematic bit is $\theta$, then the expected fraction of $(s,t)$ with a failed path is at most $D\theta$ by a union bound, allowing failure to depend on the mask and tilt. Assign any unit phase on failure. Compared seed by seed with the exact phase-only state up to the anchor's global phase, the root-mean-square norm loss is at most $2\sqrt{D\theta+\xi}$ including the nonvanishing trial. Thus sufficiently small measured $\theta$ retains constant average initial target overlap for a constant fourth-moment bound. Bounded failures on direct subsequent pair tests are handled by the contraction estimate above. The argument prices ratios of actual signed sums and does not turn a cheap pointwise bit test into their joint price.

In fact the bipartition by the queried bit improves $\rho/5$ to $\rho/3$. Write $a=A_0+A_1$ and $a'=A_0-A_1$ according to the physical bit. Every nonzero coefficient of $D$ crosses these two classes. Under independent signs, conditioning on one side makes $D$ linear in the signs on the other. For any two complex Rademacher linear forms $L,A$, Cauchy–Schwarz and the fourth-moment bound give $\mathbb E|LA|^2\le3\|L\|_2^2\|A\|_2^2$, with the norms of their coefficient vectors. Conditional application and averaging yield $\mathbb E |D A_i|^2\le3\mathbb E|D|^2\|u_i\|_2^2$ for the restriction $u_i$ to either class. All expectations have degree at most six, so the same calculation holds for the stipulated six-wise signs. Since $|a|^2+|a'|^2=2(|A_0|^2+|A_1|^2)$, the denominator estimate has constant six instead of ten. The resulting block rejection is at least $\rho/3$. For a verified witness without coherent preparation, an alternative uses only single-bit projective directions under one randomly isolated scalar grade. [Isolation and projective bit readout](INTERLEAVED_FIRST_SHELL_THRESHOLDS.md#witness-from-single-bit-directions-at-one-input-chosen-weight)
