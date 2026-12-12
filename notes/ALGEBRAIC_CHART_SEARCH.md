# Searching an algebraic family of lattice vectors at the original energy

The parameters of a proposed change of coordinates may range over an exponentially large residue field. A polynomial basis converts the entire family to a short list of explicit candidate words. This suffices for exact shortest-vector search whenever the family contains a minimum. A second algorithm decides exact membership in the family as well.

## Keeping all represented words in a polynomial basis

Let coordinate $j$ of an encoded word have a finite alphabet $A_j$ of distinct field labels. A proposed family specifies its label as $P_j(u)/Q_j(u)$ in $k$ common field parameters. Let $\Delta_j$ bound both degrees. A word is represented if some point over the algebraic closure gives all its labels with every denominator nonzero. All the coefficients of the formulas can be computed from the instance.

For each $t\in A_j$ form

$$
 F_{j,t}(u)=\prod_{s\in A_j,\ s\ne t}(P_j(u)-sQ_j(u)).
$$

At a parameter representing a word, exactly the factor indexed by the true label is nonzero in this list. Start with the empty prefix and polynomial $1$. At stage $j$, extend every retained prefix by every $t\in A_j$, multiplying its polynomial by $F_{j,t}$. Use Gaussian elimination on the monomial coefficients to retain an independent subset spanning these products. Store the *original product and its prefix* for each selected column.

**Every represented word survives all stages.** At a parameter realizing it, its true prefix product is nonzero, and every other prefix of that length evaluates to zero. Thus, once generated, its column cannot be expressed as a linear combination of the other columns. Induction starts at the empty prefix. The proof works in every field characteristic, for parameter points in extension fields and for any pivot order. Empty alphabets give an empty chart. A singleton alphabet contributes the factor $1$.

Put $D_0=\sum_j(|A_j|-1)\Delta_j$ and $L_0=\binom{k+D_0}{k}$. The final list and every intermediate basis have at most $L_0$ entries, the dimension of the space of polynomials of degree at most $D_0$. With supplied expanded polynomials, the total cost is

$$
     \operatorname{poly}(S,\textstyle\sum_j |A_j|)\,L_0^{O(1)}.       \tag{*}
$$

Indeed at most $|A_j|L_0$ columns of length at most $L_0$ reach any one elimination. Ordinary coefficient multiplication and Gaussian elimination both have polynomial cost in those dimensions. For circuit input include expansion up to the largest intermediate degree when charging construction. The algorithm uses no field scan, energy discretization or parameter recovery. In particular the dependence on $D_0$ is singly exponential in $k$. If the construction, decoding and total number of charts have polynomial input cost, $D_0=n^{O(1)}$ and $k=O(\log^*n)$, the resulting cost is $n^{O(\log^*n)}\operatorname{poly}(S)$.

Decode each surviving word and test its integrality, original congruences, nonzeroness and original energy directly. Gaussian elimination can also retain a word with no parameter preimage. A passing word still supplies a genuine lattice vector. If a global minimum is represented, the least passing energy is the exact global minimum. An empty passing list through an energy cap rules out every represented nonzero vector through that cap. Without a coverage proof, the least passing energy supplies an upper bound on the original minimum, and deciding whether that word belongs to the chart can require the elimination procedure below. The same reasoning applies to block labels with the least-cost lifts and zero-label convention given below. [Multivariate basis replay](../code/experiments/chart_candidate_basis.py)

## The finite-parameter theorem

Let $G$ be a positive definite integral Gram matrix of dimension $D$. Fix a squared energy cap $B$ and a signed binary encoding large enough for every vector with $x^{\mathsf T}Gx\le B$. Use integer lattice-basis coordinates, or ambient integer coordinates subject to further specified additive congruences. Rational metrics can be scaled by a common denominator.

A chart specifies the bits of the word as rational functions $b_j=P_j(u)/Q_j(u)$ over an explicitly represented finite field $K$. There are $d$ bit positions, $k$ shared parameters and a degree bound $\Delta$. Coefficients may depend on the input prime and root. The searched set is the set of **integer words** with bits in $\{0,1\}$ obtained at one common point of $\overline K$ where all denominators are nonzero. Restriction of the parameters themselves to $K$ can define a smaller set.

For a supplied chart the deterministic algorithm returns a nonzero word of least original energy below or at the cap in this set, or certifies that the set contains no such word. Its bit cost is

$$
             ((2+\Delta)\operatorname{poly}(S))^{O((k+1)^2)}.
             \tag{1}
$$

Here $S$ includes the input and chart descriptions, and field arithmetic takes polynomial bit time. Polynomial formulas may be supplied by arithmetic circuits with the stated degree bound on their intermediate computations. The algorithm can search a list of charts at the sum of the costs. A quasipolynomial list, polylogarithmic $k$, and $\log(2+\Delta)=\operatorname{polylog}(S)$ give quasipolynomial total cost. If the union contains a global minimum, the returned minimum is globally exact.

In a lattice basis $|x_i|^2\le B(G^{-1})_{ii}$ by Cauchy–Schwarz. The energy of a basis vector supplies a polynomial-bit cap for the global minimum. The required bit lengths are therefore polynomial in the input size, including for nonfree fixed-rank modules with large integral metrics. The theorem makes no numerical smallness assumption on the cap. Constructing a chart cover that always contains a minimum remains open.

## Compiling the integer constraints

Impose $b_i(b_i-1)=0$. On this locus all outputs are ordinary bits, even in characteristic two. Two's-complement decoding writes each $x_i$ as a signed integer weighted sum of these bits. Expand $x^{\mathsf T}Gx$ into polynomially many weighted Boolean monomials of degree at most two. Replace any negative term $-w t$ by $w(1-t)-w$. Move the constant into the target. It suffices to compare $T=\sum_j w_j t_j$ with an integer, with $w_j\ge0$ and the $t_j$ Boolean on the allowed inputs. A negative adjusted upper bound rejects immediately. Exclude the all-zero word by $\prod_i(1-b_i)=0$.

There is a polynomial-size arithmetic circuit of **polynomial degree** for this comparison in every characteristic. Let $N$ be the number of weighted terms. At binary column $\ell$ of the weights, compute the coefficients of

$$
                  \prod_{j:\,(w_j)_\ell=1}(1-t_j+t_j Z).
$$

At a Boolean input the product is a single monomial. Its coefficient at $Z^h$ indicates that exactly $h$ active terms contribute in this column. The coefficients have degree at most $2N$ in the bits and are computed by ordinary polynomial multiplication in $Z$.

Scan columns from low to high. The state consists of a carry $c\in\{0,\ldots,N\}$ and the comparison of the processed bits with the corresponding part of the target. A count $h$ emits $(c+h)\bmod2$ and updates the carry to $\lfloor(c+h)/2\rfloor$. An unequal higher bit overrides the previous comparison. An equal higher bit keeps it. Transition matrix entries are sums of the column indicators. At a Boolean input each state has exactly one active transition. Start at zero carry and equality, append enough zero columns to flush the carry and read all target bits, then sum the accepting states. With $L$ columns the final indicator has degree at most $2NL$. No new unknown is needed for any carry. The procedure gives either an equality or an inequality test.

For a congruence $\sum_j w_j t_j\equiv h\bmod M$, reduce the weights and $h$ into $[0,M-1]$. In the resulting sum range there are at most $N+1$ integers of the form $h+aM$. Sum the equality indicators for these mutually exclusive values. Each congruence contributes one equation. Both the circuit size and its degree depend polynomially on the bit lengths of the weights and moduli.

## Elimination and witness extraction

Add $v\prod_j Q_j=1$ with one extra variable. On this locus use the polynomial expression $b_j=vP_j\prod_{i\ne j}Q_i$. Substitute it into the Boolean equations, the congruence tests, the nonzero test and the comparison with the energy threshold. Require each validity indicator to equal one. The resulting degree bound is $H=(2+\Delta)\operatorname{poly}(S)$. Expanded coefficient tables in the $k+1$ variables can be formed in $H^{O(k+1)}$ field operations per gate.

If these equations have no common zero over $\overline K$, the effective Nullstellensatz gives an identity $\sum_i A_i f_i=1$ of degree at most $(3H)^{O(k+1)}$. To avoid the degree-two exception in the sharp theorem one can cube every nonconstant equation first, preserving the zero set. Dispose of constant equations directly. Test for the identity by linear algebra in the coefficients of the $A_i$. A linear system over $K$ is consistent over $\overline K$ exactly when it is consistent over $K$. The matrix dimensions give (1). This test introduces no field equation of degree $|K|$. [Kollár, Sharp Effective Nullstellensatz, Theorem 1.5](https://doi.org/10.1090/S0894-0347-1988-0944576-7)

Binary-search the first feasible integer threshold in $[0,B]$. At that energy, fix the bits in turn, retaining a value only when the augmented system remains consistent. Polynomially many consistency calls suffice. Decode the word and verify its original membership, nonzeroness and energy. This works also when the set of admissible parameters for an output has positive dimension. A negative result certifies emptiness within the chart.

The multivariate replay implements the polynomial-basis search (*). A separate univariate replay uses polynomial gcds for exact image membership and checks integer carries in characteristics two, three, five and seven. The general multivariate elimination bound (1) is proved above. [Basis implementation](../code/experiments/chart_candidate_basis.py) · [Univariate elimination and carry checks](../code/experiments/algebraic_chart_search.py)

## Block evaluations at one split prime

Set $n=md$, $\theta=\omega^d$, and write $f=\sum_{i<d} X^i z_i(X^d)$ with $\deg z_i<m$. The prime congruence is $\sum_i\omega^i z_i(\theta)=0\bmod p$, and the original energy is $\sum_i\|z_i\|^2$. Enumerate the integer block ball of radius $\sqrt B$, storing for each evaluation the cheapest representative and the cheapest nonzero representative if one exists. There are at most $(1+2\lfloor\sqrt B\rfloor)^m$ words. On the native family $B=O(n)$, so $m=\operatorname{polylog}(n)$ gives quasipolynomial table cost.

For a chart on the evaluations, impose $\prod_{s\in\mathcal A_i}(P_i-sQ_i)=0$ for the table alphabet $\mathcal A_i$, and impose the exact prime congruence. Each alphabet may use a supplied injective relabelling: interpolate its inverse and each bit of the lift cost on the finite alphabet. These interpolation degrees are less than $|\mathcal A_i|$. Compute the integer energy comparison by the preceding circuit. Alternatively when $dB<p$ one can impose exact total energy $e$ over $\mathbb F_p$ and try the polynomially many native energies. Every nonzero label tuple gives a nonzero word. For the all-zero tuple, test chart membership and use one cheapest nonzero zero-residue block with zero in the other blocks. This treats table collisions without a unique-decoding assumption. Fix one admissible label at a time to recover a least-cost tuple. With maximum alphabet size $M$, the cost including elimination is $((2+\Delta)\operatorname{poly}(S,d,M))^{O((k+1)^2)}$ plus table construction.

For an explicit family, index the $d$ labels by binary digits. Take each label to be the product of a row, $O(\log d)$ matrices of size at most $r$, and a column, choosing the factors according to those digits. The entries of these tensor-train cores give $O(r^2\log(2d))$ shared field parameters and degree $O(\log(2d))$. Every binary tensor with prefix/suffix unfolding ranks at most $r$ has such a representation, by successive row-space factorization. Multiply each label by a supplied nonzero rational function of additional shared parameters. The algorithm jointly optimizes the full congruence and the integer energy throughout this family. With polylogarithmic $m,r$ and additional parameter count and quasipolynomial degrees, this costs quasipolynomial time. One degree-64 example has shortest words exposed by an unknown power mask even though their original residue matrices have full rank. [Modular tensor directions and native replay](MODULAR_TENSOR_DIRECTIONS.md) · [Polynomial and carry replay](../code/experiments/algebraic_chart_search.py)

## How much of the input must enter the formulas?

There is a restriction on finding the bit charts for the native family. Fix the dyadic degree $n$, $\zeta=\zeta_{2n}$, and a chart described **before the choice of the prime** by polynomials over $\mathbb Z[\zeta]$. Each output bit has a numerator and denominator with quasipolynomial degree and expanded coefficient log-height at every complex embedding. Allow polylogarithmically many parameters and polynomially many bits with ordinary signed-binary integer decoding into $n$ coefficients. The same argument allows quasipolynomially many bits when the decoding weights have quasipolynomial bit length. For each prime and root, specialize $\zeta\mapsto\omega$ in the formulas. The parameters can then be chosen with full knowledge of the prime, root and target word, anywhere in the algebraic closure.

**One such chart can produce a nonzero word satisfying the native congruence at only quasipolynomially many primes in $[2^{n/4},2^{n/4+1})$.** No energy assumption is needed here.

Run the prefix-basis algorithm (*) over $\mathbb Q(\zeta)$ with a fixed order of bit labels and columns. At each stage, if the selected columns are nonempty, choose one nonzero square minor of their full column rank. Its nonvanishing preserves the independence of every earlier subset of those columns. Each rejected column was dependent on some preceding selected columns. The corresponding larger minors vanish identically, so those rejections are also preserved upon reduction. Induction gives the same retained prefixes at every stage outside primes dividing the norms of the selected minors.

For a height estimate, let $h$ bound the logarithms of $2+$ the absolute values of the input coefficients at every embedding. For bit outputs each original product column contains at most $d$ factors, of degree at most $\Delta$. Its coefficient log-heights are bounded by $H'=O(d[h+1+\log\binom{k+\Delta}{k}])$ by multiplying coefficient $\ell_1$ norms. The selected columns are original products throughout, even when elimination uses scaled rows internally. A minor of size $t\le L_0$ thus has absolute norm of log size at most $nt(H'+\log(2+t))$ up to an absolute constant, by Hadamard's inequality. There are at most $d$ such minors.

The generic final list contains at most $L_0$ fixed integer words. Each nonzero word gives a nonzero $f\in\mathbb Z[\zeta]$, by rational linear independence of $1,\ldots,\zeta^{n-1}$. Its coefficient bit lengths bound $\log |N(f)|$ quasipolynomially. It passes the native congruence only at a prime dividing this norm. Thus all the exceptional minors and all the generic nonzero candidates together account for only quasipolynomially many primes. This counts even the extra words produced by the given basis rule. Since the list contains every represented word, the same restriction applies to exact search inside the chart, regardless of how that exact search is implemented.

There are $2^{n/4-o(n)}$ split primes in the benchmark interval. Covering a fixed positive fraction therefore requires at least $2^{n/4-o(n)}$ uniformly bounded templates, or $n/4-o(n)$ bits of choice among them. The explicit estimate gives a stronger range for bit charts: if $d$, $\Delta$, $h$ and the decoding weight bit lengths are polynomial in $n$, then $k=o(n/\log n)$ implies $L_0=2^{o(n)}$. Even a $2^{o(n)}$ dictionary of such templates covers only $2^{o(n)}$ primes. [Prime count on the native family](RAMIFIED_BLOCK_TRANSFER.md)

This conclusion concerns variation of the *formulas* with the prime. The algorithm permits coefficients computed directly from all the input bits. For example it can use different coefficients at every index after reading the prime. The count gives no runtime lower bound on constructing a genuinely input-dependent chart. Reading numerical residues to choose a pivot order can also change which extra candidates the basis procedure emits.

### Repeated cuts

Consider an adaptive search whose sole input-dependent observation before its first witness is whether one of these chart queries contains a nonzero eligible word. Fix the degree, the uniformly bounded templates and any random tape. Along the path on which every answer is negative, the next chart is determined. In quasipolynomially many steps this path inspects only quasipolynomially many charts. Outside their exceptional sets, every response really is negative, for every choice of root. Branches taken after a positive answer cannot increase the number of primes on which the *first* positive answer occurs. The same argument applies to the fixed-order basis-list tests with a witness-or-empty reply. Averaging over random tapes bounds mean success over the benchmark primes when the size and height bounds hold uniformly. A failed query that delivers new prime-dependent coefficients for the next cut is outside this argument.

**Application to the block algorithm.** At $m=\operatorname{polylog}(n)$ and $B=O(n)$, the block words lift to distinct elements $z(\eta)$ in the characteristic-zero subfield. Two distinct words have difference of squared coefficient norm at most $4B$, hence its absolute field norm is at most $(4B)^{m/2}<p$ for all sufficiently large benchmark primes. Thus the table values remain distinct after every specialization under consideration. Interpolate each signed coefficient bit of the block on the characteristic-zero table. These univariate polynomials have degrees less than the table size $M$. Clearing the product of the pairwise differences gives integral coefficients of quasipolynomial log-height at every embedding. Indeed there are $O(M^2)$ differences, each of absolute value at most $2\sqrt{mB}$, and the numerators in the Lagrange formula obey the same type of product bound. Their denominators stay nonzero under specialization. Composing these bit polynomials with the original label chart yields a bit chart of quasipolynomial degree and log-height. For the obstruction it suffices that this composition includes every genuine word in the table.

In particular, polylogarithmic tensor ranks together with polylogarithmically many optimized mask parameters still miss every nonzero bounded witness on almost all benchmark primes if the masks come from a quasipolynomial dictionary of such lifts. This covers simultaneous optimization of the mask and all tensor cores. The coefficients of a broadly covering mask must use the prime data in a way outside this dictionary bound.

For a small certificate in degree four, let a Boolean parameter $u$ choose the word $1+2u-X$. Write $F=1+2u-\zeta$. The characteristic-zero elimination identity is

$$
        (1-\zeta)(3-\zeta)=F(F+2-4u)+4u(u-1).
$$

The norm on the left is $164$. The only odd exceptional rational prime is $41$, and indeed $\omega=3\bmod41$ has order eight and $u=1$ gives a valid word there. This illustration uses a small degree outside the asymptotic benchmark interval.
