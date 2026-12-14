# Joint odd-modulus checks on physical binary switches

Let \(\epsilon_i\in\{-1,1\}\), \(w_i\in\mathbb Z\), \(s=\#\{i\}\), and \(D(\epsilon)=\sum_iw_i\epsilon_i\). For supplied native sign magnitudes \(b_i\) at positions \(j_i\), take \(w_i=\operatorname{center}_p(b_i\omega^{j_i})\). Try every \(T=jp\) with \(|T|\le W=\sum_i|w_i|\). There are at most \(s+1\) such targets. A success at \(D=T\) gives the actual native signs. This formulation can also use any affine integer switch score after subtracting the known constant.

Use a written tree of Boolean variable sets, called bags, with the running-intersection property: the bags containing each variable form a nonempty connected subtree. Its maximum bag size is \(b\). Initially each bag may have a table of allowed assignments. One can condition on a few integer statistics \(U\epsilon=u\). For integer matrix \(U\) an upper bound on the number of partial counter states is \(C=\prod_j(1+2\sum_i|U_{ji}|)\). All possible \(u\)'s can be tried within this bound. The simplest useful example is the signed Hamming count \(\sum_i\epsilon_i\). Supplied auxiliary primes, target residue labels and an ordering of useful modular cuts are unnecessary.

## What one tree contraction computes

Fix one current bag assignment \(a\) and the counter target \(u\). Let \(S_a\) be the entire set of raw scores \(D\) achievable under that pin and all current Boolean restrictions. For degree \(k\ge1\) compute

\[
          L_a=\operatorname{span}_{\mathbb Z}
          \{v_k(z):z\in S_a\},\qquad v_k(z)=(1,z,\ldots,z^k).
\]

For each separator assignment and partial counter value store an HNF basis of this lattice on the corresponding subtree. Assign each digit's score and counter increment to just one bag containing the digit. A permitted local value then initializes \(v_k(w)\) at its contributed score \(w\). Merge alternatives by taking the sum of their lattices. For independent subtrees at matched separator assignments, join their counter values and apply the integral bilinear map

\[
        J(x,y)_h=\sum_{j=0}^{h}{h\choose j}x_jy_{h-j}.
\]

The span of the \(J(x,y)\) on pairs of basis rows gives the exact joined lattice. This follows in both directions by \(J(v_k(z),v_k(z'))=v_k(z+z')\) and bilinearity. A fixed score increment is the same operation on a singleton. Running intersection ensures every compatible pair of child records really occurs together after fixing the shared bag assignment and the partial counters. Binarize joins at bags of high degree. Empty states carry the zero lattice.

Each HNF has rank at most \(k+1\). Every true partial score has absolute value at most \(W\), so the generators before compression have bit height \(O(1+k\log(2+W))\). HNF coordinate size is polynomial in this height and \(k\) by bounds on minors of the actual generator matrix. The intermediate pairwise joins of two HNFs also have polynomial bit size. Thus one contraction costs \(2^{O(b)}C^{O(1)}\operatorname{poly}(N,k,s,\log(2+W))\) bit operations for \(N\) bags, independent of the product of any auxiliary moduli.

## Discovering modular restrictions

Delete an assignment \(a\) whenever \(v_k(T)\notin L_a\). No true assignment with score \(T\) is removed. Recompute until a full pass deletes nothing. Scanning the whole menu per deletion costs at most \(1+N2^b\) passes, each with at most \(N2^b\) contractions. Reachable min and max scores can also be stored, allowing deletions when \(T\) lies outside their interval.

Every integral polynomial congruence of degree at most \(k\) satisfied by all scores in a bag fiber and violated by \(T\) yields a deletion, for every modulus simultaneously. In particular, for **any prime \(\ell\)**, if that fiber occupies at most \(k\) residues and excludes \(T\bmod\ell\), the vanishing polynomial \(\prod_{z\in S_a\bmod\ell}(Z-z)\) proves nonmembership after reduction. There is no cost in \(\ell\), and its prime divisors need never be identified. For \(k=1\) the test is exactly membership in the affine integer lattice \(z_0+\gcd\{z-z_0:z\in S_a\}\mathbb Z\) when the fiber is nonempty. It therefore detects every single-residue congruence, including composite and prime-power moduli. For larger \(k\) the distinct-residue guarantee uses a field; different residue classes modulo a prime power can have zero-divisor differences.

These tests compose on the **same physical signs**. Suppose a sequence of bag deletions would exclude all undesired assignments, each time using a qualifying polynomial congruence on the remaining physical fiber. Then the computed fixed point has already excluded all those assignments. Prove this inductively: a smaller fiber only shrinks its integral span. This permits arbitrary changes of prime, prime power and nonlinear bag statistics along the sequence. A fixed point certifies a specific limitation: at any surviving pin, every prime whose current image has at most \(k\) residues must still admit the target residue. A simultaneous exclusion that has no such one-bag congruence does not follow from this certificate.

There are two exact terminal prices. First compute the minimum and maximum raw scores on the live Boolean tree. If both equal \(T\), obtain a word by following attainable states. In particular this happens if for every surviving word the combined bag congruences force \(D=T\bmod M\) with \(M>2W\), even when no individual congruence suffices. Second, if the unpinned score lattice has rational rank at most \(k\), the live score set has at most \(k\) distinct integers by Vandermonde. Test \(v_k(T)\) against its rational span to decide presence exactly; one extra distinct Vandermonde row would be independent. Repeating on prefixes recovers a true word, since the number of attained scores can only decrease. One can also condition on all subsets of at most \(h\) initially pinned sites and their values at cost at most \((1+2s)^h\). Every successful candidate is checked at its original score and prime.

## Recovering an original word from two prime panels

Encode a bounded integral word injectively by a positional integer \(I\in[0,U]\). A proposed integer can be decoded and checked for original membership, nonzero value and the trial grade. Use disjoint panels of primes \(p\) and \(q\). A complete query gives rational nonnegative tables \(V_{pq}(a,b)\) for the two residues of this same address, with shared unary marginals. Every original cap word supplies point-mass tables. Write \(k_p,k_q\) for the respective support sizes. The bipartite support graph at \((p,q)\), with \(e_{pq}\) edges and \(c_{pq}\) connected components, has cycle dimension \(e_{pq}-k_p-k_q+c_{pq}\). Let \(b\) be the sum of these dimensions.

The list calculation uses only one polynomial in the address. For prime lists \(S_q\), put \(Q=\prod q\), \(W=\max(2,U)\). The lattice of degree-at-most-\(d\) integer polynomials vanishing on the lists modulo their respective primes has index at most \(\prod q^{|S_q|}\). Scale coefficient \(i\) by \(W^i\). LLL gives a nonzero polynomial whose absolute value on \([0,U]\) is at most

\[
 \sqrt{d+1}\,2^{d/4}W^{d/2}\left(\prod q^{|S_q|}\right)^{1/(d+1)} .
\]

If this bound is below \(Q\), every address meeting all lists is an integer root. Test the at most \(d\) roots. This is the scalar instance of the [coefficient-lattice list calculation](HERMITIAN_SCALAR_PROFILE_READOUT.md#list-recovery-of-a-field-ratio-below-majority). For a positive anchor \(I\bmod p=a\), use the neighboring \(q\)-symbols as lists. If all compatible roots fail verification, the valid inequality
\(\sum_q {\bf1}_{I\bmod p=a,\, I\bmod q\notin S_q}\ge {\bf1}_{I\bmod p=a}\)
strictly separates this query. The same test with unconditional first-panel lists gives a cut requiring at least one first-panel miss.

Here is a sufficient rank budget. Use \(m\) first primes and \(\ell\) second primes, with the largest log prime at most twice the smallest in each panel. Put \(B_0=\sum_q(k_q-1)\). The total excess \(E_{pa}=\sum_q(\deg_{pq}(a)-1)\), summed over all positive anchors, is at most \(mB_0+b\), by the cycle formula. Suppose
\[
 b\le C_0+mC_1+h\sum_p k_p
\]
for nonnegative budgets and integral \(h\). If some \(E_{pa}\le h\), its list product is at most \(Q^{1+2h/\ell}\). Otherwise subtraction gives \(\sum_p k_p\le m(B_0+C_1)+C_0\), bounding the unconditional list product by \((\prod p)^{2(B_0+C_1+C_0/m)}\). In each alternative, round the exponent up to a positive integer \(K\), take \(d=2K\), and provision the panel product above \((2K+1)2^K W^{2K}\). Choose the second panel first, then use \(B_0\le\sum_q(q-1)\) to size the first. Sieving comparable primes, writing all tables, reducing the coefficient lattices and verifying their integer roots cost polynomial time in the numerical budgets, \(\log W\) and the original verification cost.

The rank budget can include the dense original grade. On a genuine binary sign deck, decorate each cell with its mass-scaled singleton and pair moments. For each sign pair, a flow on the original grammar carries the two signs and one residue modulo \(pq\) to the specified endpoint. The true quadratic grade is linear in these moments and is bounded by \(g V_{pq}(a,b)\) in the cell. Glue common endpoint moments by summation. A cycle changing a positive mass \(V\) by \(\xi\) changes every local auxiliary \(z\) by \(\xi z/V\), preserving homogeneous cell constraints in both directions. Thus \(b\) is at most the restricted rank of the shared and other active linear conditions plus the available face dimension. In particular \(t\) shared quantities per endpoint cost at most \(t(\ell\sum_p k_p+m\sum_q k_q)\) in rank. All cell flows still count in the construction time. From a written rational completion one can freeze normalized cell data and shared summaries, then take a vertex of the resulting rational mass LP. A cut at this vertex separates the supplied query directly when it depends only on the fixed summaries.

Agreement of the untagged edge, running residue and final residue across all pair flows can still miss an original sign constraint. For example, take centered binary spins with pair moments given by the Gram of \(e_1,\ldots,e_5,u\), where \(u\) is a rational unit vector with positive entries summing to more than two. Each pair has a genuine binary law. Every joint signing satisfies \((2\sigma_6-\sum_{i=1}^5\sigma_i)^2\ge1\) by parity, while the specified pair moments give \(9-4\sum_i u_i<1\). On an ordered source with independent uniform residue blocks before, between and after the coupled signs, each tagged flow can use its own two-sign law and the common independent baseline elsewhere. A uniform intervening block makes the untagged running residue independent of the earlier coupled sign, and an unused uniform block masks the endpoint. The quadratic parity row detects exactly the disagreement that these shared flows can miss.

### Separating an originally supplied partial query

Let \(F(y)\) be the complete fiber over the supplied coordinates of a bounded rational outer LP. The following test can project a valid cut back to \(y\). For one anchor of mass \(u\), write \(V_q(b)\) for its joint entries, \(w_q=\lceil\log_2 q\rceil\), \(\tau=\lfloor\log_2 Q\rfloor\), and \(C_d=\frac12\lceil\log_2(d+1)\rceil+d/4+(d/2)\lceil\log_2 W\rceil\). For a choice of lists form the affine gain
\[
 \left(\tau-C_d-\sum_q w_q |S_q|/(d+1)\right)u
 -\sum_q w_q\left(u-\sum_{b\in S_q}V_q(b)\right).
\]
At a genuine point mass a positive gain makes the product of its *agreeing* primes exceed the polynomial bound above. Thus a failed root list gives a globally valid upper bound of zero on its gain.

Minimize the maximum gain over \(F(y)\) for the written anchors and degree menu. At each query the maximizing list includes precisely the symbols with \(V_q(b)>u/(d+1)\), with ties omitted. The sum of the positive parts gives a polynomial-size LP. A positive optimum supplies a dual mixture with positive gain throughout the fiber. Thresholding its symbol weights at a common level per anchor and degree yields at most one more list than the number of entries for that choice. Verify the roots of these lists. If all fail, add their valid mixed inequality and use a Farkas certificate to separate \(y\). A nonpositive optimum returns a completion passing every tested upper bound.

One can also normalize one positive-attainable anchor to mass one by homogenizing the bounded fiber. A positive normalized margin makes the failed mixed inequality force that anchor to zero throughout the surviving fiber. At most one such deletion per anchor is needed. Recompute each local LP from the initial formulation and the deleted-anchor equations to bound the bit cost. Only the globally valid mixed inequalities enter the final projection. Even a genuine uniform law on a long interval can have all conditional symbol probabilities at most \(1/(d+1)\) for sufficiently large primes, so empty lists maximize the gain. Conditional sign moments offer a separate direct test of the physical grade. [Rounding from conditional separators](AFFINE_READING_PREPARATION.md#decoding-an-original-sign-word-from-conditional-moments)

## Primitive residues on every switch

Here is an integer-score family illustrating why separate small moduli can help when every switch is primitive at every selected prime. It is an arithmetic example for the contraction; it does not assert a native minimum has these weights.

Choose \(s\) distinct odd primes \(q_i>8s\), put \(M=\prod_iq_i\), and let \(w_i=1+c_iM/q_i\). Choose \(c_i\in\{1,2\}\) so \(q_i\nmid w_i\). Every \(w_i\) is a unit modulo all \(q_j\) and \(2W<M\). Use singleton bags on a path and one counter \(u=\sum_i\epsilon_i\). On pinning \(\epsilon_i=a\),

\[
                        D\equiv u+c_i(M/q_i)a\pmod{q_i}.
\]

The degree-one test therefore imposes every one of the \(s\) congruences with polynomial work and no prime input. For each surviving word CRT gives \(D=T\bmod M\), whence equality. Empty targets are also decided. This works when the written weights have polynomial bit height, even though the subgroup generated by **every single switch** modulo \(M\) has order \(M\).

For the full native problem the sufficient conditions concern a priced bag tree, manageable partial statistics, and either enough modular deletions or a small terminal score set. The procedure both tests these conditions and recovers words when they hold. The [odd-pivot sign cubes](research-audits/dyadic-single-row/JOINT_COORDINATE_GRAPH_CUT.md#an-odd-pivot-gives-a-sign-representation-of-every-first) cover every first. A guarantee of affordable bag trees with sufficient deletions or small terminal score sets on those cubes remains open.

### Singleton-bag replay

Run `python3 experiments/boolean_crt_bag_readout.py` with `python-flint`. The replay implements singleton bags and a fixed positive-sign count. At $(n,p,\omega)=(8,881,767)$ it enumerates 12,369 physical words through energy seven, finds sixteen minima, and verifies the two signings on the supplied seven sites. For every pin at degrees one, two and three, it checks the integral basis from the dynamic program against direct enumeration. Respectively eight, eight and four $(\mathrm{carry},\mathrm{positive\ count})$ combinations survive. The two combinations containing a true signing each still retain 35 signings at every tested degree. On the synthetic 64-site input it uses the exact degree-one gcd formula, tries all 65 positive counts and recovers all signs at the sole surviving count, 27. The prime product in that fixture has 608 bits. The general bag-tree contraction and the bounds for growing $n$ are proved above and below; the replay tests these two singleton examples. [Exact replay](../code/experiments/boolean_crt_bag_readout.py)

## Which primes can give small images before the first deletion?

Suppose the only global statistic initially fixed is the Hamming count. At a bag pin let \(s'\) bits remain and let \(h\) of those bits be positive. For an odd prime \(\ell\), let \(m_\ell\) be the largest multiplicity of any raw weight modulo \(\ell\) among the free bits. The number of attained raw residues is at least

\[
           \min\{\ell,1+\min(h,s'-h,s'-m_\ell)\}.
\]

To see this, the maximum number of disjoint pairs of unequal residues is \(\min(\lfloor s'/2\rfloor,s'-m_\ell)\). When one type is a strict majority, pair every outsider with that type. Otherwise sort the types consecutively and pair the first \(\lfloor s'/2\rfloor\) positions with positions \(\lceil s'/2\rceil\) later. Use \(t=\min(h,s'-h,s'-m_\ell)\) of the pairs, put one positive switch in each, and assign the remaining positives once. Toggling a pair has nonzero difference since \(\ell\) is odd. Each successive addition of a two-point set increases a proper attainable set by at least one: a proper nonempty subset of the prime cycle cannot be invariant under a nonzero translation. This proves the bound.

Consequently if \(h,s'-h\ge k\) and \(\ell>k\), an initial fiber occupying at most \(k\) residues requires all but \(k-1\) of its free weights to coincide modulo \(\ell\). For a bag of size at most \(b\) there are at most \(u=b+k-1\) exceptions in the full list.

This gives a limit on the product of distinct such primes on the dense native inputs. Let \(n\) grow through powers of two, take \(2^{n/4}\le p<2^{n/4+1}\), and use the centered \(w_i\equiv b_i\omega^{j_i}\bmod p\) from distinct sites and positive polynomially bounded magnitudes. Assume \(s\ge c n\) for a constant \(c>0\) and \(u=\operatorname{polylog} n\). At each odd prime in a squarefree panel, suppose some one residue has at most \(u\) exceptional weights. Write \(M\) for the product of that panel. For almost every split \(p\) in the interval, such a panel cannot reach \(p/H\) for any prescribed quasipolynomial \(H=H(n)\), even when the primes and exceptions are selected after seeing the input.

In fact the total incident weight of exceptions, giving prime \(\ell\) weight \(\log\ell\), is at most \(u\log M\). Select three distinct positions of total incident weight at most \(3u\log M/s\) by averaging. A common divisor \(J\ge M^{1-3u/s}\) divides the two raw differences \(w_i-w_j,w_k-w_j\) there. Coincident raw values already give a two-site native equation. Otherwise dividing by \(J\) shows that their ratio has numerator and denominator of absolute value at most \(pM^{-1+3u/s}\). For \(M\ge p/H\) this is at most \(Hp^{3u/s}\), of quasipolynomial size. Clearing the ratio gives an original congruence with integer coefficients on three distinct power-basis positions, nonzero in the cyclotomic field since those positions are linearly independent. There are quasipolynomially many such trinomials after allowing all positions, magnitudes and bounded coefficients. Each nonzero field norm has only quasipolynomially many prime divisors of size at least \(2^{n/4}\). The same argument covers the two-site case. Compare with the \(\gg 2^{n/4}/n^2\) split primes in the interval. [Native prime count](RAMIFIED_BLOCK_TRANSFER.md)

This restriction concerns squarefree panels built from the initial balanced Hamming fibers. The tree procedure also tests later fibers subject to previous Boolean deletions, composite polynomial congruences, and different written statistics. The argument above makes no assertion about their final coverage.

There is a more general obstruction for the initial **linear** local fits. Allow \(r=\operatorname{polylog}n\) arbitrary integer counter rows \(U\), chosen from the input, with entries of quasipolynomial magnitude. Allow \(w_i=\operatorname{center}_p(g d_i\omega^{j_i})\) with an arbitrary nonzero \(g\bmod p\) and multiply each weight by a separate chosen sign. Assume for every prime \(\ell\mid M\) there exists \(\beta_\ell\in\mathbb F_\ell^r\) such that \(w_i=\beta_\ell^T U_i\bmod\ell\) at all but \(u\) positions. Here \(U_i\) is column \(i\), \(M\) is squarefree, and the magnitudes \(d_i\) are polynomially bounded. Fix \(\delta>0\). If \(2(r+2)u/s\le1-\delta\), almost every split prime in the stated interval excludes \(M\ge p/H\) for any prescribed quasipolynomial \(H\), uniformly over all those choices. Assume \(s\ge r+2\).

Select \(r+2\) distinct positions with total incident log-weight at most \((r+2)u\log M/s\). The common good-prime product there is \(J\ge M^{1-(r+2)u/s}\). The selected counter matrix has rational kernel dimension at least two. Its minors give two independent integral kernel vectors \(z,z'\) of quasipolynomial height: take a maximal nonsingular minor and two different free variables and use Cramer's rule, including rank zero. Both \(z\cdot w\) and \(z'\cdot w\) on these positions are divisible by \(J\). If one vanishes as an integer it already gives a native relation. Otherwise put \(a=(z\cdot w)/J,\ b=(z'\cdot w)/J\). Then \(bz-az'\ne0\) annihilates the raw weights over the integers. Their height satisfies

\[
           |a|,|b|\le \exp(\operatorname{polylog} n)\,p^{(r+2)u/s}
                 \qquad (M\ge p/H).
\]

After reducing at \(p\), the common multiplier \(g\) cancels. The resulting relation on distinct physical power-basis sites is nonzero in the number field. Across the whole prime interval the positions, signs, magnitudes and selected counter submatrices have quasipolynomially many possibilities: even the latter use only \(r(r+2)\) bounded entries. Fix a deterministic choice of the two kernel vectors for each such matrix. Only the two integer coefficients \(a,b\) can require a larger catalogue, of cardinality at most \(2^{(1-\delta)n/4+o(n)}\). The logarithm of each nonzero norm is polynomial in \(n\) plus the allowed coefficient bit sizes, so the number of its possible hard prime divisors is quasipolynomial. The same norm count proves the assertion. It concerns whole coefficient rows fitted outside fixed exception sets. A modular constraint discovered only on a filtered Boolean fiber need not have such a fit.

## How many singleton congruences can force signs successively?

A stronger estimate for small exception sets uses more physical positions. For each fixed $C_0$, there is a constant $C_1$ such that the following holds for almost every split prime in the stated interval. Put $t=\lceil\sqrt{n/\log(2n)}\rceil$. On **any** $t$ distinct sites of magnitudes $1\le d_i\le n^{C_0}$, the centered native weights, with any shared nonzero multiplier and arbitrary individual signs, cannot all be congruent modulo an integer

$$
                         D>\exp(C_1\sqrt{n\log(2n)}).
$$

The modulus may be composite and the sites and multiplier may depend on $p$. Write $P_0=2^{n/4}$. If $D$ is above the proposed bound $D_0$, take $t-1$ independent integer digits in $[0,H)$ and sum their multiples of $(w_i-w_t)/D$. There are fewer than $1+4tH P_0/D_0$ possible integer sums. Choose $H=2+\lceil(8tP_0/D_0)^{1/(t-2)}\rceil$ for sufficiently large $n$. Non-injectivity supplies a nonzero integral relation on the original $t$ weights, with first $t-1$ coefficients bounded by $H$ and last coefficient fixed as minus their sum. Reducing at the original prime gives a relation on the selected power-basis positions. Its field norm is nonzero, and the multiplier cancels. The logarithm of the number of possible relations in the whole input interval is at most

$$
  \log P_0-\log D_0+O_{C_0}\!\left(t\log(2n)+\frac{\log P_0}{t-2}\right).
$$

Indeed one pays $(2H+1)^{t-1}$ coefficient choices times at most $(2n^{C_0+1})^t$ site, magnitude and sign choices. Each norm has polynomially many potential prime divisors in the interval. Choosing $C_1$ sufficiently large makes the resulting exceptional fraction exponentially small in $\sqrt{n\log n}$.

This controls a particular adaptive algorithm at the true target, including its later restrictions. Fix one raw centered gauge for the chase, one integer target for the positive-subset sum, and one Hamming count. Restrict the remaining physical switches only by fixing individual signs. When $R$ is the remaining set and its prescribed positive count is between $1$ and $|R|-1$, the exact integer affine lattice of its attained sums has step

$$
                           D_R=\gcd_{i,j\in R}|w_i-w_j|.
$$

Every sum difference belongs to that subgroup, and every $w_i-w_j$ is an attained difference by interchanging just $i,j$. On the same typical inputs the $w_i$ are distinct, since equality alone gives a two-site norm relation of polynomial height. If both signs have at least two representatives on $R$, deleting one candidate value of a site $i$ by a degree-one congruence forces $D_{R\setminus\{i\}}>D_R$. In fact both pinned subsets still have an interior prescribed count on the free sites. Their offsets agree modulo $D_R$ by a single interchange, and the attainable branch contains the target. If both steps were equal, the other branch would admit the target in its affine lattice as well. The steps are positive and divide each succeeding step. Each such forced pin therefore at least doubles this gcd, regardless of the order of sites or of the chosen primes or prime powers.

Consequently a chase from a true balanced Hamming arm forces only $O(\sqrt{n\log n})$ such signs as long as it proceeds exclusively by these singleton congruences. The estimate holds down to $t$ remaining sites; the final fewer than $t$ sites add at most $t$ further steps. If either sign count first drops to one, that residual has a direct linear scan. Initial arms with few minority sites can therefore still finish. Several changing gauges, higher moments, multibit deletions or energy inequalities can lead to further restrictions, for which the gcd need not double. The statement identifies where extra information must enter a long chase with many true signs of each orientation.

For a menu of $G$ centered gauges the same argument gives $O(G\sqrt{n\log n}+t)$ such forced pins while both sign counts stay interior. Maintain the gcd separately for each gauge. Every pin makes all remaining gcds divisible by their previous values, and the gauge which rejected the wrong sign must at least double its own gcd. The bound on each final gcd holds uniformly in the multiplier. Thus an adaptive sequence may choose the gauges and the primes after each successful step; the bound uses just the number of distinct gauges used. The same proof allows any compatible true integer-carry arm in each tested gauge.

## A bound for every prime on a supplied first-shell sign cube

Let $s\ge c n$, $\log p=O(n)$, and suppose the given magnitudes belong to an actual minimum. Fix any centered gauge and optional individual sign reversals. Let $U$ be one written $r$-row integer feature matrix with $r$ and $\log(2+\max|U_{ij}|)$ polylogarithmic. At each of several coprime prime powers $q$, suppose $w_i\equiv\beta_q^T U_i\pmod q$ at all but $u$ sites. The powers, supports and coefficients can be selected after seeing the weights. For $u=o(\log n)$ and $M=\prod q$, one has

$$
 \log_2 M\le \log_2 p-s+
 O\!\left(\frac{u n}{\log(2n)}+r\log(2+s\max |U_{ij}|)+\log(2n)\right).
$$

This uses just first-shell separation and holds for every native prime in the stated range. On a set of $t$ sites which satisfy all the fits for a product $J$, group the $2^t$ Boolean subsets by their exact sum of feature columns. There are at most $C_t=(1+2t\max |U_{ij}|)^r$ groups (use $C_t=1$ without features). All raw sums in one group agree modulo $J$, by CRT. Their interval has length at most $tp$, and their multiplicity at a single raw integer is at most two: a collision of distinct subset sums modulo $p$ gives a native word on their symmetric difference, which by shortestness must use all sites. Thus

$$
                         2^t\le2 C_t(1+tp/J).
$$

First take $t=\lfloor s/(2\max(1,u))\rfloor$. Log-weight averaging of the exceptional incidences gives $t$ sites whose common good-power product is $J\ge\sqrt M$. Here $t\gg\log C_t$, so $J\le4t p C_t 2^{-t}$ and $\log M=O(n)$. The number of distinct prime bases in $M$ is $O(n/\log(2n))$, since the product of $m$ distinct primes is at least $m!$. Remove all their exceptional sites. At least $s-O(un/\log(2n))$ sites now satisfy the fits simultaneously at $J=M$. Applying the same spacing inequality on those sites proves the claimed bound. A separate coefficient matrix for each prime would require a bound on their combined feature values. Later nonlinear Boolean restrictions can also change the spacing count.

There is a constructive converse for **arbitrary affordable proposed magnitudes**. Suppose some $s\ge cn$ distinct sites with positive magnitudes $d_i$ satisfy $\sum d_i^2\le B$, for $B=\operatorname{poly}(n)$. Keep the same growth conditions on the feature matrix and exceptions. If some centered scalar gauge has such a panel with $M\ge p/Q$ and $Q$ quasipolynomial, a nonzero original native word exists through $B$ on at most

$$
   t=O\big(1+\log Q+r\log(2+s\max|U_{ij}|)+\log(2n)\big)
$$

sites, even when none of the proposed signs solves the native equation. To prove it, take the implicit constant large enough that $2^t>C_t(1+tp/(p/Q))$. If $M\le p^2$, deleting exceptions across all prime bases leaves $s-o(n)$ sites as above, so pick $t$ of them. If $M>p^2$, take $t$ sites with common good product $J\ge M^{1-tu/s}>p$, which works for all sufficiently large $n$. In both cases more Boolean subsets exist than feasible pairs of feature values and raw sums. Subtract two distinct equal-sum subsets. Their actual native difference has entries $0,\pm d_i$ on these $t$ sites, hence squared energy at most $B$. Enumerating signed words of support at most $t$ through $B$ recovers a witness in $(n(1+\sqrt B))^{O(t)}$ time. The fitted rows, prime panel, scalar and even the proposed magnitude template are unnecessary for this search. Thus this degree-one fitting regime can force a genuine target, and every target it forces by this argument is already visible to sparse physical enumeration.

For ordinary integer affine targets, logarithmic exception sets do support separate primitive constraints even at linear raw bit height. Partition $s$ bits into $m$ bags of size $u=\lceil\log_2 s\rceil$ (the last bag may be shorter). Pick $m$ distinct odd primes in $[K,2K]$ for $K=\lceil 16m(u+1)2^u\rceil$, possible for all sufficiently large $s$. With $M=\prod_j q_j$, assign site $d=0,\ldots,u_j-1$ in bag $j$ the weight $1+c_j 2^d M/q_j$. Choose $1\le c_j\le u+1$ to avoid divisibility of any weight by $q_j$; at most $u$ choices are forbidden. Every weight is a unit at all the chosen primes, $2\sum |w_i|<M$, and $\log M=\Theta(s)$. Write the switches as bits in $\{0,1\}$, or equivalently transform their signs and the target by $\epsilon=2b-1$. At a fixed total Hamming count, pin one entire bag. Its sum modulo $q_j$ determines all its bits since $2^{u_j}<q_j$ and the contribution of every other bit is one per positive bit. Thus degree-one bag congruences alone pick the correct inserted digit in every bag or identify an empty arm. The input tree with these disjoint bags has polynomially many patterns, and the prime-free HNF contraction finds the unique word, if any, at each fixed count. This example has no claimed cyclotomic realization.
