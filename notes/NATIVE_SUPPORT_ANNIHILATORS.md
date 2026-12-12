# Certified support cuts at a split prime

Let $n$ be a power of two, $p$ an odd prime and $\omega\bmod p$ of order $2n$. A nonzero integer word is native if $\sum_{i=0}^{n-1}x_i\omega^i=0\bmod p$. Its energy is $q(x)=\sum_i x_i^2$. A completed support search either returns a native word below the incumbent or rules out every such word supported on specified sites. When the magnitudes are supplied, the prime condition gives additional equations for the signs.

## Searching without supplied sites or magnitudes

For a candidate support $S$ of size $s$, put $b=(\omega^i)_{i\in S}\bmod p$ and form the integral lattice

$$
\Lambda_S=\{z\in\mathbb Z^s:z\bmod p=g b,\quad g\in\mathbb F_p\}.
$$

Normalize $b$ by its first coordinate modulo $p$. Its lift with first entry one, together with $p e_2,\ldots,p e_s$, is a basis. For every native $x$ supported in $S$, the dot product $z\cdot x$ is a multiple of $p$. By Cauchy–Schwarz every row satisfying

$$
 B\|z\|_2^2<p^2
$$

annihilates every such word of energy at most $B$. Reduce the basis by LLL and keep rows passing this strict integer test. If their rational kernel has dimension $h$, row reduction expresses all pivot coordinates in terms of $h$ free physical coordinates. Enumerate the free integers within the energy budget, solve for the pivots, and check integrality, positive energy within budget, and the original residue. The tree has at most $(h+1)(2\lfloor\sqrt B\rfloor+1)^h$ nodes with polynomial bit work per node. At $h=0$ there is no eligible word.

The input-only replay takes the supports of reduced rows from two bases, one of the native lattice and one of $\{(x,t):t=\sum_i x_i\omega^i\bmod p\}$. It tries individual supports and pairwise unions, identifying cyclic rotations. For an incumbent of energy $A$, use $B=A-1$. When $p<2^n$, two of the $2^n$ binary words have equal syndrome, so $\mu\le n$ and one may cap $B$ at $n$ for shortest-vector search. There are $O(n^2)$ candidate charts. When $B\le n$ and the priced dimensions are $O(\log n)$ the chart prices together cost $n^{O(\log n)}$ times polynomial input-bit work. An exhaustively empty chart excludes all its subsets and their rotations because a signed negacyclic shift preserves energy and native membership. A chart skipped at a dimension cap contributes no exclusion. To obtain a global lower bound, the completed exclusions must cover every eligible support. The cost of verifying coverage counts.

At $(64,67073,1266)$, the lowest native anchor had energy five. Pricing 598 charts took 1,392 tree nodes and returned energy four on a nine-site union with one free coordinate. Direct addition of native basis rows 37 and 55 (zero-based) also reaches four. To certify minimality by support cuts, the replay priced 14 charts at $B=3$. Their rotations cover all 651 cyclic classes of three-site subsets and hence every word of energy at most three. Coverage scored 925,250 triple incidences and the 14 prices took 68 tree nodes. Run the support search with the coverage-audit option. At $(128,4294968833,3579871529)$ the default cap $h\le7$ priced 1,480 of 32,952 charts and found no improvement on nine. The independent native minimum is six. [Support search and coverage](../code/experiments/native_support_descent.py) · [Independent native minima](NATIVE_TARGET_SELECTION.md)

## Repricing a support of large residual dimension

One can retain the entire integral residual lattice and search it with a separately charged budget. Let \(R\) be a square row basis of \(\Lambda_S\) obtained by unimodular reduction. Its scaled reciprocal basis \(N=pR^{-\mathsf T}\) is integral and generates precisely the native lattice on these sites. Indeed \(R N^{\mathsf T}=pI\), and the integral solutions of \(R x\in p\mathbb Z^s\) are the native words. Each zero equation supplied by a row of \(R\) removes its paired row of \(N\). The complementary rows form a basis of the full lattice satisfying those exact equations. Reduce this basis, test its rows through the original energy cap, and optionally run exact sphere enumeration with a node limit. An exhausted search tree can certify emptiness. Reaching the node budget leaves the chart undecided.

Relative rotations matter. Try supports \(S_1\cup (j+S_2)\) for input-basis supports \(S_1,S_2\) and shifts \(j\) modulo \(n\). There are \(O(n^3)\) choices even if one tries them all. With a quasipolynomial cap per chart, the complete menu has quasipolynomial total cost. Pricing the reduced rows costs polynomial time. Whether one of these charts yields a shortest vector at the allowed cost is a separate question.

For the degree-128 input above, a seeded order tested the full chart and 64 pairs of relatively rotated supports. Trial four improved nine to eight. Trial 28 gave the word \(X^5+X^9+X^{23}+X^{24}+X^{88}+X^{101}\), of squared length six. The latter chart came from a syndrome-embedding row and a native row rotated by 83 sites. All 33 residual dimensions survived there. The successful word was a reduced basis row. Across all 65 charts, the search tested 2,061 reduced rows and visited 175,360 sphere nodes. The sphere search hit its budget on 27 charts, completed on 38 and supplied no further word. A separate exhaustive check after the trials ruled out energies one through five, using 65,537 left unit records, 2,796,544 right unit records and 65,280 doubled-digit tests. The prior known minimum was six. The search received only \(n,p,\omega\) as mathematical data and ran its full trial budget. The 64-trial budget was chosen after observing the exploratory success at trial 28. A distributional success bound remains open. [Exact degree-128 replay](../code/experiments/native_support_sphere.py)

## Recovering signs from supplied magnitudes

For supplied distinct sites and positive magnitudes $d_i$ nonzero modulo $p$, replace $b_i$ by $d_i\omega^i\bmod p$. The unknown signs $\epsilon_i\in\{-1,1\}$ obey $z\cdot\epsilon=0\bmod p$ for every scale-lattice row. Rows with $\|z\|_1<p$ give homogeneous rational equations. Rank $s-1$ determines a single rational line. Its primitive vector must have all entries of absolute value one and pass the prime check.

At smaller rank orient $\epsilon_1=1$. For each reduced row and each fallback row $p e_i$, the integer carry $k=z\cdot\epsilon/p$ satisfies

$$
 z_1-\sum_{i>1}|z_i|\ \le pk\le\
 z_1+\sum_{i>1}|z_i|,\qquad k\equiv\sum_i z_i\pmod 2 .
$$

An empty list certifies infeasibility. Sort rows by list size and retain each row increasing rational rank until a basis is obtained. The linear-matroid greedy theorem, with weights equal to the logarithms of the list sizes, minimizes their product over this row pool. For the resulting matrix $M$, enumerate the listed right-hand sides, solve $M\epsilon=pk$ and verify the signs and original congruence. If the product is $D$, the complete search costs $D\operatorname{poly}(s,\log p,\log(1+\max d_i),n)$ for nonempty lists. The coordinate fallback gives $D\le2^{s-1}$. The replay reports budget exhaustion when untested tuples remain.

After sign recovery the target $p\epsilon/s$ and the lattice point $p\epsilon_1e_1$ have signed dot product $p$ with $\epsilon$. Use exact nearest-plane rounding on their difference in the height-zero lattice. One may use $s-1$ independent short rows there or compute the full lattice by taking the integral kernel of the height map on the scale-lattice basis. Add the lattice correction to $p\epsilon_1e_1$, obtaining $z\equiv g b\bmod p$. If $0<\epsilon_i z_i<p/2$ for every $i$, all coordinates are centered and $\sum_i|z_i|=p$. At $n=4,p=17,\omega=2$ the true minimum is five. A nonzero signed binary word evaluates to a nonzero integer of magnitude below 17, and a lone doubled digit is nonnative. Thus every minimum uses a double and a unit, as in $2-X$. Their signed residues are opposite and every nonzero scale gives absolute sum $2r$ for $1\le r\le8$.

The supplied minimum profiles at degrees 64 and 128 recovered scales 49,652 and 3,604,476,350. At $(8,881,767)$ seven supplied unit magnitudes gave five strict short rows. The oriented carry basis had one tuple and recovered energy seven with scale 209. Each minimum was separately checked by the native orbit join. A selected degree-64 profile with 24 sites and a 422-bit prime gave 23 short rows and energy 9,239. Its support contains no opposite pair. This prime was found by testing norms of trial words for primality. The selector receives only sites, magnitudes, prime, degree and root. The recovered word has absolute field norm $p$, so it generates the native ideal. Every embedding has magnitude at least $96-23=73$. A multiple by any integral factor of energy at least two has energy at least $2\cdot73^2>9239$ by Parseval. [Sign, carry and scale replay](../code/experiments/supported_sign_scale.py)

## Quadratic equations on the sign kernel

Write every remaining sign vector as $\epsilon=Ua$ in a rational kernel and let $u_i^T$ be row $i$ of $U$. For a true word, the symmetric matrix $T=aa^T$ satisfies the linear measurements $u_i^T T u_i=1$. Solve these equations over the rational symmetric matrices. If $u_i^T T u_j$ is constant on their affine solution set, that constant must be $+1$ or $-1$. Any other constant proves infeasibility. A forced sign $c$ gives the linear equation $\epsilon_i=c\epsilon_j$. Insert every new such equation and repeat while the kernel dimension falls. All measurements and rank tests use rational arithmetic. A row whose allowed carries all have one absolute value $k_0$ also gives the linear measurement $(U^T z)^T T(U^T z)=(p k_0)^2$.

Alternatively, fix an anchor sign $\epsilon_i=1$ and project the affine matrix solutions to the vector $(u_i^T T u_j)_j$. If this affine image has dimension $d$, choose $d$ coordinate projections distinguishing its points and try their $2^d$ sign assignments. Recover the other coordinates by linear algebra and verify the physical word. This bounds a complete search on that image. The replay implements repeated forced-pair tests.

For $(32,40420481,29568286)$ the replay uses a supplied eight-site unit profile, rotated from a known minimum to compare linear and quadratic ranks. Scales $1,\ldots,26$ produce eight homogeneous rows with kernel dimension three, using both the strict one-norm test and the even-parity test below $2p$. The square measurements have rank six on six symmetric variables. Two pair relations already follow linearly and 26 new ones reduce the kernel to dimension one. All 28 products are verified, and the reconstructed word has independently checked minimum energy eight. A worst-case bound for the combined target search remains open. [Quadratic sign recovery](../code/experiments/sign_product_closure.py)

## A rank bound on the magnitude-free cut

Even a complete search for Euclidean zero rows leaves many degrees of freedom on the dense prime family. Write \(s=|T|\), let \(D_T=\mathbb Z^s+\mathbb Z(\omega^i)_{i\in T}/p\), and take \(d>0\) independent rows \(v_j=z_j/p\in D_T\) with \(B\|v_j\|_2^2<1\). In each \(d\)-row minor of the integer matrix of the \(z_j\), all rows modulo \(p\) belong to one line. Subtract multiples of a nonzero row modulo \(p\) from the others. This shows that every minor is divisible by \(p^{d-1}\), including when every row of the minor vanishes modulo \(p\). At least one normalized minor has absolute value at least \(1/p\). The Euclidean covolume of the normalized rows is therefore at least \(1/p\) and is strictly less than \(B^{-d/2}\) by Hadamard’s inequality. For \(B>1\) this gives
\[
                         d<2\log p/\log B .
\]

The same determinant controls a search that takes the Cartesian product of the separate Cauchy–Schwarz carry lists. For any \(d\) independent normalized rows, the number of integer values allowed by the symmetric bound on row \(j\) is \(1+2\lfloor\sqrt B\,\|v_j\|_2\rfloor\ge\sqrt B\,\|v_j\|_2\). Multiplying and using the minor bound gives at least \(B^{d/2}/p\) tuples before compatibility is checked. This inequality concerns the unconditioned row-by-row lists for words of unknown magnitudes. Joint energy constraints or arithmetic restrictions on the tuples can reduce their count.

There is a stronger estimate for nearly full supports. Lift these rows to the full dual \(D=\mathbb Z^n+\mathbb Z(1,\omega,\ldots,\omega^{n-1})/p\) and adjoin the \(r=n-s\) omitted coordinate unit vectors. Projection off the unit axes shows that the new rank-\((d+r)\) covolume equals the former rank-\(d\) covolume. The full dual is semistable of normalized determinant \(p^{-1/n}\) by irreducibility of negacyclic rotation. Thus \(p^{-(d+r)/n}\le\operatorname{covol}(v_1,\ldots,v_d)<B^{-d/2}\), giving
\[
        d\big(\tfrac12\log B-(\log p)/n\big)<r(\log p)/n .
\]
[Dual semistability](AFFINE_PHASE_BRIDGE.md)

For almost all native test primes \(p\asymp2^{n/4}\), every minimum has support greater than \(n/128\), hence squared energy \(\mu>n/128\). On any support containing one of these vectors, the first inequality admits only \(O(n/\log n)\) independent Euclidean zero equations at cap \(\mu\). The residual dimension is therefore \(\Omega(n)\), even for input-dependent supports. Changing the menu of supports cannot yield uniform coverage with a logarithmic dimension cap on this particular operation. Pricing nonzero carries and solving the residual lattice at large dimension remain distinct possibilities. [Minimum-support count](FOURIER_SHELL_SELECTION.md)
