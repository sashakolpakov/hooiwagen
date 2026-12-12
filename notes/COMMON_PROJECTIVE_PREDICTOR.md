# Searching an unknown common modular predictor

Let $K=\mathbb Q(\zeta_{2n})$ have dyadic degree $n\ge4$, $R=\mathbb Z[\zeta_{2n}]$, and $\sigma(\zeta)=\zeta^5$. The cyclic group $G=\langle\sigma\rangle$ fixes $\mathbb Q(i)$ and has order $N=n/2$. Use coefficient squared norm $q$ and the native lattice $I=\{x\in R:x(\omega)=0\bmod p\}$ at a completely split prime $p$. The primitive roots form two regular $G$-orbits.

Take $a\ge1$ integral pairs $(A_j,B_j)$ of squared norms at most $H_0$. A target $0\ne f\in I$ has $q(f)\le B$. Suppose one unknown $c\in\mathbb F_p^a$ gives a nonzero predictor
$$
              \left(\sum_j c_j A_j(\rho),\sum_j c_j B_j(\rho)\right)
$$
whose line contains $(f(\rho),(\sigma f)(\rho))$ at an unknown fraction $\alpha>0$ of the roots. No independence of the supplied pairs is required.

**Recovery theorem.** Put $M=\max(2,2n\sqrt{H_0B})$ and $L_a=\lfloor n\log_p(a!M^a)\rfloor$. Assume $N(\alpha/2)^a>L_a$. Let $e_*$ be the largest power of two at most $\min\{n,2(6/\alpha)^{a-1}\}$. At polynomial numerical $H_0,B$ and $ae_*\le n^{O(1)}$, the search retains every qualifying word among verified original outputs in $n^{O(1+ae_*)}\operatorname{poly}(S_{\rm in})$ time. On the native scale $p\ge2^{n/4}$ this is quasipolynomial for constant density and $a=O(\log\log n)$, or for fixed $a$ and density $1/\operatorname{polylog}n$. It is polynomial when both $a$ and the positive density are fixed. Bounded exceptional degrees in these asymptotic regimes can be solved directly. The least verified energy is global whenever a global minimum qualifies. Producing pairs that give sufficient agreement remains open.

## The algebraic consequence of modular agreement

For the proof fix the unknown $f,c$ and a matching set $T$ on an orbit on which the density is at least $\alpha$. Write $A=(A_j)$, $B'=(B_j)$ and $W=(A_j\sigma f-B_jf)$. Every entry of every shifted $W$ is bounded by $M$ at every embedding. Each nonzero square minor of size $r\le a$ of such integral rows has absolute norm at most $(a!M^a)^n$ and hence vanishes at at most $L_a$ split primes. If $W=0$, any nonzero pair column already gives an exact first-order equation for $f$.

Otherwise start with the $K$-span $V$ of $W$. At each stage its independent generating rows are $\delta W$ for $\delta$ in a set $J$. On the common good sites $U=\bigcap_{\delta\in J}\delta^{-1}T$ all these rows annihilate $c$. Write $u=|U|$. The mean of $|U\cap\gamma^{-1}T|$ over $\gamma\in G$ is at least $\alpha u$. The shifts with overlap at least $\alpha u/2$ therefore have proportion at least $\alpha/(2-\alpha)\ge\alpha/2$. If any of these shifts puts $\gamma W$ outside $V$, adjoin it and retain the overlapping sites. At rank $r$ at least $2N(\alpha/2)^r$ sites survive. Reaching rank $a$ would give a nonzero determinant vanishing on all of them.

At a stopping rank $r\le a-1$, the set $S$ of shifts with overlap at least $\alpha u/2$ has density $\beta\ge\alpha/2$ and lies entirely in $\{\gamma:\gamma W\in V\}$. For each $\gamma\in S$, **at least one of $\gamma A,\gamma B'$ lies outside $V$**. Indeed choose a nonzero $r$-column pivot of the generating rows. Where the pivot is nonzero modulo $p$, Cramer's rule puts any integral row in $V$ in their span after reduction. The overlap exceeds $L_a$. At a site avoiding this pivot the two shifted predictor rows could not both annihilate $c$, since the predicted pair there is nonzero. This is the step that handles dependent columns.

For subspaces $Y\subseteq V$ put $\rho(Y)=|\{\gamma\in S:\gamma W\in Y\}|/N$. Maximize $\rho(Y)/\dim Y$ over positive-dimensional subspaces. A maximizer can be chosen among spans of actual rows. Write $s=\dim Y$ and observe that $\rho(Y)/s\ge\beta/r$. Once $j<s$ independent rows have been sampled inside $Y$, their span contains restricted mass at most $j\rho(Y)/s$. Thus $s$ independent uniform shifts from $G$ have probability at least $s!(\beta/r)^s$ of spanning exactly $Y$. This estimate uses tuples from $S$. The unrestricted spanning event has equal probability for every translate of $Y$, and these events are disjoint for distinct translates. It follows that
$$
              [G:\operatorname{Stab}Y]\le (r/\beta)^s/s!
                              \le (\mathrm e/\beta)^r .
$$
Choose $\delta_0\in S$ with $\delta_0W\in Y$. The translated space $\delta_0^{-1}Y$ contains $W$ and omits at least one of $A,B'$. Its reduced row echelon matrix is defined over the fixed field of its stabilizer, of rational degree at most $2(2\mathrm e/\alpha)^{a-1}$. Some vector $h$ in a basis of its annihilator over that field has $(A\cdot h,B'\cdot h)\ne(0,0)$. It satisfies
$$
                         (A\cdot h)\sigma f=(B'\cdot h)f .
$$
The fixed fields of subgroups of $G$ are nested. Every required $h$ is therefore in the canonical field $F_*$ of degree $e_*$. Neither the matching sites nor the subspaces used in the proof are inputs to the search.

## Searching the whole field of parameters

Try each pivot $h_j=1$ after homogeneous scaling. This leaves $(a-1)e_*$ rational parameters. In a $K/\mathbb Q(i)$ basis build the $N\times N$ matrix for $x\mapsto (A\cdot h)\sigma x-(B'\cdot h)x$. At a qualifying parameter both multipliers are nonzero and the kernel has dimension one over $\mathbb Q(i)$, since the ratio of two nonzero solutions is fixed by $\sigma$. A nonzero adjugate column spans it. Take every column and multiply by a Gaussian scalar with two free rational coordinates. The output power-basis coordinates are then polynomials over $\mathbb Q$ of degree at most $N$.

Search these polynomials with integer labels from $-\lfloor\sqrt B\rfloor$ to $\lfloor\sqrt B\rfloor$ using the polynomial prefix algorithm. Its final polynomials have degree $O(nN(1+\sqrt B))$ in $(a-1)e_*+2$ variables. Adjugate coefficients can be constructed by evaluation and interpolation. Determinant and rational elimination height bounds are polynomial in these table sizes and the original input length. Check coefficient integrality, nonzeroness, original congruence and energy on all outputs. This proves the stated bit cost and coverage, including cases where other parameter values have a larger kernel. [Prefix algorithm and its proof](ALGEBRAIC_CHART_SEARCH.md)

## Sparse windows with different coefficients

Fix any $\delta\in G$ and put $F=\operatorname{Fix}(\delta)$, of rational degree $e$. At each of more than $L_a$ distinct starting roots $\rho$ assume the $a$ rows
$$
                       W(\rho),W(\delta\rho),\ldots,W(\delta^{a-1}\rho)
$$
annihilate some common coefficient vector. The vector may differ between windows. Require only that it give a nonzero evaluated predictor pair at **one or more** sites of its window. The positions of the windows, coefficients and nonzero sites are all optional data.

The global span $V$ of $W,\delta W,\ldots,\delta^{a-1}W$ has rank less than $a$, by the norm bound on their determinant. If $W\ne0$, take the first row dependent on its predecessors. Their span is invariant under $\delta$: applying $\delta$ maps them into the span and preserves dimension. Thus it equals $V$. If $A,B'$ both belonged to $V$, all $\delta^j A,\delta^j B'$ would belong to it. At a qualifying start avoiding one fixed nonzero pivot of the generating rows, every predicted pair in that window would vanish by local row reduction. The bound $L_a$ ensures such a start. Hence $V$ yields a nontrivial operator with coefficients over $F$, and the same adjugate search takes $n^{O(1+ae)}\operatorname{poly}(S_{\rm in})$ at polynomial numerical caps. The case $W=0$ again uses a single pair. No pair-column independence or list of modular scalars enters this bound.

On the native prime scale $L_a=O(a\log(an))$ at polynomial caps. In particular $ae=O(\log^* n)$ gives the target $n^{O(1+\log^* n)}\operatorname{poly}(S_{\rm in})$ for this search, including all powers $\delta$ satisfying the degree budget. This is a sufficient agreement condition on an original minimum. Ordinary short anchors alone do not imply it.

### Testing the exact energy at the split prime

One possible way to obtain the required determinant zeros is to use the energy equation at higher powers of the same prime. There is a joint test for what this can force. Let $n\ge4$, $p$ split completely, and $p\nmid E$. Take nonzero homogeneous polynomials in the lattice coordinates, with coefficients integral at $p$, of total degree sum $D$. This can include all nonzero split evaluations of the window determinant. In the local lattice $I\otimes\mathbb Z_p$ each polynomial has a coefficient content, the smallest $p$-adic valuation of its coefficients in a lattice basis. If
$$
                  \frac Dp < \frac{(p-1)^2}{2p^2},
$$
there is a single point of this local lattice with $q(x)=E$ exactly where **every** polynomial attains its coefficient-content valuation.

Use split evaluation coordinates at the lifted roots, scaling the prescribed $\omega$-coordinate by $p$ to parametrize the ideal. The identity $q(x)=n^{-1}\sum_\rho x(\rho)x(\rho^{-1})$ has an inverse pair disjoint from the prescribed pair. Its contribution modulo $p$ is $2yz/n$ with the remaining terms independent of $y,z$. For a uniform residue point, the event $y\ne0$ has probability $(p-1)/p$. Conditional on it, the energy modulo $p$ is uniform. Thus the probability that $q(x)$ is a unit in the square class of $E$ is at least $(p-1)^2/(2p^2)$. Meanwhile divide each polynomial by its coefficient content (a power of $p$). Their reductions have a nonzero product of degree at most $D$, whose zero set occupies at most $D/p$ of the space. Take a point satisfying both tests and lift it to the local lattice. Hensel lifting gives a unit $s$ with $s^2=E/q(x)$, and homogeneity preserves all valuations on replacing $x$ by $sx$.

In particular one may impose arbitrarily many digits of the exact energy while keeping all these valuations minimal. To deduce additional zeros for a shortest integer word one must use information beyond these local conditions, such as its bounded coefficients in the ordinary absolute value.

## Computing the exact agreement of an emitted word

For a known $f$, work over $\mathbb F_p$. Try the span $P$ of each choice of at most $a-1$ root rows $W(\rho)$, retaining proper spans. Count the sites where $W(\rho)\in P$ and $A(\rho),B'(\rho)$ are not both in $P$. For any coefficient vector $c\ne0$, the span of all root rows annihilating $c$ occurs among the trials and its count covers every site matched by $c$.

Conversely choose coordinates $(1,z,\ldots,z^{k-1})$ in a basis of $P^\perp$, with $k=\dim P^\perp$. At most $n(k-1)$ choices of $z$ can spoil one of the counted sites, since at each at least one predicted component is a nonzero polynomial. When $p>n(a-1)$ one can deterministically construct a single coefficient vector valid at all those sites using at most $n(k-1)+1$ trials. Thus the largest count is exactly attainable, and the maximizing coefficients are recovered. This optional verification takes $n^{O(a)}\operatorname{poly}(S_{\rm in})$ time.

In a degree-eight replay with a duplicate predictor, the best single column matches two roots and a common combination matches all eight. Exhausting all 307 projective coefficient choices verifies the computed optimum. A second replay uses $n=128$, $p=4294968833$, $\omega=3579871529$ and two input lattice words of energies nine and eight. For each rotation of a specified energy-six lattice word there are precisely two zero rows $W(\rho)$. The other 126 rows have distinct projective directions, and the highest attainable agreement is exactly three roots. The test uses the target word to measure agreement. It supplies no method to discover that word from the two anchors. [Exact agreement replay](../code/experiments/common_predictor_agreement.py)
