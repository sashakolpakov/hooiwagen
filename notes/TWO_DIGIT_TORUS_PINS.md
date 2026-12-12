# Pricing a cyclic torus window with two quartic digits

On the degree-16 native input $(p,\omega)=(65537,2)$, two physical digits suffice to price an entire projective exponent window. For the input seed $X^3-8$, only $t=4094\bmod8192$ succeeds at energy five. The search finds its eight words in 2,296 digit-pair trials. The full native LLL basis already attains energy five. This experiment measures the cost of recovering the physical words in the specified windows. [Executable replay](../code/experiments/two_digit_torus_pins.py)

## Reducing to two frequencies

Let $n=4m$, $R=\mathbb Z[X]/(X^n+1)$, and write $f=\sum_{j<m}X^j F_j$ with $F_j\in\mathbb Z[X^m]\simeq\mathbb Z[\zeta_8]$. The coefficient energy is $q(f)=\sum_j q(F_j)$. Take the $m$ split roots $\rho_i$ over one value $\nu=\rho_i^m$. Suppose a window predicts $f(\rho_i)=s a_i b_i^t$ with known nonzero $a_i,b_i$ and unknown $s\ne0$. Divide every $b_i$ by $b_0$, absorbing its power in $s$. The projective period is now the least common multiple of the orders of the normalized $b_i$.

Choose a stride $d$ dividing this period such that the $b_i^d$ take two distinct values $c_0,c_1$. For $t=u+dv$, $0\le u<d$, the inverse DFT gives

$$
F_j(\nu)=C_j x+G_j y,\qquad
(C_j,G_j)=\frac1m\sum_i a_i b_i^u\rho_i^{-j}
\bigl(\mathbf1_{b_i^d=c_0},\mathbf1_{b_i^d=c_1}\bigr).
$$

Here $x=s c_0^v$ and $y/x=(c_1/c_0)^v$. Both columns are independent because the DFT is invertible and their preimages have nonempty disjoint support. Any two independent rows $i,j$ and proposed digits $F_i,F_j$ therefore determine $(x,y)$ by a two-by-two solve. Reject $xy=0$. Look up all resulting quartic blocks, check the total energy and the original congruence $f(\omega)=0$, and test $(y/x)^{\operatorname{ord}(c_1/c_0)}=1$. That last test is sufficient because $\mathbb F_p^\times$ is cyclic. Every passing word has an exponent in this window.

The fixture checks injectivity of quartic evaluation on the bounded digit alphabet when constructing the lookup table. In general $p>16B^2$ suffices on the energy-$B$ ball. A collision would produce a nonzero quartic difference of squared norm at most $4B$, whose absolute field norm is at most $(4B)^2$. Common multiplication of two digits by an eighth root of unity preserves the bound and the native congruence, and only changes $s$. Price one representative per orbit and restore all eight rotations after verification. [Quartic orbit and physical lifting conventions](JOINT_TORUS_WINDOWS.md)

## Choosing digit rows through an energy budget

More generally let $k$ distinct frequencies remain after taking a stride. There are $k$ unknown scaled character values and an $m\times k$ matrix of full column rank, by the same disjoint-support argument. A basis of rows determines all $k$ unknowns. For exact window pricing one must also test that their $k-1$ ratios arise from a **common** exponent. The single subgroup test above handles $k=2$. At higher rank one can charge discrete logarithms in each ratio subgroup and solve their simultaneous integer congruences.

Let $\mathcal D$ be a distribution on row bases with each row's inclusion probability at most $\theta$. For every physical word of energy at most $B$,

$$
\mathbb E_{J\sim\mathcal D}\sum_{j\in J}q(F_j)
=\sum_j\Pr(j\in J)q(F_j)\le\theta B.
$$

Thus trying every basis in the support with joint digit cap $\lfloor\theta B\rfloor$ covers the word. For example, $h$ disjoint row bases give a list of $h$ bases with cap $\lfloor B/h\rfloor$. The charge per basis includes enumeration of the integer ball of dimension $4k$ at that cap, reconstruction, and the common-exponent test. At integer cap $T$, the ball size is at most both $(2\lfloor\sqrt T\rfloor+1)^{4k}$ and $(8k+1)^T$. The second bound counts encodings by signed unit steps padded with zeros.

There is an input-only polynomial-size list even if the distribution itself has not been supplied. For rational $0<\epsilon\le1$, set $\eta=\epsilon/4$ and take $L=\lceil8\lceil\log_2(2m)\rceil/\epsilon^2\rceil$ rounds. Start with each row weight one. In each round select a minimum-weight basis by scanning rows in increasing weight and retaining rank increases, then multiply the selected weights by $1+\eta$. If the optimal maximum inclusion probability is $\theta$, the selected weight is at most $\theta$ times the total weight, by comparison with an optimal distribution. Total weight after $L$ rounds is at most $m(1+\eta\theta)^L$. A row selected $a$ times has weight $(1+\eta)^a$, so

$$
\frac aL\le (1+\eta)\left(\theta+\frac{\log m}{L\eta}\right)\le\theta+\epsilon.
$$

This uses $\log(1+\eta)\ge\eta/(1+\eta)$. The empirical maximum inclusion fraction is computed exactly from the list and certifies the corresponding integer cap without knowing $\theta$. The construction uses $L$ greedy basis computations and rational weights of bit length polynomial in $L$ and the encoding of $\eta$. If the stride leaves all $m$ frequencies distinct, the only basis uses all rows and $\theta=1$. At a cap proportional to $m$, the digit ball then already contains exponentially many binary words. The number of exponent parameters alone supplies no saving. [High-rank native example](JOINT_TORUS_WINDOWS.md)

## Finite replay and comparison

For $b_i=2+\rho_i$ the tested orbit is $(32,57345,65505,8192)$. Normalize by $2+\rho_0$. The first power-of-two stride leaving at most two frequencies is $d=8$. The normalized projective period is 8,192 and the remaining ratio has order 1,024. Repeated squaring determines these orders using $O(\log p)$ field operations per element on this Fermat-prime input. Only for exponent reporting does the replay read a discrete logarithm, one bit per round using $O(\log^2 p)$ field operations. Acquisition uses no field-sized logarithm table.

The cap $B=5$ is the minimum row energy of the $.99$-LLL reduction of the native basis. Sources are its strictly more expensive rows and the strictly more expensive constant-pivot generators $X^j-r_j$, where $r_j$ is the least nonnegative representative of $\omega^j\bmod p$. The search keeps 25 seeds nonzero on the orbit, giving 200 branches.

Here the four-block cost allocations can be enumerated exactly. For each row pattern, discard allocations with positive energy on an identically zero row, or zero energies on both rows of an independent pair. Among the remaining allocations, greedily choose pair-and-cap tests to cover every allocation. Increasing a pair's cap costs only the extra digit pairs in its alphabet. The final tests use each selected pair once at its highest cap. The replay charges the 126 allocations, caches 11 distinct plans, and enumerates the digit-pair library once. Its 3,728 nonzero pairs through energy five form 466 orbits under common eighth-root multiplication.

| Finite operation | Count |
| --- | ---: |
| Two-digit pin trials over all branches | 33,592 |
| Reconstructed representatives within the physical energy cap | 1,228 |
| Subgroup tests after the original native check | 52 |
| Full-period comparator exponent states | 204,800 |
| Comparator digit-pair matches after a projective ratio lookup | 3,015 |

The comparator runs **after acquisition**, reuses the prepared DFT rows, and prices every exponent with a hashed digit-ratio lookup. Both algorithms return exactly the same words for each seed. An independent half-word join proves that their union is all 32 native minima. All recovered words came from the constant-pivot generators. Some seeds succeed at $t=0$ or $-1$, while $X^3-8$ needs the exponent reported above. The fixture was selected for its frequency merger. Affordably acquiring such a stride and a winning window on every native input remains open. [Replay and independent checks](../code/experiments/two_digit_torus_pins.py)
