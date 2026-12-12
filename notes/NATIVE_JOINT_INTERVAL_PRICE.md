# Minimizing across shared native residues

Let the prime $p$ be odd. On a physical block the residue row $a$ is known. Suppose its nonsingular integer matrix $W$ has rows $w_i$ with $w_i\equiv\lambda_i a\pmod p$ and $2\sqrt R\,\|w_i\|<p$ at the squared energy cap $R$. The only possible affordable word at residue $g$ is $u=W^{-1}(\operatorname{center}_p(\lambda_i g))_i$, since all its row readings have magnitude below $p/2$. Check integrality, evaluation and physical cost. Such matrices can be constructed for complete lanes of degree $m=\Theta(n/\log n)$ in the native test family, with a sufficiently small constant. [Construction and radius](NATIVE_INTERVAL_INVERSE.md#what-a-full-lower-field-lane-lets-us-compute)

Suppose the residues are affine functions of common unknown integers $t_\nu\in[-T_\nu,T_\nu]$, $1\le\nu\le k$. Absorb fixed coordinates into the constants. The readings have the form $\operatorname{center}_p(c_i+s_i\cdot t)$ for written rows $s_i\in\mathbb F_p^k$. This includes opposite residues in two blocks and a known affine physical correction. On $d$ complete lanes one can take $k=d-1$ free residues and determine the last from the native equation. We seek a common tuple giving a nonzero integral word under the original energy cap.

## A scalar parameter and its coherent initial state

Let $b_i$ be the centered slope. Record the crossings of odd half-multiples of $p$ by $c_i+b_i t$. There are $O(1+\sum_i(1+T|b_i|/p))$ common cells in $[-T,T]$. Within each cell the decoded words are rational affine in integer $t$. Clearing denominators and solving linear congruences gives an arithmetic progression including the original prime checks. Each quadratic energy cap clips it to an interval. Its least energy is attained at a permissible integer nearest the quadratic vertex or at an endpoint; for a constant objective take any point. Remove an identically zero word or the unique zero parameter if necessary. The work per cell is polynomial in the written input bits.

The disjoint progressions also give exact counts. Compute their cumulative counts, prepare a uniform index below the sum, and reversibly unrank it into $(t,u(t))$. The inverse rank map erases the index register. An empty union is detected first. After building the tables the circuit costs polynomial time in their size, the count bit length and $\log(1/\varepsilon)$ for state error $\varepsilon$. Distinct parameters producing the same physical word contribute their multiplicities. Clipping to the computed chart minimum first prepares a state supported on chart minima.

At $n=64,p=65537,\omega=13987$, pin $+1$ at zero, use a right two-site block of energy at most 16 and a disjoint nuisance monomial with $|t|\le256$. Vary the nuisance site and right block from the input. The winning chart had nuisance site 6 and right sites $(31,32)$. Its three feasible offsets were $-254,1,256$ with full energies $64526,3,65538$. The uniform state over these offsets therefore assigns probability $1/3$ to $1-X^6+X^{32}$. The order of $\omega$ excludes energies one and two. The search used 38 right systems, 176 chart queries and 36,530 wrap cells. A separate 29-offset run corrects to just one physical word, including at offset zero. The replay checks 3,880 small charts exhaustively. [Exact sweep, optimization and finite checks](../code/experiments/native_interval_progressions.py)

### Preparing the source before choosing a winning block

For an input-specified finite menu, concatenate all the disjoint offset tables, retaining the chart label. Prefix counts over charts and then over runs give a reversible bijection from consecutive indices to all priced chart–offset pairs. The normalization uses the integer counts and the physical caps alone. Overlaps between charts are counted as distinct labeled states. The preparation cost includes constructing every table and its cumulative counts.

The complete degree-64 menu above has 2,015 choices with nonempty right support. Exhausting it used 421,589 wrap cells and returned complete tables on every chart. Of these tables 850 were occupied, containing 1,555 labeled states in all. The uniform source over those indices is specified before inspecting the full energies. Six labels give a global minimum, hence the exact ideal ground-state measurement probability is **$6/1555$**. The replay checked every inverse global rank and every original prime congruence. It checks the arithmetic of the state preparation classically.

A second preparation chooses a chart uniformly from the entire input menu and computes only that chart's table. On an empty or uncertified chart it outputs a flagged fallback such as the native constant word $p$. Otherwise it prepares a uniform offset within that table. Keeping the chart label makes the minimum probability the average of the per-chart fractions, with zero for the flagged branches on this input. The complete replay gives **$8/6045$**. The largest chart used 385 wrap cells; a circuit can use the direct input bound $2T+1=513$ cell steps on each branch here. This second distribution requires no choice of an occupied or winning chart. The fractions are specific to the displayed prime, caps and menu.

## Finding common frequencies from the input

Let $H\ge1$ and choose integer tolerances $E_\nu\ge0$ with $E_\nu T_\nu\le p$. Suppose there are $r_0$ unknown rows $h_j\in\mathbb F_p^k$ with
$$
 s_i=\sum_j b_{ij}h_j+e_i\pmod p,\qquad |b_{ij}|\le H,\qquad |e_{i\nu}|\le E_\nu .
$$
Only the observed $s_i$ are needed. Choose $r$ independent columns spanning the column space of the integer coefficient matrix $b$. Take the $r$ observed rows maximizing the absolute minor $\Delta$ on those columns. For $r>0$, $1\le\Delta\le(\sqrt r H)^r$. Cramer's rule gives $\Delta b_i=\sum_j A_{ij} b_{i_j}$ with $|A_{ij}|\le\Delta$. The identity holds in every column. Thus
$$
 \Delta s_i=\sum_j A_{ij}s_{i_j}+e'_i\pmod p,\qquad |e'_{i\nu}|\le(r+1)\Delta E_\nu .
$$
Try $0\le r\le r_0$, observed row subsets of size $r$, and positive $\Delta$ up to the bound. For $r=0$ use $\Delta=1$. For each row independently try its $(2\Delta+1)^r$ coefficient tuples and retain the first passing centered residual. The verified identities suffice for pricing.

Split $t_\nu=\Delta v_\nu+z_\nu$ by residues $0\le z_\nu<\Delta$. When $T_\nu<\Delta$, fix its at most $2\Delta-1$ input values instead and set $v_\nu=0$. Otherwise $|v_\nu|\le2T_\nu/\Delta$. Introduce $r$ integers $y_j=\operatorname{center}_p(s_{i_j}\cdot v)$. Each reading equals
$$
 \operatorname{center}_p\big(\operatorname{center}_p(c_i+s_i\cdot z)
       +\sum_j A_{ij}y_j+e'_i\cdot v\big).
$$
The absolute argument is bounded by $p(1+r\Delta+4k(r+1))/2$. Only $O(1+r\Delta+k(r+1))$ wrap hyperplanes per reading meet the box in the $r+k$ variables. Integer points cannot lie on a wrap wall since $p$ is odd.

On each common cell the words and the exterior correction are rational affine. Impose integrality, the original congruences and $y_j\equiv s_{i_j}\cdot v\pmod p$ by integer normal forms. In the resulting affine lattice impose the box, the linear cell inequalities and the original convex quadratic energy budget. Branch on a signed physical coordinate being at least one when a nonzero word is required. Bounded convex quadratic integer feasibility finds a witness in $2^{O((k+r)\log(k+r+2))}$ times a polynomial in the written size per cell. The box and the rational inverse on pivot coordinates supply polynomial-bit bounds in lattice coordinates. Binary search gives the minimum for integral energy. [Fixed-dimensional optimization used in the manuscript](SHORT_DIRECTION_QUOTIENT.md)

For $N$ rows the acquisition costs $N^{O(r_0+1)}(2+r_0H)^{O((r_0+1)^2)}$ up to polynomial input factors. Use at most $(2\Delta+1)^k$ offset tuples and $(2+N(1+r\Delta+k(r+1)))^{O(r+k)}$ common cells per tuple. The total is quasipolynomial when $k,r_0,\log(2H)$ are polylogarithmic in input size. It includes frequency acquisition, wraps, original energy and selection of an attained target. This multivariate result gives decision and recovery. The executable replay implements the scalar sweep.

## The unrestricted native window

For a search that uses both full lanes and chooses a common residue from their projected lattice, see the [projected direction selector and full-shell replays](NATIVE_PROJECTED_DIRECTIONS.md).

Within one free lane let $s$ be the number of independent short rows. A nonzero signed combination of at most $2\lfloor\sqrt R\rfloor$ of them has length strictly below $p$. Its multiplier cannot vanish, since that would put a nonzero vector in $p\mathbb Z^m$ below length $p$. Thus the sums of $h$ distinct multipliers, $h\le\min(s,\lfloor\sqrt R\rfloor)$, are all distinct. On the coordinate given by that lane's free residue, the frequency hypothesis allows at most $(2hH+1)^{r_0}(2hE_\nu+1)$ values for the $\binom{s}{h}$ sums. At full width $T_\nu=(p-1)/2$, the permitted integer tolerance is bounded by a constant. Taking $s=\Theta(n/\log n)$ and $R=\Theta(n)$ in the permitted radius regime therefore excludes simultaneously polylogarithmic $r_0$ and quasipolynomial $H$ on that full window. Narrowing a domain changes its price. A uniform family of inexpensive domains that covers an original minimum remains to be proved.
