# Selecting tower labels by comparing child measurements

At a fixed energy split the two children produce pairs $(x,U)$ and $(y,V)$ with labels in $F=\mathbb F_p$ and measurements in $F^m$. A physical join requires $x=y$. Measurements can depend on the actual word, including which word represents a repeated label. The following promise on one winning pair suffices.

* Some $c\in F^m$ has $c\cdot(U_*-V_*)\ne0$.
* The matrix on unequal keys, $L_{ab}=c\cdot(U_a-V_b)/(x_a-y_b)$, admits a rank-at-most-$R$ completion. Entries at equal keys are free.

An input algorithm obtains a list of at most $\max(5R+3,m(4R+1))$ labels containing that pair's key. Work is polynomial in the numerical shell budget, digit-transfer size, $m,R,\log p$, using randomized expected polynomial time for root finding. Neither the completion nor $c$ is supplied. The matrices are divided-difference or Loewner matrices. [Background on rational interpolation](https://doi.org/10.1007/978-1-4612-3462-3_6)

## Why low rank forces a common identity

Put $u=c\cdot U$, $v=c\cdot V$. If there are at most $5R+2$ left keys or at most $R$ right keys, take that entire side. Otherwise choose $R+1$ columns of distinct keys $y_1,\ldots,y_{R+1}$ in a rank-$R$ completion. A dependence with coefficients $a_j$, some nonzero, gives polynomials
$$
 Q(X)=\sum_j a_j\prod_{h\ne j}(X-y_h),\qquad
 P(X)=\sum_j a_j v_j\prod_{h\ne j}(X-y_h).
$$
Both have degree at most $R$, and $Q(y_j)\ne0$ for at least one $j$. At every left word outside the selected $R+1$ keys, $Q(x)u=P(x)$.

Call a right key exceptional when any of its words has $P(y)-vQ(y)\ne0$. Suppose there are $2R+1$ such keys. Choose one exceptional word per key and take $2R+1$ distinct left keys outside both selected sets. There are enough left keys by the threshold above. On this rectangle
$$
 Q(x)L_{ab}=B_b(x)+\frac{P(y_b)-v_bQ(y_b)}{x-y_b},\qquad
 B_b(X)=\frac{P(X)-v_bQ(X)-P(y_b)+v_bQ(y_b)}{X-y_b}.
$$
The polynomial evaluation matrix on the right has rank at most $R$. The last matrix has rank $2R+1$ by the Cauchy determinant on disjoint keys, with every column scaled by a nonzero field element. The left has rank at most $R$, a contradiction. Multiply $P,Q$ by the product of $X-z$ over the original left exceptions and the at most $2R$ right exceptions. The resulting $Q$ is nonzero and
$$
 P(x)=Q(x)c\cdot U,\qquad P(y)=Q(y)c\cdot V
$$
on both entire clouds. The degree is at most $D=4R+1$. Every step also covers $R=0$, with the zero polynomial evaluation matrix in the rectangle. A common rational measurement of degree $d$ with at most $k$ exceptional keys directly gives these identities at degree $d+k$ when its denominator is nonzero at ordinary keys. The selection algorithm needs neither the rational function nor the exceptions.

## Acquiring all marked labels from one polynomial

Compute the span of
$$
 (1,x,\ldots,x^D,\ U_1,xU_1,\ldots,x^DU_1,\ldots,
                                      U_m,xU_m,\ldots,x^D U_m)
$$
on each child's actual physical words. For digit-additive labels and measurements a digit translates each reading by a known constant. The displayed row transforms linearly by the binomial theorem. At each energy and transfer state, extend a basis of actual prefixes and retain an independent subset. Constant offsets handle an affine parent label. Capped small-side tests retain cap-plus-one distinct labels per state. A discarded prefix has that many distinct alternatives under the same continuation.

From the two terminal spans compute all polynomial identities $P(x)=\sum_j Q_j(x)U_j$ and $P(y)=\sum_j Q_j(y)V_j$ holding simultaneously. Form $A(X)$ whose rows are the polynomial coefficient vectors $(Q_1,\ldots,Q_m)$ of a basis of these identities. Compute $t=\operatorname{rank}_{F(X)}A$. At positive rank choose one nonsingular $t$-row, $t$-column minor $\Delta(X)$. Every constant vector $c$ in the rational row space satisfies
$$
          \Delta(X)c=\sum_{i=1}^t a_i(X)A_i(X),\qquad a_i\in F[X],
$$
by Cramer's rule on the pivot columns. At any matched key $z$, the identities give $A_i(z)\cdot(U-V)=0$. Hence $\Delta(z)c\cdot(U-V)=0$. The hidden $c$ is in the rational row space since $Q(X)c$ is an identity row for a nonzero $Q$. The field roots of **one nonzero polynomial of degree at most $mD$** include every key marked by any such $c$. Rank zero yields no labels from this test. If $mD\ge p$, scanning the field is within the degree budget. Otherwise gcd with $X^p-X$ by modular powering and finite-field factorization give the roots. Fraction-free polynomial elimination has degrees bounded by the sizes of the minors.

## Total tower cost and extent of coverage

For an even/odd native split, include the current parent's target as a constant offset on the right and absorb the known odd power of the root into its coefficients. Recurse on the two actual digit sets with the resulting fixed targets and energy budgets. Include zero-energy children. A fixed leaf digit is verified in the original congruence. Child completions at a shared label combine to an actual parent word at the claimed energy.

For cap $B$ try all child energy splits and a written menu of $J$ lists of measurements. At degree threshold $4R+1$, one node makes at most $2J(B+1)\max(5R+3,m(4R+1))$ child calls besides the polynomial transfers for its menus. Depth $\lceil\log_2 n\rceil$ gives quasipolynomial total work, including unsuccessful calls, when those parameters and transfer costs are quasipolynomial in input size with fixed polylog exponents. At the threshold of a shortest word it suffices for one decomposition tree to retain its targets at every internal node. Keeping the least physically verified energy over the trials then returns a shortest word. One can prepare its signed orbit coherently. An empty candidate list on its own only certifies absence of a covered marked pair.

If some constant in the rational row space pairs nontrivially with the difference of measurements for **every** matched word, the root list covers every match in that chart. A prescribed nonzero scalar measurement in that space is one sufficient condition. The existence of a covered decomposition for every dense prime is open. General integral metrics also require separate pricing of the grade tables. [Single-cut interpolation replays](../code/experiments/tower_divided_difference.py)

In the native degree-eight replay at $p=337$, use four individual digits as the measurements on one child and zeros on the other, then exchange the roles. The identity degree was fixed at two. Starting at energy one, the transfer produced 84 candidate labels over 43 charts before recovering a verified energy-six word. It extended 4,330 representative records and tested 6,739 nodes in the small child solvers. Full physical enumeration in the separate divided-difference replay verifies optimality. At larger degrees a candidate residue is passed to the next level with its actual call budget. [Simultaneous-identity replay](../code/experiments/marked_tower_labels.py)

## Learning a terminal correction by failed physical tests

For other defects there is a second method. Let $D(w),H(w)$ be input functions on a graded digit language over $F$, given by small weighted digit transfers. Require $D=0$ exactly on native words in this language. Learn a scalar $T(w)=H(w)/D(w)$ on all words with $D\ne0$. At a query one computes the complete word and evaluates both functions. For finding a native word one may stop at any query with $D=0$. To reconstruct the full marked language choose a fixed completion, for example zero, at these queries.

At each cut and grade keep suffix probes and independent prefix representatives as in finite weighted-automaton learning. A prefix row lists the queried target on each of its suffix probes. Working forward, start at the empty prefix, append all allowed digits to the previous representatives and retain an independent row basis at each grade. Keep older independent rows first when enlarging a table. Express the one-digit successors in the new row basis by field elimination. At the terminal, full-word evaluations give the final weights. These transitions define a hypothesis $T_0$. [Exact learning of weighted automata over a field](https://www.cs.ox.ac.uk/people/james.worrell/MA-learning.pdf)

Here the input implements an equivalence test. Form the product transfer for $D(DT_0-H)$. At each grade retain a linear basis of reachable rows with their actual prefixes. A nonzero terminal value supplies a specific foreign word of disagreement. If the function is identically zero then $H-DT_0$ is supported exactly on native words with nonzero mark, and another reachable-row search recovers one or certifies that none is marked. For additive $D$ and $H$, if $v$ is the current hypothesis row, the seven blocks $(v,Dv,D^2v,1,D,H,DH)$ suffice. The update after a digit is linear in these blocks. Thus zero testing in a finite field needs no sign or positivity hypothesis.

After a counterexample insert all its suffixes at their matching grades and close the prefix bases again. Some basis must grow. Otherwise all old transition coordinates remain unique on the old probes. On the newly inserted suffixes they also interpolate exactly, so induction along the counterexample gives its correct value with the unchanged transitions, a contradiction. With at most $R$ independent rows at each of $N$ graded nodes there are at most $NR$ counterexamples. A rank overflow exhibits a nonsingular minor on queried physical strings. In discovery mode, provided no native query has already been returned, every entry of this minor is foreign. Separate rank-$R$ completions at the different cuts suffice for this conclusion. In full reconstruction mode count the ranks of the chosen filled tables. All costs are polynomial in $N,R$, digit alphabet size, the written transfer size, and field arithmetic cost.

When $H=1$, acceptance yields a Boolean tensor over $F_p$. Integer counts and a pure uniform state do not require that the shell count be less than $p$. Compute an ordinary domain size bound $A$ and choose the least $k\ge1$ with $p^k>A$. Lift the tensor entries and transitions to integers in any compatible way, giving a scalar $z(w)$ whose residue modulo $p$ is the Boolean indicator. The polynomial
$$
  E_k(z)=\sum_{j=k}^{2k-1}\binom{2k-1}{j}z^j(1-z)^{2k-1-j}
$$
vanishes modulo $p^k$ for $z=0\bmod p$ and equals one modulo $p^k$ for $z=1\bmod p$, by the complementary binomial sum. Contract its degree-$2k-1$ powers on any prefix in that modulus. The least nonnegative residue is the actual count and gives exact rank/unrank, hence uniform amplitudes to prescribed gate precision. A finite-field tensor of width $r_0$ gives $(1+r_0)^{O(k)}$ arithmetic cost times the ordinary graded transfer size. For the native interval $p\ge2^{n/4}$ and $B\le cn$ with fixed $c$, the full domain has $A\le 2^B(\sum_{z\in\mathbb Z}2^{-z^2})^n$, so $k=O_c(1)$.

At $n=4,p=17,\omega=2$ the replay excludes energies one through four and obtains all eight energy-five words. It checks the exact counts of all next digits at every occupied prefix against full enumeration. A separate modulo-three control has six solutions, checking that the procedure restores counts larger than the characteristic. [Graded learner and integer count replay](../code/experiments/graded_window_learning.py)

The direct selector also ran recursively down to single digits. Coordinate
measurements of degree two returned the degree-eight minimum with 1,321
named-label incidences across all calls. On $n=16,p=1153$ the same menus
missed every word through the known input LLL cap four. Adding all two-site
signed occurrence indicators on energy-two children returned a verified
minimum of energy four, with 27,062 named-label incidences and 36,077 chart
tests including failed calls. The indicator carries one bit while reading
a word and gives the required linear transfer for its products with powers
of the key. At energy two each such mark singles out a particular signed
pair, so this additional menu is an explicit sparse-support search.
The replay includes the failed run and tests the resulting word in the
original prime. [Recursive replay](../code/experiments/marked_tower_labels.py)

## Why conditioning the physical child domains matters

On the unsliced native first shell, suppose a mixed minimum has two children
with support sizes $s_L,s_R$. All sign choices on each fixed child magnitude
pattern have distinct keys. Indeed a same-key half-difference is a nonzero
native word of energy at most the child's energy, below the minimum. Suppose
an additive measurement satisfies a common identity $P/Q$ of degree at most
$D<p$, as obtained above. On a sign cube, flipping bit $i$ changes the key by
a fixed nonzero $\delta$ and the measurement by a fixed $\eta$. At the
$2^{s_L-1}$ distinct base keys $z$ we have
$$
 P(z+\delta)Q(z)-P(z)Q(z+\delta)=\eta Q(z)Q(z+\delta).
$$
This includes base points where either denominator vanishes. If
$2^{s_L-1}>2D$, the polynomial identity holds everywhere. A reduced finite
pole of $P/Q$ would then have a translation orbit of $p$ poles. Therefore
$P/Q$ is a polynomial, and its first difference being constant makes it affine
since its degree is less than $p$. Write it as $aX+b$. On either sign cube
the discrepancy between the additive measurement and $ax+b$ is affine in the
individual signs. If nonzero anywhere this discrepancy is nonzero on at
least half the cube. It can be nonzero only at the at most $D$ distinct
roots of $Q$. When $2^{s_L-1},2^{s_R-1}>2D$, the two measurements must
therefore agree at the true common label. This rules out an informative
low-rank additive measurement there. Nonlinear measurements with small
digit transfers remain admissible. In the redundant balanced representation
the input windows can instead isolate the true signs on both magnitude
patterns under the condition in the [root sign calculation](NESTED_SHARED_WINDOW_COVERAGE.md).
Combining that coverage with this label price requires actually computing
the relevant window-conditioned child spans and bounding their required degree.
