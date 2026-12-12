# Using failed prime evaluations on an exact shell

Let $q(x)=\sum_{i<n}x_i^2$, let $p$ be an odd prime, and set $s(x)=\sum_{i<n}\omega^i x_i\bmod p$ for a root of order $2n$. Write $P=\ker s$ and $\mu=\min_{0\ne x\in P}q(x)$. A failed evaluation supplies the actual value $s(x)$. Using it to replace the current modular check keeps just one residue in each dynamic-programming state. Its expected cost depends on how many different failed residues can precede the first witness.

There is also a limit at a linear-sized even first shell. After any homogeneous additive checks of combined image size $2^{o(n)}$, exponentially many different failed prime residues still occur among mixed words of energy **exactly** $\mu$. The count allows the checks to depend on the full prime and every preceding evaluation.

## Replacing a scalar check after failure

Fix an integer cap $B\ge1$. Use either the nonzero ball through $B$ or the exact shell at $B$. For a power of two $M$ and $t\in\mathbb F_p^*$ put
\[
 v_i=\operatorname{round}\bigl(M[t\omega^i]_p/p\bigr),\qquad
 \operatorname{dist}(v\cdot x,M\mathbb Z)\le B/2,
\]
where $[\ ]_p$ denotes the centered representative. Rounding changes the scalar sum by at most $\|x\|_1/2\le B/2$. Every native word passes. If any word of prime residue $r$ passes, the triangle inequality gives $|[tr]_p|M\le Bp$. Consequently $|[tr]_p|M>Bp$ excludes **every** affordable word of residue $r$. This uses the same physical check as the earlier solver that accumulates distinct rows. [Rounded native checks](SEPARATED_SYMMETRIC_CUTS.md#rounding-a-functional-that-sees-the-original-prime)

Choose a fixed candidate order and use an exact optimizer that returns the first word passing the current row. Lexicographic order suffices for the shell and ball. A coefficient-by-coefficient table keeps the least prefix for each pair of energy and residue modulo $M$. It has at most $(B+1)M$ states per layer and tries at most $2\lfloor\sqrt B\rfloor+1$ next digits. The same bound times the cost of additional states applies to a restricted search if its optimizer supports this extra row and the order is independent of the row.

Start at the least power of two $M_0\ge16B$, with an empty set $D$ of failed residues. At round $j$, use $M_j=2^j M_0$. Draw $t$ uniformly from $\mathbb F_p^*$ until $|[tr]_p|M_j>Bp$ for every $r\in D$. Price the single row for this $t$. An empty table certifies infeasibility, and a verified native word is the first native answer. Otherwise insert the returned nonzero residue in $D$, discard the row and advance. The residue is new by the condition on $t$. At $M_j>Bp$ every multiplier rejects every foreign residue.

Let $H$ count distinct nonzero prime residues of candidates preceding the first native word, or of all candidates when none is native. For a fixed $r\ne0$ the fraction of multipliers failing its screening condition is exactly $2\lfloor Bp/M_j\rfloor/(p-1)\le3B/M_j$. After $j$ failures, the acceptance probability for drawing $t$ is at least $1-3Bj/M_j> 3/4$. Checking the stored list therefore takes $O(j)$ modular operations in expectation at that round. There are $O(1+\log p)$ rounds even if every selected table fails up to the deterministic threshold. Total expected screening work is $O((1+\log p)^2)$ modular operations.

Conditioning on an accepted draw leaves the probability of another failed table at most $4BH/M_j$ by a union bound. The preceding history can be arbitrary. The sum of the moduli up through the first $M_*\ge16B(H+1)$ is $O(B(H+1))$. At $2^lM_*$ the conditional failure probability is at most $2^{-l}/4$, so the probability of reaching the $j$th further doubling is at most $4^{-j}2^{-j(j-1)/2}$. Summing the costs of those tables gives expected total modulus $O(B(H+1))$. In particular the expected number of digit transitions is
\[
 O\bigl(n(B+1)^{5/2}(H+1)\bigr).
\]
Counters, prime tests, witness reconstruction and comparisons have polynomial bit cost in $n,\log(2B),\log p$ per operation. The solver requires no advance bound on $H$. On a whole ball whose entire prime image is small, sparse dynamic programming on the original residue already benefits from that small image. The reset bound also applies when a terminal restriction or an early witness limits the pre-witness residues while intermediate images are large.

## Distinct foreign residues at the even first shell

Let $n=2m$ and assume $B\le\mu$ is even, with $B/n$ bounded away from zero and one. Let $T:\mathbb Z^n\to A$ be any additive map to a finite group with $\log_2|\operatorname{im}T|=o(n)$. A word is mixed when both its even and odd coefficient blocks are nonzero. Among mixed ternary words of energy $B$ satisfying $T(x)=0$, the number of distinct *original* prime residues is at least
\[
 2^{\frac n2(H_2(B/n)+B/n)-o(n)},
 \qquad H_2(u)=-u\log_2u-(1-u)\log_2(1-u).
\]
At most one of these values is zero. This applies at $B=\mu$ whenever the stated parity and size hypotheses hold. Even negative shells $B<\mu$ also qualify.

To count short words of zero signature in one block, color its binary cube by $T$ and take a largest color $C$. Then $|C|\ge 2^m/|\operatorname{im}T|=2^{m-o(m)}$. For every even distance $b$ bounded away from both endpoints as a fraction of $m$, the forbidden-distance supersaturation theorem gives at least
\[
             \binom mb |C|2^{-o(m)}
\]
pairs in $C$ at distance $b$. Indeed for each fixed $\eta>0$ small enough, the theorem supplies the factor $2^{-\eta m}$ once $m$ is sufficiently large. The threshold holds for every such $\eta$, yielding the displayed asymptotic. A fixed ordered ternary difference of support $b$ has at most $2^{m-b}$ ordered binary representations, since the two bits are forced on its support. Thus there are at least $2^{b-o(m)}\binom mb$ distinct weight-$b$ ternary words with zero signature. [Keevash and Long, Theorem 1.10](https://people.maths.ox.ac.uk/keevash/papers/franklrodl-journal.pdf)

Take $b_1$ to be the largest even integer at most $B/2$, and $b_2=B-b_1$. Fix one zero-signature word $v$ of weight $b_2$ on the odd block. For every zero-signature word $u$ of weight $b_1$ on the even block, $u+v$ is a mixed word of energy $B$. Two distinct such $u,u'$ with the same original residue differ by a nonzero native word. Hence $q(u-u')\ge\mu\ge B\ge2b_1$, which gives $\langle u,u'\rangle\le0$. A single residue has at most $2m$ representatives. Indeed the normalized Gram matrix of $k$ such vectors has trace $k$ and squared Frobenius norm at most $2k$, using $g_{ij}^2\le-g_{ij}$ off the diagonal and $\sum_{ij}g_{ij}\ge0$. Its rank is at least $k/2$ and at most $m$. Divide the ternary count at $b_1$ by $2m$ and apply the binomial entropy estimate. Adding the fixed $v$ preserves the number of different residues. [Obtuse-set proof in the native orbit join](NATIVE_TARGET_SELECTION.md#selection-without-a-table-indexed-by-the-prime)

A simultaneous collection of rounded rows accepts its zero-signature class. This lower bound therefore holds after those rows are chosen, including selection from failed residues. It counts actual residues still present. It gives no lower bound on when a particular ordering returns a native word, or on an implicit optimizer that can work with these residues together.

## An odd seed and the parity distinction

Suppose $B\le\mu$ is odd in the native range $B\le0.07n$, and a check accepts a set of signatures for $T$ as above. If some accepted word $w$ has odd energy $q(w)\le B-\epsilon n$ for a fixed $\epsilon>0$, fix its coordinates on its support. On each half at least $n/2-q(w)\ge0.43n$ sites remain. The remaining budget $B'=B-q(w)$ is even and linear in $n$. Use the two-block construction on the free sites with $b_1$ the largest even integer at most $B'/2$ and $b_2=B'-b_1$. Both are interior distances on their respective cubes. The words $w+u+v$ retain $T(w)$ and have energy exactly $B$. As before, a single original residue contains at most $2m$ choices of $u$, so exponentially many distinct foreign residues survive. If the finite image is explicitly represented, a table of signature and energy finds a least-energy accepted odd seed through $B$ in $O(n(B+1)^{3/2}|\operatorname{im}T|)$ digit transitions.

The need for an odd seed with slack is real for general additive tests. Given a particular shortest $f$ of odd energy $B$, the map
\[
 T_f(x)=\bigl(\langle f,x\rangle\bmod B,\ \langle\mathbf1-f,x\rangle\bmod2\bigr)
\]
has image of size at most $2B$ and accepts exactly $\pm f$ in its zero class on that shell. Both signs pass. For any passing $x$, the second constraint makes $\langle f,x\rangle$ odd since $\sum x_i\equiv q(x)\equiv1\pmod2$. The first constraint and Cauchy–Schwarz force it to equal $B$ or $-B$. Equality gives $x=\pm f$. These rows depend on the unknown minimum. The construction gives neither a way to acquire them from the prime nor a parity claim about the density of native minima.

## Finite replay

At $n=8$, $p=337$ and $\omega=191$, the script tests increasing exact shells and finds $(-2,1,0,0,1,0,0,0)$ at energy six. It also runs the nonzero-ball query at that energy. With the fixed random seed, the seven queries use 27 single-row tables, 28 multiplier draws and 46 screenings of stored residues, with a peak of 2,627 states. Independent evaluation of all 6,865 physical words through six verifies the answers and lexicographic tie breaks. This small computation checks the reset algorithm. The shell entropy estimates are asymptotic. [Run the standard-library replay](../code/experiments/scalar_feedback_reset.py)
