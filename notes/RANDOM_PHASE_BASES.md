# Random short rebases can miss every affordable phase target

For the native split-prime ideal, a random special-linear rebase can retain the parity of every basis row, increase its length by only a polynomial factor, and make every higher supplier-logarithm digit uniform. With a finite Smith buffer, this gives an obstruction for every small source subset, at every derivative depth. It also applies to the full angular group in [the angular construction](NATIVE_ANGULAR_FILTERS.md). The probability estimates below concern the stated random rebases. They do not exclude a deliberately selected basis, or prove hardness of unrestricted shortest-vector search.

The [exact replay](../code/experiments/rebased_phase_windows.py) checks the fixed-parity saturated-plane law in dimension three and a special-linear native rebase in degree eight.

## Native readings and their logarithms

Let $n\ge8$ be dyadic, $d=n/4$, $R=\mathbb Z[X]/(X^n+1)$, and $P=(p,X-\omega)$, where $p$ is odd and $\omega$ has order $2n$ modulo $p$. Use the coefficient norm $q(f)=\sum f_i^2$. Write $\bar X=X^{-1}$, $\tau X=-X$, and $\sigma X=X^5$. The first odd signed $\sigma$-cycle identifies the odd, conjugation-antisymmetric module with

$$
S=\mathbb Z_2[Z]/(Z^d+1),\qquad W=1-Z.
$$

Let $J$ read its first-cycle coefficients. The integral linear map $v\mapsto J(v-\bar v)$, restricted to the odd coordinates, is onto $S$: the two conjugate cycles give independent coordinates before their difference is taken. In particular its reduction on any integral basis of $P$ has rank $d$, since $[R:P]=p$ is odd.

For an actual native row $v\in P$, put

$$
a(v)=\frac{p+4v}{p+4\bar v},\qquad
h(v)=\frac{a(v)}{\tau a(v)},\qquad
g(v)=J\!\left(\frac{\log h(v)}8\right)\in S.
$$

These logarithms converge: $h(v)\in1+8R_2$. Define

$$
F(v)=\frac p4\log(1+4v/p).
$$

Both $F(v)=v+2\Psi(v)$ and its inverse $\frac p4(\exp(4v/p)-1)$ are integral, convergent, $1$-Lipschitz power series on $R_2$. Directly,

$$
\frac{\log h(v)}8
=p^{-1}\operatorname{odd}(F(v)-\overline{F(v)}),\qquad
g(v)=p^{-1}J(F(v)-\overline{F(v)}).                 \tag{1}
$$

Consequently $g(v)\bmod2^M$ depends only on $v\bmod2^M$. A perturbation $v\mapsto v+2^j u$, $j\ge1$, changes its next digit by

$$
g(v+2^j u)-g(v)
\equiv2^jJ(u-\bar u)\pmod{2^{j+1}}.             \tag{2}
$$

The fixed odd compensator $q_0$ in the angular note may multiply every $g(v)$; it changes none of the distribution statements.

## A genuine random special-linear rebase

Fix any integral basis $b_1,\ldots,b_n$ of $P$. Choose $A$ uniformly from

$$
\mathrm{SL}_n^1(\mathbb Z/2^M)
=\{A:\det A=1,\ A\equiv I\pmod2\}.
$$

There is a direct sampler. Draw a uniform matrix congruent to $I$ modulo two, and multiply its last row by the inverse of its determinant. Each special-linear output has exactly $2^{M-1}$ preimages, so this sampler is uniform.

The random supplier readings $g(\sum_jA_{ij}b_j)$ have the following exact law: their parities are the fixed $g(b_i)\bmod2$, and **all their higher digits through precision $M$ are jointly independent and uniform**. To prove this, suppose the rebase is known modulo $2^j$. Its special-linear lifts are obtained by left multiplication by $I+2^j C$, with $\operatorname{tr}C=0$ over $\mathbb F_2$. Let $L$ be the $n\times d$ matrix of the binary readings $J(b_i-\bar b_i)$; it has rank $d<n$. By (2), the new reading digits are $CL$.

The map $\{C:\operatorname{tr}C=0\}\to\mathbb F_2^{n\times d}$, $C\mapsto CL$, is onto. Indeed first solve $CL=B$ without the trace restriction. A nonzero row $w$ in the left kernel of $L$ has $w_i=1$ somewhere; the matrix with row $i$ equal to $w$ and all other rows zero annihilates $L$ and has trace one. It corrects the trace without changing $B$. Induction proves the law.

This finite matrix has an honest integral special-linear lift with small entries. Put $Q=2^M$. Near-identity Gaussian elimination gives $A=LDU$ modulo $Q$, with unitriangular $L,U$ and odd diagonal pivots. Split $D$ into adjacent factors $\operatorname{diag}(t,t^{-1})$. For an odd representative $t<Q$, choose $v=t^{-1}\bmod Q^2$ and lift such a factor by

$$
\begin{pmatrix}t&Q\\(tv-1)/Q&v\end{pmatrix},
$$

which has determinant one and the correct reduction. Put alternating adjacent factors into two disjoint matchings. The four layers $L$, the two matchings, and $U$ have total maximum absolute row-sum product at most $4n^2Q^6$. Their integral product $\widetilde A$ therefore satisfies

$$
\det\widetilde A=1,\quad\widetilde A\equiv A\pmod Q,
\quad \max_i\Big\|\sum_j\widetilde A_{ij}b_j\Big\|
\le4n^2 2^{6M}\max_i\|b_i\|.                    \tag{3}
$$

This is a basis of the original ideal, with every original row parity preserved. If $M=O(\log(B+1)+\log n)$, its energy inflation is polynomial in $n,B$. The assertion is relative to the stated starting-basis length; it is not a new polynomial approximation to the minimum.

There is also an existential polynomial-to-minimum interpretation. If $f$ is a minimum, its $n$ rotations $X^j f$ are independent and all have length $\sqrt{\mu(P)}$. In their coordinates the original ideal is a superlattice of $\mathbb Z^n$. A triangular basis of that superlattice has diagonal entries at most one; descending reduction makes every earlier coordinate at most $1/2$ in absolute value. Its physical basis lengths are at most $n\sqrt{\mu(P)}$. Thus starting from this basis exhibits bad rebases whose energies are polynomial in $n,B$ when $\mu(P)\le B$. Finding that particular starting basis is not part of this existence argument.

Sampling, lifting, and writing this basis take polynomial bit cost. The readings also have polynomial cost: for $M\ge2$, compute $h(v)^{2^{M-2}}$ modulo $2^{2M+1}$ by $M-2$ squarings, subtract one, and divide by $2^{M+1}$. The result is $\log h(v)/8\bmod2^M$. All source denominators are units modulo two, so only finite modular inversions are needed. No depth-sized field power or modulus is expanded.

## Saturation, fixed parity, and the finite Smith exception

Take a subset of $r<d$ supplier rows. For their actual logarithms write

$$
\Lambda=\sum_{i=1}^r\mathbb Z_2 g_i,\qquad
U=(\mathbb Q_2\Lambda)\cap S.
$$

Replacing $\Lambda$ by $U$ is essential. If its binary column rank is $q_0<r$, dividing delayed Smith pivots can introduce new parity directions. Thus $U/2U$ need not equal the span of the original binary readings. For example two columns both congruent to $e_1$ can saturate to a plane containing any additional binary direction.

First consider genuine independent infinite higher digits, with the prescribed column parities. Their law is invariant under

$$
\mathrm{GL}_d^1(\mathbb Z_2)=\{T:T\equiv I\pmod2\}.
$$

The same holds after conditioning on Smith exponents or on the saturated parity plane $U_0$. Conditional on a given $U_0$ of dimension $r$, the saturated module modulo $2^K$ is uniform among the lifts of that plane. In coordinates where $U_0$ is the first $r$ positions, those lifts are the graphs of uniform matrices in $2\operatorname{Mat}_{d-r,r}(\mathbb Z/2^K)$.

For a fixed nonzero target $y\bmod2^K$ of coefficient content $\nu<K$, divide by $2^\nu$ and use precision $K-\nu$. If its primitive parity is outside $U_0$ the probability is zero. Otherwise one of its first $r$ coordinates is odd, and each graph row imposes an independent uniform even equation. Hence

$$
\Pr[y\in U\bmod2^K\mid U_0]
\le2^{-(d-r)(K-\nu-1)}.                         \tag{4}
$$

Finite matrix sampling alone requires a buffer. Choose $H\ge1$, sample the rebase through $M=K+H$ bits, and call a panel bad if it is rank deficient or its largest Smith exponent exceeds $H$. If its fixed binary rank is $q_0$, then

$$
\Pr[\mathrm{bad}]
\le\varepsilon_{r,q_0,H}
:=(2^{r-q_0}-1)2^{-H(d-r+1)}.                   \tag{5}
$$

For the proof, a bad panel has a primitive coefficient vector $a\bmod2^{H+1}$ annihilated by its columns. Its nonzero parity lies in the $(r-q_0)$-dimensional binary kernel. Normalize the first odd coordinate of $a$ to one; there are $(2^{r-q_0}-1)2^{H(r-1)}$ choices. For each, the $dH$ higher output bits are uniform, giving (5). In particular the bound is zero when the columns are already binary-independent.

On the good event, the first $K+H$ digits determine $U\bmod2^K$. Indeed write the column matrix in Smith coordinates, divide its $i$th column by $2^{e_i}$, and note that any perturbation divisible by $2^{K+H}$ changes the resulting primitive basis only by $2^K$, since $e_i\le H$. The perturbed columns still give the same saturated module modulo $2^K$.

Couple the actual finite realization to infinite independent higher digits. The two saturations agree on the good event. Thus (4), with an additional bad-event charge (5), applies to the actual integer basis (3). Apply this argument separately to each subset before taking a union. A simultaneous conditioning that all subsets are good need not preserve their individual distributions.

## What the actual multiplicative group can supply

Let $\mathcal H$ be generated by the chosen $h_i$. In the odd antisymmetric coordinates, the logarithm of its closure is $8\Lambda$. Closure changes no image in a finite quotient. If a group element has normalized reading $Y$ at physical depth $m$, then

$$
2^{-m}\log(1+2^mY)\equiv Y\pmod{2^K}
\quad\text{whenever }m\ge K+1.
$$

It follows that every actual normalized reading lies in $U\bmod2^K$. Conversely, if $e$ is the largest Smith exponent, $2^eU\subseteq\Lambda$. At

$$
m\ge\max(K+1,3+e),
$$

each $\exp(2^m u)$, $u\in U$, belongs to the source closure and has normalized reading $u\bmod2^K$. The eventual allowed group is therefore **exactly** $U\bmod2^K$. Saturation is an upper bound at every eligible depth and the correct group at sufficiently late depth; raw row span need not be either.

## The single derivative and its odd digit guard

Use [the single-derivative construction](NATIVE_PHASE_DEPTHS.md): $t=2^a$ is the least power of two exceeding $4\sqrt B$, $k_0=1+4a$, and its odd target is

$$
Y_{c,u}=V^cW^u J(Q(f)),\quad
Q(f)=\frac f{t+X}-\frac{\bar f}{t+X^{-1}},\quad
0\le u<d,\quad V=W^d/2.
$$

Take $K=k_0-1=4a$, so even the earliest physical depth $m=k_0$ satisfies $m\ge K+1$. Also $V^{2^K}=1\bmod2^K$, so at most $d2^K$ odd targets cover all nonnegative depths.

Assume $q(f)\le B<n/4$ and $f\notin2R$. Then

$$
\nu_2(J(Q(f)))\le3a,\qquad
\nu_2(Y_{c,u})\le3a+1.                          \tag{6}
$$

Here is the needed digit proof. Expand $Q$ in powers of $-t$ and denote its odd integer digits by $R_j=\operatorname{odd}(X^{-1-j}f-X^{1+j}\bar f)$. Each coefficient has absolute value at most $2\sqrt B<t/2$. Divisibility of $J(Q)$ by $2^{3a+1}$ successively forces $R_0=R_1=R_2=0$ and $R_3=0\bmod2$. The equations for $R_0,R_2$ imply that $f_{\rm even}\bmod2$ is invariant under multiplication by $X^4$; $R_1,R_3$ imply the same for $f_{\rm odd}$. A nonzero parity word therefore has at least $n/4$ occupied coordinates, contradicting $B<n/4$. Finally multiplication by $W^u$, $u<d$, increases rational coefficient content by at most one, and multiplication by $V$ preserves it.

For one good $r$-panel, (4)--(6) give

$$
\Pr[\text{some depth hits }f\mid\text{good}]
\le d2^K\,2^{-(d-r)(a-2)}.                     \tag{7}
$$

Every minimum in the odd-index ideal is outside $2R$. For an arbitrary bounded word of coefficient content $b$, replace $a-2$ by $a-2-b$. Thus (7) covers every minimum under the stated cap, but a claim about **all** bounded words needs a content bound. For instance $\mu(P)>B/2$ makes every bounded nonzero native word primitive. The translated angular tag below removes this qualification.

## All angular compositions, with fixed parity

Now use the angular tag $x(f)=G+D y(f)$, $D=2^s$, $k=2s+1$, from [the angular construction](NATIVE_ANGULAR_FILTERS.md). It is a unit for **every** bounded word. The physical depth is at least $k+1$, so use source precision $K=k$ above. Every hit at any angular tuple and any depth implies

$$
b=W^u\eta x(f)\in U\pmod{2^kS},\quad
0\le u<d,\quad\eta\in S^\times,\quad
\eta/\eta^*\in\langle Z\rangle.                \tag{8}
$$

The phase condition is projective reality. It does **not** require $\eta\eta^*=1$. We enlarge the actual angular units to every finite unit with this root phase; an upper bound for (8) therefore covers the full angular program without enumerating its exponents.

For $N>d$, a nonempty fiber of $z\mapsto z/z^*$ on $(S/W^N)^\times$ has exactly $2^{\lfloor N/2\rfloor}$ elements. To check this, write $S=S^+\oplus ZS^+$, where $S^+=\mathbb Z_2[Z+Z^{-1}]$. For $a+bZ$, the difference from its adjoint is $b(Z-Z^{-1})$, and $v_W(Z-Z^{-1})=2$. The additive fixed residues have size $2^{\lfloor N/2\rfloor+1}$; precisely half are units. Only the $d$ even signed roots occur as unit phases: every $z-z^*$ is divisible by $W^2$, ruling out odd root powers, while $Z^j/(Z^j)^*=Z^{2j}$ realizes every even one.

For a given $u$, use the exact residual precision $N=dk-u$. There are consequently $d2^{\lfloor(dk-u)/2\rfloor}$ elements in the enlarged target set. Since $dk$ is even, its total size is

$$
|\mathcal B_f|
=3d(1-2^{-d/2})2^{dk/2}<3d2^{dk/2}.             \tag{9}
$$

Every one has $W$-valuation $u<d$, hence coefficient content zero. This is the required target-content guard: it uses both the unit tag and the unit angular correction. Apply (4) to each such target. Moreover $U\cap\mathcal B_f$, when nonempty, contains all its $2^{k-1}$ distinct odd rational multiples. Dividing the expected intersection size by that orbit gives the fixed-parity bound

$$
\Pr[\text{any angular hit for }f\mid\text{good}]
\le 3d\,2^{dk/2-(d-r+1)(k-1)}.                 \tag{10}
$$

The factor lost compared with a fully random binary plane is explicit in $(k-1)$ rather than $k$. It does not affect the native asymptotic. All angles, their compositions, and unbounded depths are already included in (9)--(10).

The paired-translate bundle $gS^+$ has a separate, stronger estimate even though its additive rank is $d/2$. Choose a row of unit parity; one exists, and the rebase preserves which row parities are units. Its higher digits are uniform in $g_0+2S$. Every eligible real multiple has even valuation $u\le d-2$, so a hit forces the phase of $g/x(f)$ to be a root through $W^{N_0}$, where $N_0=d(k-1)+2$. Counting phase fibers inside the fixed parity coset gives

$$
\Pr[\text{any hit from }gS^+]
\le d\,2^{d-N_0/2}.                            \tag{11}
$$

This estimate concerns one whole real bundle, not additive sums of several bundles. Such sums can have far more phase orbits; their cost must be charged as in [supplier orbit counting](ANGULAR_SUPPLIER_ORBITS.md).

## Union over every bounded word and source subset

Let $N_B$ count the nonzero integer coefficient words through $B$, and let $Q_r=\sum_{j=1}^r\binom nj$. The elementary theta bound is $N_B<e^B2^n$. Put $\varepsilon_H=2^r2^{-H(d-r+1)}$, a uniform upper bound for (5). For the angular construction, (5) and (10) imply

$$
\Pr[\text{some word, some subset, some depth hits}]
\le Q_r\varepsilon_H
+Q_rN_B\,3d\,2^{dk/2-(d-r+1)(k-1)}.             \tag{12}
$$

No independence among subsets or words is assumed. If an expected number of covered word/subset pairs is desired, a safe bound is $Q_rN_B$ times the sum of the two per-panel terms instead. The analogous primitive-word bound for the single derivative replaces the second term in (12) by $Q_rN_Bd2^K2^{-(d-r)(a-2)}$.

For $B=\Theta(n)$, the angular choices give $k=8\log_2B+O(1)$. Choose $H=k$ and hence rebase precision $M=2k$. If $r\le(1/2-\epsilon)d$ for fixed $\epsilon>0$, both terms in (12) are $2^{-\Omega_\epsilon(n\log n)}$, since $Q_r\le2^n$ and $N_B=2^{O(n)}$. Formula (3) still gives polynomial inflation of the starting basis lengths. The single-derivative bound has the same conclusion for primitive words at $B=\Theta(n)<n/4$ even for $r\le(1-\epsilon)d$, with $H=K=4a$ and $a=\frac12\log_2 B+O(1)$. Quasipolynomially many rebases or real bundles with the specified marginal distributions can be included in the union at the same asymptotic scale.

The remaining qualification is selection. These estimates exhibit many genuinely short, parity-preserving input bases for which every small supplier subset fails at all depths; they do not show that every rebase fails. A minimum-aware alignment, a successful adaptive basis rule, or a large panel with a separately affordable joint price lies outside this random-family obstruction. Conversely, shortness alone supplies no such alignment or coverage theorem.
