# A shorter native word forced by failed deletion tests

For a native word with $e$ signed unit coefficients, a failed test for a cluster of occupied sites applies to its entire rotation orbit. If all short clusters fail, shifting the word through a computable distance can leave so few unmatched sites that its difference from that shift has strictly smaller energy. The difference is again in the original native lattice. This removes a class of possible minima without asking for the opposite half label at the omitted boundary.

On $n=64$, $p=137438954113$, $\omega=58116931356$, the test certifies all grades through nine empty. A joint query at grade ten then finds
$$
 1+X^2+X^3-X^5-X^{19}-X^{22}-X^{23}+X^{58}+X^{59}+X^{61}.
$$
The prime is the first prime congruent to one modulo 128 above $2^{37}$. This is above the degree-64 interval $p\asymp 2^{n/4}$ used for dense-family tests. The input rule, grade bounds and complete independent lower check are in the [standard-library replay](../code/experiments/signed_cluster_native_successor.py).

## One query for an unchosen pair of halves

In $R=\mathbb Z[X]/(X^n+1)$ put $P=\{f:f(\omega)=0\bmod p\}$, where $\omega$ has order $M=2n$. The physical energy is squared coefficient norm. For a word all of whose nonzero coefficients have magnitude one, encode its signed support as $S\subset\mathbb Z/M$: use $i$ for a positive digit at site $i$ and $i+n$ for a negative digit there. Then $|S|=q(f)=e$, $S\cap(S+n)=\varnothing$, and multiplication by $X$ translates $S$. The query for a deletion set $U$ asks for $e-|U|$ remaining unit digits, avoiding the physical sites underlying $U$, with total residue
$$
                        -\sum_{u\in U}\omega^u \pmod p .
$$
Only $U$ is named. No target is supplied for either half of the remaining sum. A compatible answer immediately gives a native word; a negative answer excludes every rotation containing $U$. A template that contains opposite signs at one physical site can be skipped.

Write $u_0,\ldots,u_{e-1}$ for the occupied atoms in cyclic order and extend by $u_{i+e}=u_i+M$. For $2\le k\le e$ the sum over $i$ of $u_{i+k-1}-u_i$ is $(k-1)M$. Some cluster of $k$ atoms thus spans at most $\lfloor(k-1)M/e\rfloor$. Rotate its first atom to zero. All clusters of span at most $L$ then cost at most $\binom L{k-1}$ deletion trials. Alternatively use the ordinary $n$-site circle, rotate the first occupied coefficient to positive at zero and try both signs on the remaining $k-1$ sites. This gives at most $2^{k-1}\binom{\lfloor(k-1)n/e\rfloor}{k-1}$ trials. For $k=1$ a single normalized template suffices. When $e\ge\delta n$, either menu has size $(O(1/\delta))^{k}$. The shifted lower-grade decisions still have to be priced.

## The strict boundary test

Suppose every signed-circle $k$-atom cluster of span strictly less than an integer $D$, $0<D<M$, has been ruled out by a sound deletion test. A surviving $S$ must satisfy
$$
 u_{i+k-1}-u_i=D+c_i,\qquad c_i\ge0,\qquad
 C=\sum_i c_i=(k-1)M-eD.
$$
Negative $C$ already excludes $S$. Otherwise at most $C$ windows have $c_i>0$. In every other window $u_i+D$ is an occupied atom. Set $b=|S\setminus(S+D)|$ and $a=|S\cap(S+D+n)|$. Then $b\le C$ and $a\le b$, the latter because $S+D$ and $S+D+n$ are disjoint. Folding modulo $X^n+1$ accounts for both types of overlap exactly:
$$
 \langle f,X^D f\rangle=e-b-a,\qquad
 q((1-X^D)f)=2(b+a)\le4C.
$$
The difference has at most $2C$ unmatched signed atoms before folding. Opposite overlaps can produce a coefficient of magnitude two. Since $0<D<2n$, $1-X^D\ne0$ in the cyclotomic field, so this is a **nonzero native word** for every nonzero native $f$. If $4C<e$, no original minimum of energy $e$ can survive. If $C$ is small but the energy comparison is inconclusive, enumerate the signed boundaries with at most $2C$ atoms and invert $1-X^D$ over the field. Check integrality, the original congruence and the original energy after each inversion. This costs $n^{O(C+1)}$ with polynomial arithmetic per candidate.

When $\gcd(k-1,e)=1$, a modular check can remove the opposite overlaps. Starting from any site, strides of $k-1$ in the ordered list reach every other site before any index repeats. After $j<e$ strides the displacement modulo $M$ is $jD+t$, where $t$ is a sum of distinct $c_i$ and $0\le t\le C$. Thus
$$
  D+n\notin\bigcup_{0\le j<e}\big(jD+[0,C]\big)\pmod M
  \quad\Longrightarrow\quad a=0,\qquad q((1-X^D)f)\le2C.
$$
All displacements, including those crossing $n$ or $2n$, use this same signed circle. Touching an interval endpoint counts as possible overlap.

There is also a direct signed-support calculation when the lower-energy search is unavailable. With $g_i=u_{i+1}-u_i$ one has
$$
 g_{i+k-1}-g_i=c_{i+1}-c_i .
$$
Enumerate the $\binom{e+C-1}{C}$ assignments of the nonnegative slack. Each of the $\gcd(e,k-1)$ cycles of this recurrence leaves one initial gap free. The requirement $\sum_i g_i=M$ fixes the sum of these initial gaps after the known offsets are added. There are at most $M^{\gcd(e,k-1)-1}$ remaining assignments per slack vector, with all lengths, overlaps and the original native condition checked explicitly. At $C=0$ the support would be invariant under $+D$. Every nontrivial subgroup of the dyadic signed circle contains the antipodal translation, so no nonempty physical signed support can have this invariance.

## An integral native quotient of the difference

Write $l=k-1$. Each matched pair $u_i+D,u_{i+l}$ defines a half-open arc of length $c_i$ on the signed circle. Form the integer polynomial
$$
 G=\sum_{i=0}^{e-1}X^{u_i+D}(1+X+\cdots+X^{c_i-1})\ \in R,
$$
with an empty sum at $c_i=0$. Telescoping each arc and summing its endpoints gives
$$
                 (X-1)G=(1-X^D)f .
$$
Here $u_i$ are the signed circle coordinates, so $X^{2n}=1$ deals with crossing the circle origin and $X^n=-1$ implements the physical signs. The field element on the right is nonzero. Evaluating at $\omega$, where $\omega-1$ is a unit modulo $p$, proves that $G$ is a **nonzero word of the original native ideal**.

Before folding, the coefficient at signed site $j$ is exactly
$$
                   l-\#\{i:u_i\in(j-D,j]\pmod {2n}\}.
$$
Indeed the arcs $[u_i,u_{i+l})$ cover each signed site exactly $l$ times. Deleting $[u_i,u_i+D)$ from each leaves the arcs defining $G$. Each remaining multiplicity is between zero and $l$, and their total is $C$. For two antipodal nonnegative multiplicities $v,w$, folding replaces them by $v-w$, with $(v-w)^2\le v^2+w^2$. Hence
$$
                  \|G\|_1\le C,\qquad q(G)\le lC.
$$
The strict test $lC<e$ therefore excludes every remaining unit minimum of energy $e$. It gives the bound eight in the degree-64 grade-nine example directly. The signed-multiset version of the identity permits repeated atoms of the same sign, and allows zero gaps in their nondecreasing order. The arc count and both bounds continue to hold, now with $e=\|f\|_1$ in the slack formula. A multiset deletion test must allow multiplicities and price the corresponding residual. At $D=\lfloor l(2n)/e\rfloor$ with $D>0$, $C<e$, so every remaining multiset yields a native word of strictly smaller $\ell_1$ norm. From a listed $G$, recover $f=(X-1)G/(1-X^D)$ and test integrality and the original bound. A smaller $\ell_1$ norm alone does not prove a smaller squared energy.

### How many local clusters a minimum must have

The same multiplier gives a lower bound even before any deletion query. Let $f$ have unit signed support $S$, energy $e$, and attain the native minimum. Choose $1\le l<D<2n$, set $k=l+1$, and write $N_j=|S\cap(j-D,j]|$ on the signed circle. Define $h_j=l-N_j$, $H=\sum_j(-h_j)_+$, and $C=2nl-eD$. The $h_j$ may now have either sign. The folded vector $G$ still equals $-(1+X+\cdots+X^{D-1})f$ because the constant $l$ on the circle folds to zero. Thus $G$ is a nonzero native word. For $x,y\in[l-D,l]$ the bound
$$
 (x-y)^2\le l(x_++y_+)+(D+l)(x_-+y_-)
$$
follows by splitting into equal and opposite signs, where $x_- =\max(0,-x)$. The total positive part of $h$ is $C+H$. Sum over antipodal pairs and use $q(G)\ge e$ to obtain
$$
                  H\ge \frac{e-lC}{D+2l}.
$$
There are at least $H$ incidences of a $D$-site window with an occupied $k$-subset, since $\binom{N_j}{k}\ge(N_j-l)_+$. Before a minimum is known, choose a window end and a $k$-subset of its positions uniformly. The probability that all the chosen signed atoms belong to this particular minimum is at least $\max(0,e-lC)/((D+2l)2n\binom Dk)$. This accounts for overlapping windows as distinct trials. For instance when $D=\lceil 2nl/e\rceil<2n$, $C\le0$, and a unit minimum with $e=\Theta(n)$ has linearly many such incidences for fixed $l$. The bound prices the probability of proposing a compatible local deletion. Its affine residual still has to be solved.

There is also an unconditional incidence estimate near $C=e/4$, including when $e-lC\le0$. Write $c_i=u_{i+l}-u_i-D$ as signed integers. The backward arcs for $c_i<0$ have total length $H$. Indeed their total is $\sum_i(D-(u_{i+l}-u_i))_+$, which counts, in each window, the $\max(0,N_j-l)$ strings of $l+1$ consecutive occupied atoms that fit. Positive arcs have mass $C+H$. Let $t$ count positive arcs. Since zero-slack successors are matched and there are at most $H$ negative arcs, $e\le q((1-X^D)f)\le4b\le4(t+H)$.

Strip the first atom from each positive arc. The stripped atoms have squared norm $t$ after folding. The remaining positive and negative arc masses are $A_+=C+H-t\le C-e/4+2H$ and $A_-=H$. In each family the remaining nonempty arcs have distinct starts and distinct ends. Its cyclic multiplicity function changes by at most one per site and has maximum at most $e\le n$. A peak of height $R$ costs at least $R^2$ atoms by summing on both sides of the peak, so the supremum bounds before and after folding are $\sqrt{A_+}$ and $\sqrt H$. With $A=A_++H$, the folded remainder has $\ell_1$ norm at most $A$. Consequently
$$
 e\le q(G)\le t+2A+A(\sqrt{A_+}+\sqrt H).
$$
If $C=e/4+o(e^{2/3})$ as $e$ grows, this forces $H=\Omega(e^{2/3})$ with an absolute implied constant. For example, if $H\le e^{2/3}/16$, eventually $|C-e/4|\le e^{2/3}/16$, hence $A_+\le3e^{2/3}/16$ and $A\le e^{2/3}/4$. The last term is then at most $(\sqrt3+1)e/16$, while $t+2A\le e/4+o(e)$, a contradiction. These are actual window incidences on a unit minimum. The same cluster may occur in several windows.

### Excluding the near-quarter case

For a **unit** word, let $w$ contain just the odd coefficients of $d=(1-X^D)f$ at their signed values, and set $s=\|w\|_1$. The physical overlap counts from the previous section give
$$
 d=w+2v,\qquad q(v)=a,\qquad s=2(b-a),\qquad q(d)=4b-s .
$$
Here $v$ takes unit values at the double sites and vanishes on the support of $w$. If $f$ is a native minimum, then $q(d)\ge e$. Put $t=\#\{i:c_i>0\}$ and $A=C-t$. Each failed signed $D$-successor needs a positive slack, so $t\ge b$. It follows that
$$
           A\le C-b\le H_s=\left\lfloor(4C-e-s)/4\right\rfloor .
$$
A negative $H_s$ already excludes the candidate. With no odd positions known, one may use $H=\lfloor(4C-e)/4\rfloor$ instead.

Separate the first atom on each nonempty arc of $G$ from the remaining $A$ atoms. The first atoms are distinct sites of the translate of the original signed support and contain no antipodal pair. Their folded vector $z$ satisfies $q(z)=t$ and $\|z\|_\infty\le1$. The remaining signed-circle multiplicities have distinct starts and distinct ends on their nonempty arcs; the count changes by at most one from one site to the next. If their maximum is $R_0$, then $R_0\le e\le n$. The counts at cyclic distances $0,\ldots,R_0-1$ on both sides of a maximizing site sum to at least $R_0^2$, hence $R_0\le\lfloor\sqrt A\rfloor$. After folding, the residual vector has $\ell_1$ norm at most $A$ and squared norm at most $A\lfloor\sqrt A\rfloor$. Including its cross term with $z$ yields
$$
 q(G)\le C+A(1+\lfloor\sqrt A\rfloor)
       \le C+H(1+\lfloor\sqrt H\rfloor).
$$

**If the last bound is below $e$, the failed menu leaves no native minimum at that grade.** In particular, for $e=\Omega(n)$ and $4C-e\ge0$ polylogarithmic in $n$, the right side is $e/4+o(e)$. This conclusion requires no affine-target oracle after the menu fails. It also holds for $4C-e=o(e^{2/3})$. The cost of certifying the preceding failures remains a separate assumption.

For an actual native example take $(n,p,\omega)=(16,97,77)$ and the signed sites
$$
 0,2,5,8,10,13,15,17,20,23,25,27,30 .
$$
With $k=4,D=7$ its three-gap spans are all at least seven, $e=13$ and $C=5$. The original shift difference costs 16 and $lC=15$. The near-quarter bound is seven, and the quotient is $-X^6+X^7-X^8+X^9+X^{12}$, of squared cost five at the same native prime. This checks the per-word implication; it does not assert that every short-template query on this input fails. An independent standard-library test checks 11,944 gap configurations at degrees four and eight, including 7,408 with repeated sites, as well as the finite parity indices below. [Transport replay](../code/experiments/signed_gap_transport_check.py)

### The affine transfer and its parity index

Outside a completed strict exclusion, one can use $s\le4C-e$ to enumerate the signed odd part $w$ if that many marked coordinates are affordable. For each $w$, test the affine residue $v(\omega)=-w(\omega)/2\bmod p$, with $v_i=0$ on the marked sites and $q(v)=a\le C$. Recover and test $f=(w+2v)/(1-X^D)$ from every candidate. If only its support is known, enumerate the signs of $w$ as well. When $C\le e/2$ on a true minimum shell, the nonzero affordable affine lifts are pairwise nonpositively correlated because distinct lifts differ by a nonzero native word. Normalizing them gives at most $2n$ by the squared-Gram trace bound; a zero lift can be checked separately. If $w\ne0$ and $s+4C<2e$, at most one lift satisfies the marked-site zeros and the cap. Indeed two such lifts give distinct $d_1,d_2$ with the same signed odd part, so they are not antipodes and $(d_1\pm d_2)/2$ are nonzero native words. Their squared energies would sum to $(q(d_1)+q(d_2))/2<2e$. This bounds the number of outputs, not the cost of an exact affine search.

There is an input-computable cut even before choosing the signs on the odd sites. Let $\delta=1-X$ and $g=\gcd(n,D)$. In $R/2R=\mathbb F_2[\delta]/(\delta^n)$, multiplication by $1-X^D$ has rank $n-g$. For $D\ne n$, write $D=g\,u$ with $u$ odd. The polynomial $1-X^u$ has a simple zero at $X=1$ in characteristic two, and raising to the $g$-th power gives valuation $g$. At $D=n$ the map vanishes. Reduction of $P$ onto $R/2R$ is surjective since $p$ is odd. Consequently each nonempty preimage in $P$ of the given odd-site indicator is one affine coset of
$$
                     P\cap(1-X)^{n-g}R
$$
of index $2^{n-g}$ in $P$; here $2R=(1-X)^nR$. Integer normal form produces a representative or certifies emptiness. For $D=n$ only the zero indicator is admissible and the index is one. This exact lattice cut leaves its affine pricing cost open when the direct native quotient test is inconclusive.

## Mixed integer coefficients

For a native integer word $f$ of energy at most $B$, let $u_i=\operatorname{sgn}(f_i)$ on its full support and zero elsewhere. Put $v=f-u$, $s=|\operatorname{supp} f|$, $H=q(v)$ and $A=\|v\|_1$. Apply the gap calculation to the signed support of $u$, using $s$ in place of $e$. Its slack is $C=(k-1)2n-sD$. To rule out a cluster, a lower query may subtract just one signed unit from each of its $k$ sites and test the remaining cap $B-k$. This test must allow nonzero residual digits at the marked sites because a true digit of magnitude $j$ there loses one unit and its energy falls by $2j-1$. A negative result on this enlarged domain is sound. A positive answer requires checking that restoring the marks meets the original conditions. One can instead pin and remove entire proposed digits, with their actual values and costs.

If the cluster menu rules out spans below $D$, let $T=4C$, or $T=2C$ when the antipodal test applies with $s$. The signed-support bound gives $q((1-X^D)u)\le T$ and $\|(1-X^D)u\|_1\le2C$. Since signed rotation is an isometry in both norms,
$$
 \sqrt{q((1-X^D)f)}\le\sqrt T+2\sqrt H,\qquad
 \|(1-X^D)f\|_1\le2C+2A .
$$
These bounds concern the same nonzero native difference. If a proved upper bound on the first expression is strictly below $\sqrt{q(f)}$, the residual class contains no original minimum of that energy. A polylogarithmic bound on $C+A$ permits sparse boundary enumeration followed by exact inversion even when the energy comparison fails. The values $H=\sum_{f_i\ne0}(|f_i|-1)^2$ and $A=\sum_{f_i\ne0}(|f_i|-1)$ may be bounded on a specified digit profile or included as additive grades. The support restriction alone does not bound either remainder by a small constant.

## The exact degree-64 certificate

The two residual catalogs contain signed words of weights zero through three on all 64 sites. Their grade sizes are $1,128,8064,333312$, with all residues distinct within each grade on this input. The algorithm stores every record even if labels collide. For residual size at most three it looks up the whole required label. For residual size four through six it takes the final three sites in increasing physical order for the second arm, loops over the required earlier arm and looks up its complement in the second. Both avoid the deleted physical sites. This defines a unique split of each residual word without using its conductor half targets.

Grades one through seven use the ordinary cyclic averaging bound. At eight, the signed test uses $k=2,D=16,C=0$. It rules out all distances strictly below 16; the invariant-support argument disposes of the boundary. At nine it uses $k=3,D=28,C=4$. The 351 signed triples with leading zero and span below 28 all fail. The residue 92 lies outside every $28j+[0,4]\bmod128$ for $0\le j<9$. Any surviving native word would therefore give a nonzero native word through eight, already excluded. A physical support meeting the boundary constraint consists of the nine sites $\lfloor128j/9\rfloor$, $0\le j<9$, which have minimum two-gap span 28. Their shift difference has energy exactly eight. The replay checks this example including its cyclic wrap.

The lower search also checks every nonunit possibility. Through nine, one coefficient of absolute value three costs the entire grade. One or two coefficients of absolute value two cost four each, and every remaining coefficient is a unit. Rotate one maximal coefficient to positive at site zero, try the position and sign of a second double when required, and price the residual unit word in the same catalogs. Thus prior-grade emptiness is established for original native words including those with doubled coefficients produced by the shift difference.

All 632 main lower-grade joint requests return negative. At ten the replay tries ordinary-circle four-site templates in increasing span and then lexicographically, with the first site positive. Its 58th request uses $+0,+2,+3,-5$. The two residual records are $(-19,-22,-23)$ and $(+58,+59,+61)$, where the signs denote coefficient signs. Direct physical evaluation gives the displayed word of energy ten, proving $\mu=10$. The main run uses 690 joint requests and 104,318,589 complement dictionary probes. With the `--audit` option a second lower-bound proof uses the unshortened ordinary-circle coverage at every grade and verifies every nonunit branch, using 646 requests and 94,302,245 complement dictionary probes. These counts include all failed lookups. Run `python3 experiments/signed_cluster_native_successor.py --audit`.

For larger grades, a negative answer about a deletion template must still cover its entire actual lower-grade affine residual. The sparse-boundary conclusion addresses a completed failed menu or an independently certified excluded interval of clusters. There is no general quasipolynomial bound here for pricing a sufficiently informative set of those residuals.

A pinned residual can sometimes furnish its own missing evaluations. On a degree-16 native input, two overlapping deletions generate the only compatible pair of readings under even rotations. Two distinct real reflection axes provide a second way to recover a pinned word. [Three-site elimination and costs](TWO_SITE_DONOR_DELETIONS.md) · [Reciprocal axes](AFFINE_RECIPROCAL_DELETIONS.md)
