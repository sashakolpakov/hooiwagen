# Selecting the pairs that can reach a shortest vector

Let \(L\subseteq E\) be lattices of integer dimension \(d\) in the same rational positive metric \(q\). Write \(M=[E:L]\), \(G=E/L\), and \(\mu=\min_{0\ne x\in L}q(x)\). HNF or Smith coordinates give quotient labels. An artificial symmetry can make \(E\) easier to search while the labels retain every original constraint. The algorithm also applies without a scalar action.

Suppose the complete signed list \(R\) of Voronoi relevant vectors of \(E\) is available. These are the vectors whose bisectors with zero define facets of the Voronoi cell. Equivalently, \(v,-v\) are the only shortest representatives of \(v+2E\). Once the list is available, exact SVP in \(L\) takes
\[
  |R|\, N\,\operatorname{poly}(d,S),\qquad
  N=\#\{u\in E:q(u)\le\mu/2\}\le 2dM .
\]
Here \(S\) includes the bit lengths of the input data and of an individual listed vector. Reading or constructing \(R\) is charged. The algorithm computes its stopping threshold from feasible vectors and stores only the quotient labels it visits.

## The central step and the stopping test

Every \(x\in E\) has an expression \(x=\sum r_i\), \(r_i\in R\), with pairwise nonnegative inner products. First, a nonrelevant word splits into two nonzero words with nonnegative inner product. Both energies decrease strictly and their sum is at most the original energy, so recursion gives a relevant expression within that energy. Choose a relevant expression of least total energy for \(x\). Two terms with negative inner product could be replaced by the relevant decomposition of their sum, decreasing the total. Discreteness guarantees attainment. In particular every nonzero \(x\) has a strictly shorter predecessor \(x-r_i\). [Decomposition proof](RELEVANT_AGREEMENT_CLOSURE.md)

Take a minimum \(f\) of \(L\). In its expression choose the first prefix of squared energy greater than \(\mu/2\). Write \(r\) for its last term, \(u\) for the prefix before \(r\), and \(v\) for the remaining sum. The prefix and the remaining sum have nonnegative inner product, so
\[
        f=u+r+v,\qquad q(u)\le\mu/2,\quad q(v)<\mu/2,\quad r\in R .
\]
A single central step suffices even when the expression uses many terms.

Start a min-heap with zero and take any nonzero word of \(L\) as incumbent. Pop ambient points \(u\) by increasing squared energy. Insert each popped word in its bucket \([u]\in G\). Test it directly if its label is zero. For each \(r\in R\), test \(u+r+v\) for every stored \(v\) in the single bucket \(-[u]-[r]\). Inserting \(u\) before the tests allows the two endpoints to coincide. Update the incumbent with verified nonzero original words. Push \(u+r\) into the heap if it has never been queued. Stop when the least pending squared energy exceeds half the incumbent energy.

The shorter-predecessor property ensures that every ambient point through the threshold is reached in norm order. Both endpoints of the displayed decomposition are popped before any point above \(\mu/2\), and their order is immaterial. At that point the incumbent has the exact energy. Early stopping is safe because the incumbent always costs at least \(\mu\).

Two distinct popped points in one bucket differ by a nonzero \(L\)-vector. Their energies sum to at most \(\mu\), so their inner product is nonpositive. At most \(2d\) nonzero vectors in dimension \(d\) have this property. Normalize them to unit length and form their Gram matrix \(A\) of order \(k\). Off the diagonal \(A_{ij}^2\le-A_{ij}\), so \(\operatorname{tr}(A^2)\le 2k-\mathbf1^TA\mathbf1\le2k\), while \(k^2\le d\operatorname{tr}(A^2)\). The zero bucket contains only zero. Each bucket scan therefore takes at most \(2d\) comparisons and at most \(1+N|R|\) heap entries are generated. Rational comparisons, labels and word coordinates have polynomial bit cost. Popped lengths are bounded by the initial incumbent and queued lengths by that radius plus one supplied step. [Exact implementation and independent finite checks](../code/experiments/midpoint_facets.py)

### A prescribed residue

For a nonzero requested label \(g\) and cap \(B\), pop up through \(B/2\) and use complementary label \(g-[u]-[r]\). Check any direct word of the requested label as well. If a bucket acquires \(d+2\) points, test all its differences and return a nonzero kernel word of energy at most \(B\). If all differences had greater energy, all pairwise inner products in the bucket would be strictly negative. A strictly obtuse set has at most \(d+1\) members, by taking an affine dependence of \(d+2\) points and comparing its disjoint positive and negative parts. If the search completes, every target word through \(B\) either was popped directly or has the same central decomposition at \(B/2\). The three outcomes are a target witness, an emptiness certificate, and a short kernel witness. Under the primitive promise \(\min_{0\ne x\in L}q(x)>B\) the third outcome is impossible. Time is \(O(|R|\min\{\#E_{\le B/2},(d+1)M+1\}\operatorname{poly}(d,S))\). [Original primitive-coset promise](TOTAL_COOLING_BOUND.md)

## An implicit search using an obtuse superbase

An obtuse superbase \(b_0,\ldots,b_d\) of \(E\) sums to zero, any \(d\) of the words are a basis, and \(c_{ij}=-\langle b_i,b_j\rangle\ge0\) for distinct indices. All these properties can be checked. The superbase is supplied or its construction is charged. For \(x=\sum z_i b_i\), normalize the integral coefficients by \(\min z_i=0\). Then
\[
       q(x)=\sum_{i<j}c_{ij}(z_i-z_j)^2 .
\]
The weighted graph is connected by positive definiteness. The nonempty level sets \(S_h=\{i:z_i\ge h\}\) give \(x=\sum_h b(S_h)\), with \(b(S)=\sum_{i\in S}b_i\). Nesting gives nonnegative inner products between these words, edge by edge. Each costs exactly the cut weight \(c(S_h)\). In particular \(\lambda=\mu(E)\) is the global nontrivial minimum cut, and every relevant word of \(E\) is a subset sum. The graph can have exponentially many subsets defining facets.

Let \(m\) be the exponent of \(G\), so \(mE\subseteq L\). **For every finite abelian quotient**, exact homogeneous SVP on these charts costs
\[
                   (2d+2)^{O(\lceil\mu/\lambda\rceil)}\operatorname{poly}(S)
                   \ \le\ (2d+2)^{O(m^2)}\operatorname{poly}(S).
\]
Indeed \(m\) times a minimum-cut vector is feasible. Try cut budgets \(j=1,2,4,\ldots\) until a feasible nonzero word of energy at most \(j\lambda\) is found, then minimize within this complete budget. The final \(j\) is at most \(2\lceil\mu/\lambda\rceil\).

For a fixed budget enumerate the nontrivial oriented cuts of weight at most \(i\lambda\), for each integer \(1\le i\le j\). There are at most \((2d+2)^{O(i)}\). To see the count, contract random edges with probabilities proportional to weight until \(2i\) vertices remain. At \(k>2i\) vertices total edge weight is at least \(k\lambda/2\), since every surviving vertex defines a nontrivial original cut. A particular target survives the next contraction with probability at least \(1-2i/k\), hence survives to the end with probability at least \(1/\binom{d+1}{2i}\). At most \(2^{2i}\) oriented subsets remain. If \(2i\ge d+1\), direct counting suffices. Deterministic prefix listing uses a constrained minimum cut to decide whether a partial assignment of sides extends within budget. If a side has no pin, try the missing pins to enforce a nontrivial cut. Only prefixes of outputs and their immediate failed extensions are visited.

For any sought word through \(j\lambda\), the integer charges \(a_h=\lceil c(S_h)/\lambda\rceil\) satisfy \(\sum a_h\le 2j\), since each cut costs at least \(\lambda\) and their costs sum to at most \(q(x)\). Try compositions with total at most \(2j\), choosing a cut of charge \(a_h\le j\) from the corresponding list. There are at most \(2^{2j+1}\) compositions and the list-size exponents **add**. Keep nested sequences, including repeats of the same cut. Check the actual quotient label, nonzeroness and original energy. The bound also counts all ambient points through \(j\lambda\). For \(m^2=O(\log^* n)\) and polynomial \(d\), this gives \(n^{O(\log^* n)}\operatorname{poly}(S)\) on the stated charts, independently of the number of congruences. [Exact cut and layer replay](../code/experiments/superbase_layers.py)

### Polynomial growth from binary-code shortening

The constant-factor growth of these graph balls admits an elementary proof. It is useful to state the counting step for a binary linear code \(\mathcal C\subseteq\mathbb F_2^J\), with positive rational coordinate weights and weighted Hamming weight \(w\). A *shortening* fixes selected code coordinates to zero and then deletes them. Fix \(T>0\), \(a\ge1\), and let \(K\) bound
\[
 \#\{z\in\mathcal D:w(z)\le2aT\}
\]
for every shortening \(\mathcal D\) having no nonzero word of weight at most \(T\). For any translate \(b+\mathcal C\), put \(C=\#\mathcal C_{\le T}\). Then
\[
 \#(b+\mathcal C)_{\le aT}\ \le\ K C^{p_0},
 \qquad p_0=\lceil16a\rceil .
 \tag{1}
\]
An arbitrary translate permits either preferred parity on each graph edge.

Here is a proof by induction on the number of coordinates. If \(C=1\), differences from one feasible translated word inject the high ball into \(\mathcal C_{\le2aT}\), so the claim follows from \(K\). Otherwise let \(x_e\) be the fraction of the \(C\) low words whose \(e\)-th coordinate is one, and let \(u=\sum_e w_e x_e\) be their average weight. If some \(x_e\ge1/p_0\), split the high translate on both values of that coordinate. Each nonempty branch is a translate of the same shortened code, whose low count is \(C_e=(1-x_e)C\). A fixed nonzero coordinate cost can be dropped to enlarge a branch. Induction gives at most \(2K C_e^{p_0}\le K C^{p_0}\), since \(2(1-1/p_0)^{p_0}<1\).

Suppose now that every \(x_e<1/p_0\). Necessarily \(u\ge T/4\). Indeed, if \(u<T/4\), the set \(A=\mathcal C_{\le T/2}\) has more than \(C/2\) words. Since \(C>1\), it contains a nonzero \(s\). Both \(A\) and \(A+s\) lie in \(\mathcal C_{\le T}\). On any coordinate in the support of \(s\), together they contain \(|A|\) occurrences of one, with multiplicity at most two. This forces \(x_e\ge |A|/(2C)>1/4\), a contradiction.

Set \(W=\sum_e w_e\), and sample a coordinate with probability \(w_e/W\), retaining only the branch whose translated output bit is zero. Every high word survives with probability at least \(1-aT/W\). For \(0\le x<1/p_0\), \((1-x)^{p_0}\le1-p_0x/4\). Therefore, writing \(D\) for the high-ball count,
\[
 \begin{aligned}
 D(1-aT/W)
 &\le \sum_e\frac{w_e}{W}K C_e^{p_0}\\
 &\le K C^{p_0}\bigl(1-p_0u/(4W)\bigr)
 \le K C^{p_0}(1-aT/W).
 \end{aligned}
\]
The factor on the left is positive because \(u<W/p_0\) and \(u\ge T/4\) imply \(W>p_0T/4\ge4aT\). This proves (1). The bound \(K\) applies throughout the induction. The exact search below uses the resulting count deterministically.

Apply this to the rooted cut code of the superbase graph. Shortening an edge coordinate is graph contraction. A shortened graph with no nontrivial cut through \(T\) has minimum cut greater than \(T\), so the elementary contraction count above bounds its cuts through \(2aT\) by \((2d+2)^{O(a)}\). Thus \(K\) has that bound, and
\[
 \#\{S:c(S)\le aT\}
 \le (d+2)^{O(a)}
       \bigl(1+N_E(T)\bigr)^{\lceil16a\rceil},
 \qquad
 N_E(T)=\#\{x\in E:q(x)\le T\}.
 \tag{2}
\]
Cuts are rooted by requiring one fixed vertex to be outside. There are at most \(N_E(T)\) such low cuts, including the empty cut, because their superbase sums are distinct. When contractions create opposing edge preferences, retain both capacities in the unsigned low metric. Unsatisfied constant loops may be dropped.

The bound extends to **all integer potentials**, with an exponent linear in the energy ratio:
\[
 \boxed{\quad
 N_E(aT)\le\bigl[(d+2)N_E(T)\bigr]^{O(a)}
 \quad(a\ge1).\quad}
 \tag{3}
\]
To prove this, use the nested level expression of a word through \(aT\). Repeatedly remove its longest initial segment of energy at most \(T\), followed by the next, crossing cut. Every completed segment together with its crossing cut has energy greater than \(T\). Nonnegative inner products between disjoint groups of levels therefore allow fewer than \(a\) crossing cuts, and at most \(\lceil a\rceil\) small segments. If their crossing cuts have costs \(c_h\), assign the positive integer charges \(j_h=\lceil c_h/T\rceil\). Since \(\sum_h c_h\le q(x)\), their total charge is less than \(2a\). For each charge use (2) at \(j_hT\), and for each small segment use \(N_E(T)\) choices. There are \(2^{O(a)}\) charge compositions. The exponents in (2) add over the charges, proving (3).

### Exact homogeneous search with a small adjacent index

Consequently a supplied obtuse-superbase overgroup gives deterministic exact homogeneous SVP in
\[
                  \operatorname{poly}(d,M,S),
                  \qquad M=[E:L].
 \tag{4}
\]
Compute \(\lambda=\mu(E)\) by minimum cut and double \(B\), starting at \(\lambda\), until a nonzero original word appears in \(E_{\le B}\). Complete that ball and return its least-energy original word. At the first successful budget, \(B<2\mu\). Hence
\[
 N_E(B/4)\le N_E(\mu/2)\le2dM,
 \qquad N_E(B)\le(dM+2)^{O(1)}
\]
by (3). There are \(O(1+\log M)\) budgets, since the quotient exponent is at most \(M\) and \(\mu\le M^2\lambda\).

The following enumeration charges every point in the ball. List the nontrivial cuts of weight at most \(B\) by pinned minimum-cut prefix search. Their number is at most \(2N_E(B)\). Next enumerate sequences \(S_1\supseteq S_2\supseteq\cdots\) of these cuts, allowing repeats and extending a sequence only while its actual energy is at most \(B\). Each valid sequence has coefficient minimum zero and is the unique normalized level representation of its sum. Thus there are at most \(N_E(B)\) such prefixes, including the empty one. Scanning the cut list at each prefix costs at most a polynomial in this count. All word coordinates and rational energies have polynomial bit length, by the input Gram inverse and the budget. This proves the total bound (4), including unsuccessful budgets preceding the first success.

A prescribed nonzero residue and cap $B>0$ admit the same polynomial index cost with the three outcomes above. First list points through $B/2$, stopping as soon as one bucket has $d+2$ distinct points. Their differences include a nonzero kernel word through $B$. Stream the oriented candidate levels first, counting their actual lattice words in these buckets. If they finish, enumerate the remaining nested prefixes, counting each distinct word only once. This preliminary search either stops within $(d+1)M+1$ points or proves $N_E(B/2)\le(d+1)M$. In the latter case (3) pays for listing the entire ball through $B$ and testing the requested residue. For a promised kernel minimum greater than $B$, this gives a witness or an emptiness certificate. The statement concerns short representatives around zero.

### A supplied family covering one minimum

The same search needs coverage of only **one** minimum, and permits one-sided metric bounds. Suppose a supplied finite family consists of overgroups \(E_i\supseteq L\) of indices \(M_i\le M\), positive rational forms \(Q_i\ge q\) on the common real space, and obtuse superbases for \((E_i,Q_i)\). Let a known rational \(\gamma\ge1\) satisfy
\[
 \exists i,\ \exists f\in L:\quad
 q(f)=\mu,\qquad Q_i(f)\le\gamma\mu .
 \tag{5}
\]
Start the common original-energy budget at \(B_0=\min_i\lambda_i/\gamma\), where \(\lambda_i=\mu(E_i,Q_i)\), and double it. At each budget enumerate \(Q_i(x)\le\gamma B\) in every chart, retaining only verified nonzero \(x\in L\) with \(q(x)\le B\). Complete the first successful budget and take the least original energy. Condition (5) ensures that this returns a global minimum and that \(B<2\mu\).

Every chart, including an unhelpful one, has at most \(2dM_i\) points through \(Q_i\)-energy \(\mu/2\), because its original nonzero lattice differences have \(Q_i\)-energy at least \(\mu\). Apply (3) with \(T=B/4\) and energy ratio \(4\gamma\). Each chart therefore costs
\[
                       (dM_i+2)^{O(\gamma)}
                       \operatorname{poly}(S).
 \tag{6}
\]
The common budget count is \(O(1+\log\gamma+\log M)\). Indeed \(\mu\le M_i^2\lambda_i\) in every chart, whereas (5) gives \(B_0\le\mu\). The total cost is the sum of (6) over the supplied family and a polynomial input factor. Supplying the family, its inequalities, and the single-minimum coverage proof is part of applying this theorem.

### Constructing a chart through an incumbent

There is an input-only way to build a one-sided chart through a known word $a$. Work in integer dimension $d\ge3$ with integral Gram matrix, clearing a common metric denominator if needed. Divide a nonprimitive $a$ by its coordinate gcd first. Put $A=q(a)$ and extend the primitive word to a unimodular basis. Use column gcd reduction on the complement to make its pairings with $a$ equal to $(g,0,\ldots,0)$. Add $a$ to the second complement column, then use a two-column Euclidean transformation and a sign change to obtain first Gram row $(A,-h,0,\ldots,0)$, where $h=\gcd(g,A)\le A$. This also works for $g=0$. Unimodular completion and gcd reduction have polynomial bit cost.

For each positive off-diagonal $G_{ij}$ with $2\le i<j\le d$, add $G_{ij}(e_i-e_j)(e_i-e_j)^t$ to the Gram matrix. Increase each negative row sum to zero by adding to its diagonal. The first row already sums to $A-h\ge0$, so every correction kills $e_1$. The resulting $Q$ has nonpositive off-diagonal entries and nonnegative row sums. The new basis together with its negative sum is an obtuse superbase, $Q\ge q$, and $Q(a)=A$.

Compute $\lambda=\mu(L,Q)$ by minimum cut. If $\lambda\le A/2$, its word has true energy at most $A/2$. Rebuild from the original basis after each such step. Integral energies allow at most $\log_2 A$ halvings, and the original Gram inverse bounds every new anchor's coordinate bits. At the first step with $\lambda>A/2$, optimize the true energy over **all** nonzero $x$ satisfying $Q(x)\le\gamma A$ in $d^{O(\gamma)}\operatorname{poly}(S)$ for any supplied $\gamma\ge1$, by the level search at budget below $2\gamma\lambda$. The neighborhood contains the incumbent. Its exact optimum certifies the best word available in that chart at that budget. An unrestricted algorithm still needs a proof that an affordable chart contains a true minimum or that changing charts makes quantitatively useful progress.

This also prices part of a continuous change of metric. Put $q_t=(1-t)Q+tq$, $0\le t\le1$, at a non-halving step. Since $q_t(a)=A$ and $q_t(x)\ge(1-t)Q(x)$, the enumerated neighborhood contains **every** $q_t$-minimum for $0\le t\le1-1/\gamma$. Compute its full minimum-value function on that interval as the lower envelope of the affine functions $(1-t)Q(x)+tq(x)$ from the list. This takes polynomial work in the list length and rational bit sizes. Taking $\gamma=2$ prices the first half of the path. On the full path every minimizing word has integral true energy $q(x)\le A$; for each value of $q(x)$, only the least $Q(x)$ can matter at $t<1$. Thus the number of distinct active lines on the full path is at most $A$, even if many words realize one line. This is a polynomial count at polynomial numerical starting energy. Finding the next active word beyond the priced interval is the outstanding selection step.

In the [anchored chart replay](../code/experiments/anchor_superbase.py), one constructed graph has minimum 10 at the incumbent. Searching its full ball through 20 finds original energy 5. The [totally unimodular kernel extension](REGULAR_LATTICE_SEARCH.md) applies the binary shortening lemma to integer flow constraints, including conservation equations that express addition.

### Translating a facet query without enumerating its subsets

For an affine constraint, suppose \(G=\bigoplus_i\mathbb Z/e_i\) is a finite \(p\)-group and put \(\kappa=\sum_i(e_i-1)\). Given \(w\in E\otimes\mathbb Q\) and \(g\in G\), minimize \(q(w+b(S))\) over subsets with label \([b(S)]=g\). The objective is a cut weight plus linear vertex costs and a constant. Searching all subsets includes the relevant vectors and any extra words still undergo the original checks. Proper, nonempty cuts can be enforced by pinning a vertex on each side. To exclude a translated zero, try a vertex bit differing from its one possible proper-subset representation. When \(w=0\), the two-sided pins exclude both empty and full subsets. The running time for one such subset query is \((d+1)^{2\kappa+O(1)}\operatorname{poly}(S)\).

Here is the congruence argument. In the group algebra \(\mathbb F_p[G]\), the augmentation ideal \(J\) satisfies \(J^{\kappa+1}=0\). Indeed \(J\) is generated by \([g_i]-1\) for cyclic generators \(g_i\), and \(([g_i]-1)^{e_i}=0\). For Boolean variables \(X_j\) with arbitrary group weights \(a_j\), the coefficient of \([g]\) in
\[
                     \prod_j (1+X_j([a_j]-1))
\]
is the required membership indicator and has degree at most \(\kappa\). Apply the constrained submodular enumeration theorem of Nägele, Sudakov and Zenklusen. Its forbidden family would be closed under intersection, contain no feasible member, have a feasible union \(U\), and cover every subset of \(U\) of size at most \(\kappa\) by one of its members. Inclusion–exclusion on the nonempty intersections evaluates every monomial of the indicator correctly at \(U\), because each monomial support in \(U\) is covered. Thus the indicator would equal both zero and one there. The complement obstruction is excluded by substituting \(1-X_j\). The theorem therefore needs at most \((d+1)^{2\kappa+O(1)}\) constrained pinning problems, each solved by an inclusion-minimal graph cut. Rational costs can be scaled to integers. The trivial group needs one unconstrained cut. [Nägele, Sudakov and Zenklusen, Theorem 2.2](https://arxiv.org/pdf/1707.06212)

The [translated subset replay](../code/experiments/superbase_pricing.py) checks arbitrary parity masks, cyclic prime powers, translated zero words, and inclusion-minimal ties against exhaustive subsets.

For an arbitrary target and a prescribed coset of \(L\) in \(E\), the same method gives exact CVP in \(((d+1)(\kappa+1))^{2\kappa+O(1)}\operatorname{poly}(S)\). First subtract a closest ambient point and update the coset. The centered target \(t\) satisfies \(2\langle t,u\rangle\le q(u)\) for every \(u\in E\). Closest-point computation for an ambient lattice with a known obtuse superbase uses polynomially many rational operations by the ambient min-cut algorithm. Its short sequence of integral steps after coordinate rounding has polynomial bit size. [McKilliam, Grant and Clarkson](https://arxiv.org/abs/1405.7014)

Choose a closest word \(x\) in the adjusted coset with the least number of superbase levels. If there were more than \(\kappa\) levels, their residues would have a nonempty zero-sum subsequence. Indeed the product of \(1-[a]\) over more than \(\kappa\) residues vanishes in the group algebra, whereas a sequence without a nonempty zero-sum subset has identity coefficient one. Write \(u\) for the sum of the corresponding levels. Removing them preserves the coset and does not increase distance, since
\[
 q(x-t)-q(x-u-t)=q(u)-2\langle t,u\rangle+2\langle x-u,u\rangle\ge0 .
\]
The remaining nested levels give a shorter level representation, a contradiction. Encode labels from 0 through \(\kappa\) by nested Boolean thresholds. The one-coordinate squares give unary costs on the threshold assignments. All products of thresholds on different vertices have nonpositive coefficients, so the squared edge differences are submodular. The target adds only unaries. Apply the same enumeration theorem with each threshold carrying its vertex's group label. This proves the claimed bit bound even for distant rational targets. For \(k\) binary checks, \(\kappa=k\).

In the [primitive reduction](TOTAL_COOLING_BOUND.md), \(L=(1-J_0)E\) for the scalar action \(J_0\) and \(\mu(L)>B\). For \(n\ge 2\), \((1+i)E\subseteq L\) and \(q((1+i)y)=2q(y)\), so every nonzero ambient point through \(B\) is already relevant in \(E\). A supplied obtuse superbase therefore reduces the promised decision to **one** congruence-constrained subset optimization with \(w=0\). The group \(E/(1-J_0)E\) is elementary binary of order \(2^r\) at ring rank \(r\) (the determinant of \(1-J_0\) is \(2^r\) and it divides 2 as a scalar). This step is polynomial at fixed ring rank. Constructing such a superbase for a general primitive input is a separate requirement.

## Where the two costs land on a split prime

Consider \(R_0=\mathbb Z[\zeta_{2n}]\), \(P=\ker(f\mapsto f(\omega)\bmod p)\), coefficient energy, and \(2^{n/4}\le p<2^{1+n/4}\). On almost all native primes, \(\mu(P)>.034n\). On every such prime, \(\mu(P)\le .0676n\) for sufficiently large \(n\). [Lower bound and near-minimum count](RELEVANT_AGREEMENT_CLOSURE.md#exponentially-many-relevant-vectors-below-twice-the-native-minimum) · [Upper bound](FINITE_HARMONIC_JOIN.md#energy-cap-for-every-input-prime)

* For \(E=R_0\) the bridge list consists of \(2n\) signed coordinate vectors. On the dense family the half-ball already contains every binary word of weight \(\lfloor n/64\rfloor\), exponentially many words. Changing to any rank-one full-isometry-tower overideal retains this issue. It has \(E=a\pi^eR_0\), \(a\bar a=c>0\) rational, \(0\le e<n/2\), and \(p\mid[E:P]\). Covolumes give \(c^{n/2}2^e=p/[E:P]\le1\). Since \(a(1+i)R_0\subset E\), the distinct images of all binary words of weight \(\lfloor n/128\rfloor\) have energy at most \(n/64\). [Tower and index recognition](ISOMETRY_TOWER_RECOGNITION.md)
* With \(E=(1-\zeta)^{-1}P\), the index drops to two. Here \(E\cap R_0=P\), since \(1-\omega\ne0\bmod p\). Also \((1-\zeta)^{-1}R_0/R_0\) has order two and its nonintegral class has every coefficient half-integral, by \(1/(1-\zeta)=(1+\cdots+\zeta^{n-1})/2\). Every new point costs at least \(n/4\), \(\mu(E)=\mu(P)\), and the popped half-ball consists only of zero. All the selection work is in the central facet. The exponentially many \(P\)-points below \(1.99\mu(P)\) give distinct \(E\)-relevant vectors since their energies are below \(2\mu(E)\).
* For **any** obtuse-superbase overgroup \(E\supseteq P\) in the original metric, exponentially many native words lie in \(E_{\le2\mu(P)}\). Taking \(T=\mu(P)/2\) in (3) forces \(N_E(T)=2^{\Omega(n)}\), and the half-ball bucket bound then forces \([E:P]=2^{\Omega(n)}\). This allows any lattice basis. In particular the index-two overgroup in the previous bullet cannot admit an obtuse superbase in this metric. The earlier exponent bound \(m^2=\Omega(n/\log n)\) also follows from the level-count estimate.
* More generally, if \(k\) supplied one-sided charts with indices at most \(M\) cover the entire known exponential shell below \(1.99\mu(P)\), with \(Q_i(x)\le\gamma q(x)\) on the assigned shell words, then (6), applied at original cap \(2\mu(P)\), gives
  \[
                    k(nM+2)^{O(\gamma)}\ge2^{\Omega(n)}.
  \]
  This whole-shell obstruction does not rule out the single-minimum coverage condition (5).

For unrestricted modules, condition (5) leaves a precise construction problem. Can an input-dependent family of affordable upper metrics stay accurate on one globally shortest word? The incumbent construction answers this for a known word. Coverage of an unknown minimum remains open.

The Python replays use the standard library for the facet heap, NetworkX for the cut and flow problems, and SymPy for the incumbent basis change. They were checked with NetworkX 3.6.1 and SymPy 1.14.0.
