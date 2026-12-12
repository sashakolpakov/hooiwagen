# Finding balanced separators at different primes of one syzygy

Let \(H\) be a written matrix over \(\mathcal O_E=\mathbb Z[\sqrt{-2}]\). Its columns are grouped into \(N\) physical leaves. A legal choice at each leaf gives its contribution to the exact row vector \(Hx\). At the root prescribe the exact syndrome, usually zero. Assume every coordinate of every partial sum needed in the search is \(a+b\sqrt{-2}\) with \(|a|,|b|\le H_0\). One can use the sum of absolute contributions over the input alphabets. The cost below charges \(H_0\) numerically. For small integer dyadic syzygies expanded over \(E\), the relative integral basis of powers of \(X\) has the relation \(X^{n/2}=\sqrt{-2}X^{n/4}+1\), choosing the indicated embedding of \(E\) for \(n\ge4\). Block products of bounded input polynomials thus give polynomial numerical bounds when the coefficients and alphabets have that size.

The available representations may include \(E\) itself and reductions at either place over rational primes \(\ell\equiv3\bmod8\) with \(\ell>12H_0^2\). One may impose other effectively tested restrictions on exceptional primes. At such an odd prime the two choices of \(\sqrt{-2}\bmod\ell\) give maps to \(\mathbb F_\ell\). The order of \(\ell\bmod 2n\) is \(n/2\) for dyadic \(n\ge4\), so these places are inert in the extension from \(E\) to the full cyclotomic field. For the tree argument only the good reduction of the written matrix and injectivity on bounded coefficients matter. If two bounded coefficients have the same residue, the norm of their difference is at most \(12H_0^2\) and divisible by \(\ell\), so they are identical. All possible bounded lifts can be tabulated in \(O((2H_0+1)^2)\) field operations.

For a set \(S\) of leaves and a partition \(S=X\sqcup Y\), define at a place \(q\)

\[
 \lambda_{q,S}(X)=\operatorname{rank}_q H_X+\operatorname{rank}_q H_Y-
                    \operatorname{rank}_q H_S .
\]

It is the dimension of the intersection of the two column spans. State links for one or more original path automata may be included in this rank calculation. Add a private unit coordinate for each link, with two separate columns equal to its unit vector, assigned to the endpoint leaves. Take the direct sum with \(H\). An internal link separated by a partition adds exactly one to its connectivity; a link with only one endpoint in the current set adds zero. These columns measure the number of shared boundary states. They are omitted from the physical syndrome itself. If the chosen models need more general link state spaces or terminal checks, charge their actual alphabets and transitions.

**Tree promise.** Some unrooted binary leaf tree has, on every edge, a whole-ground cut of connectivity at most \(k\) at some allowed place. Different edges may use different places. Neither the tree nor the places are given. One can find a binary hierarchy of depth \(O(\log(N+1))\) with **internal** connectivity at most \(k\) at every split, in \(N_{\rm col}^{O(k+1)}\operatorname{poly}(S_{\rm in})\) bit operations with integer factorization of the recorded norms. Here \(N_{\rm col}\) counts expanded columns, and the polynomial charges coefficient arithmetic and all rank witnesses. Quantum integer factoring gives the stated bound with bounded error. A classical implementation may charge the needed integer factorizations separately. Exact checking of an output hierarchy is classical. One can also just run the construction at a specified budget and use any hierarchy it actually finds.

## The balanced split oracle

In a restricted set \(S\), suppress degree-two vertices in the hidden tree after discarding its other leaves. There is an edge splitting \(S\) between one and two thirds. One proof chooses a vertex having each incident component of weight at most half; one of its at most three components has weight at least one third. Its induced partition comes from an edge of the original tree. At the place chosen for that edge both restricted side spans are contained in their old side spans. Therefore their intersection still has dimension at most \(k\). This argument works after *any* preceding successful split. Single leaves stop and two leaves can be checked directly.

At a particular field select any basis of the columns of the matrix restricted to \(S\). In basis coordinates the columns have form \([I\mid C]\). Build the symmetric matrix on column indices

\[
                  P=\begin{pmatrix}0&C\\ C^t&0\end{pmatrix}.
\]

For a leaf partition, \(\operatorname{rank}P_{X,Y}=\lambda_{q,S}(X)\). Indeed the rank on side \(X\) equals its number of basis columns plus the rank of \(C\) with rows in the opposite basis and columns in its own nonbasis, and conversely for \(Y\). The two off-diagonal blocks contribute these two excess ranks.

Enumerate pivot row indices \(I\) and column indices \(J\) of equal size \(j\le k\), assigning their leaves to opposite sides. Reject conflicting pins and singular \(T=P_{I,J}\). For \(j=0\) use the zero predictor. For all ordered pairs \(i,l\), test

\[
                  P_{il}=P_{i,J}T^{-1}P_{I,l}.
\]

A failed test forbids the leaf of \(i\) on the left with the leaf of \(l\) on the right. Record the corresponding directed implication on the set of left leaves. Any closed left set obeying the pins gives a cut of rank \(j\), because the displayed formula holds across the cut and the pivot rectangle survives. Conversely a cut of rank \(j\) occurs when its own independent cross rows and columns are guessed. The construction uses no unknown row evaluations.

Contract strongly connected components of the implication graph. Guess the sides of components with more than \(|S|/3\) leaves; there are at most two. Compute the forced left closure and backward forced right closure of all pins. Reject conflicts, forced left size above \(2|S|/3\), or available left size below \(|S|/3\). From the forced left set add allowed unassigned components in a successor-first topological order until reaching \(|S|/3\). Every unpinned component now has size at most \(|S|/3\), so the result has size at most \(2|S|/3\). This gives an exact oracle for existence of a balanced cut through the budget. For fixed pivots it takes polynomial work in the restricted matrix and number of leaves.

## Discovering the place

First run this oracle deterministically over \(E\). Record the nonzero numerators and denominators of the exact field tests controlling its execution, including basis selection and pivot formation, all tested inverse denominators, and failed predictor equalities. Equivalently use witnessed maximal minors for rank tests and the cleared predictor differences. Fix all ordering and pivot rules. If it returns a cut, the exact-field cut itself is usable. If only finite places are desired and arbitrary sufficiently large primes of the indicated progression are allowed, this cut works at every admissible place avoiding the recorded factors; one may also use its exact-field syndrome arithmetic.

If the exact-field oracle fails, any good prime away from all recorded factors follows its same transcript. Identities in characteristic zero remain identities, and every tested nonidentity stays nonzero. No altered balanced-split answer is possible there. Factor the integer absolute norms of the nonzero records and try both allowed places above each admissible rational prime divisor. This covers all possibilities even if the first changed answer would choose a different column basis. The number and total bit length of the records are \(N_{\rm col}^{O(k+1)}\operatorname{poly}(S_{\rm in})\). One may take bounded-height determinantal expressions recomputed from the original restricted matrix for each pivot test; their degree is polynomial in the matrix dimension and \(k+1\). Factoring the individual records or their product gives the same exceptional list. If the exact-field cut is already available, accepting it immediately preserves the recursive promise. Search up to increasing \(k\) if a width budget is not supplied.

## Exact targets across different fields

At a node with exact target \(s\in\mathcal O_E^m\), a child's syndrome at the chosen place belongs to

\[
            \operatorname{span}(H_X)\cap
                \bigl(s-\operatorname{span}(H_Y)\bigr).
\]

An empty intersection rejects the node. Otherwise select at most \(k\) *original syndrome coordinate positions* on which the affine space projects injectively. Using these positions avoids any size assumption on field elimination coefficients. Enumerate their bounded raw coordinates, giving at most \((2H_0+1)^{2k}\) trials, and fill all other coordinates in the local affine space. At a finite place use the bounded-lift table to recover every exact coordinate. Discard a residue with no bounded lift. At the exact place check the filled coefficients against the same integer bounds. The other child's exact target is \(s\) minus the recovered vector. It must also meet the physical bounds. Both children can now select any permitted places independent of their parent's. All unverified partial targets eventually undergo actual leaf checks. A genuine accepting assignment uniquely determines every guessed partial syndrome.

Across a cut also assign the original boundary states on its crossing links. If their maximum alphabet size is \(E_0\) and there are at most \(k\) such links, this costs at most \(E_0^k\) per choice. Earlier assignments are inherited for links leading outside the current node. At each leaf check the actual digit domain, automaton transitions, and exact contribution. Keep an input nonzero flag and additive score if required. With \(W=(2H_0+1)^{2k}E_0^k\), the number of distinct target/boundary contexts for any node is at most \(W^{O(\log(N+1))}\), times root-state and grade options. Counts and min-plus for locally priced objectives can use those contexts directly.

A depth-first traversal also gives a **layered additive path graph** when the true objective is only available after inversion of the whole reading. At entry to an internal node guess its child targets and crossing states from the above list. Keep the second child pending, finish the first, then run the second and forget the entry choice on return. The traversal order of nodes and leaves is fixed. At each instruction the live records are determined by the guessed options at at most one chain of ancestors of length \(O(\log(N+1))\). At fixed root data there are at most \(W^{O(\log(N+1))}\) such stacks. Even storing each possible node context separately gives the conservative bound \(W^{O(\log^2(N+1))}\). An additive score with cap \(M\) costs one factor \(M+1\) when tallied as leaves emit. Construct reachable states, trim to complete paths, and label each leaf contribution in its absolute original reading slots. Deterministic book-keeping emits zero. A given genuine physical word has a unique path if the original reading and all its submitted automaton parses are unique; distinct labels representing one local residue are disallowed. For state preparation with a redundant parse its multiplicity requires separate accounting.

If the graph at score cap corresponding to \(B\) represents only genuine words of energy at most \(CB\) and covers all shortest words at \(B=\mu\), the bounded-diamond argument applies to this explicit linear DAG. Every nontrivial pair of rejoining alternatives with a common full continuation has a nonzero difference in the original lattice, by uniqueness. For \(t\) serial diamonds the mean squared norm over their binary choices is the squared norm of the mean plus \(\tfrac14\sum_i q(d_i)\), hence \(t\le4C\) at the true minimum. The path-count and score-cap search give the full first shell at the cost stated for that DAG, without a further general dense-energy transfer. Pending-context guesses do not add spurious paths to a trimmed unique parse. [Shell bound and incumbent scan](BOUNDED_OVERLAP_DIAMONDS.md)

Each part has an input test or a separately charged hypothesis. The balanced search gives a hierarchy whenever the stated mixed tree exists. A universal low-width hierarchy for arbitrary native or full fixed-rank inputs remains open.

## Prime powers and packages of small places

Fix a split odd prime ideal \(\mathfrak p\) and let \(A=\mathcal O_E/\mathfrak p^t\). This is a finite local principal ideal ring. A uniformizer is denoted by \(\pi\). At a split the residue field is \(\mathbb F_\ell\); either lifted root of \(-2\) gives the corresponding representation over \(\mathbb Z/\ell^t\). Use the exact matrix \(H\) in every reduction. At a split put \(U=\operatorname{im}_A H_X\), \(V=\operatorname{im}_A H_Y\), and \(D=U\cap V\). The attainable local child target must belong to the affine coset \(U\cap(s-V)\), empty or a translate of \(D\). Compute the module, a coset representative when present, and the following linear tests by Smith operations. This is valid for arbitrary \(U,V\).

Write \(h(D)=\dim_k D[\pi]\), where the socle \(D[\pi]\) consists of elements annihilated by \(\pi\). It equals the minimum number of generators of \(D\), by elementary divisors. The ambient socle is \((\pi^{t-1}A)^m\cong k^m\). Select \(h(D)\) original coordinate rows whose projection is injective on the socle. The same projection is injective on **all** of \(D\): any nonzero kernel submodule would contain a nonzero element annihilated by \(\pi\). Enumerate the bounded raw values on these coordinates. For each choice a linear solve in the affine coset gives either no syndrome or exactly one. Its cost depends on the number of selected rows, even if \(D\) has many elements and mixed elementary divisors. The other child still receives the exact parent target minus the exact recovered child target.

More generally choose distinct prime ideals \(\mathfrak p_j\) and precisions \(t_j\), with

\[
          \prod_j (N\mathfrak p_j)^{t_j}>T_0,\qquad T_0=12H_0^2.
\]

The product ideal dividing the difference of any two bounded coefficients forces their equality by its norm. This includes the two conjugate places above one split rational prime, which are distinct ideals. Use each place's own original pivot rows. If \(\sum_j h(D_j)\le k\), at most \((2H_0+1)^{2k}\) bounded choices fill all local syndromes. Check the tuple of residues of **every coordinate** against the same bounded lift; reject incompatible tuples. This enforces agreement even when pivot rows or residue characteristics overlap. The earlier exact-target transfer, stack count and unique-parse argument now apply per node with independent packages. A graph-boundary cost can be measured once as a separate duplicated-link representation and added to the total width.

### Balanced discovery for all small prime powers

Each minimization below can also use a general strongly polynomial submodular minimizer on the free leaves. The bounded-range construction below gives a self-contained implementation for the present integer oracles. [Iwata, Fleischer and Fujishige](https://arxiv.org/abs/math/0004089)

There is a general discovery algorithm for small-place packages that covers nonfree restricted column spans at every node. It uses the additive length

\[
 \lambda(X)=e(X)+\sum_j\log_{|k_j|}|\operatorname{im}_{A_j} H_X
                                  \cap\operatorname{im}_{A_j} H_{S\setminus X}|,
\]

where \(e(X)\) counts internal state links crossing the partition. For each place the function \(r(X)=\log_{|k_j|}|\operatorname{im}H_X|\) is integer, normalized and submodular: image sum agrees with union and image of an intersection of leaf sets is contained in the intersection of their images. The finite-group product identity gives the submodular inequality. Each summand of \(\lambda\) is \(r(X)+r(S\setminus X)-r(S)\). The link term is also submodular. Thus \(\lambda\) is a normalized, symmetric, nonnegative integer submodular function on the **grouped leaves**. It is evaluated by Smith forms. The length of a module with socle dimension \(h_j\) lies between \(h_j\) and \(t_j h_j\). Consequently a balanced cut with total socle dimension plus link count at most \(k\) has \(\lambda\le K=k\max(1,\max_j t_j)\). Discovering a cut at that length bounds its true total socle dimension plus link count by \(K\).

Here is an elementary balanced-cut selector for any such function. Write \(Y=S\setminus X\). Given a balanced cut \(X\) of value \(d\), define on \(T\subseteq X\)

\[
                 f_X(T)=\min_{T\subseteq C\subseteq X}\lambda(C).
\]

This function is monotone, normalized, integer and submodular by taking unions and intersections of minimizers. It has \(f_X(X)=d\). If its current value is below \(d\), submodularity ensures that adding some singleton increases it, since otherwise the full remaining union would give no increase either. At most \(d\) such additions produce a seed \(A\subseteq X\) with \(f_X(A)=d\). Apply the same reasoning to \(Y\) to get \(B\subseteq Y\) of size at most \(d\) with \(f_Y(B)=d\). For any seed separation \(A\subseteq Z\subseteq S\setminus B\),

\[
   \lambda(Z)+\lambda(X)\ \ge\ \lambda(Z\cap X)+\lambda(Z\cup X)\ \ge\ 2d .
\]

The second term uses symmetry and the seed \(B\) in \((Z\cup X)^c\). Thus \(X\) is an unrestricted minimum under the two terminal pins. This lemma is existential only in its proof: the algorithm enumerates all disjoint seeds of sizes at most \(K\), in \((N+1)^{O(K+1)}\) time. It never receives the balanced cut or its terminals.

For each seed pair compute its minimum \(d'\), discarding values above budget. The family of minimizers is closed under intersection and union. Recover the entire family by pins and implications using \(O(N^2)\) further constrained minima. Pin a leaf if its opposite assignment increases the minimum. Forbid \(i\) on the left together with \(j\) on the right if the doubly pinned minimum increases. Inconsistent pins are infeasible. These tests characterize all minimizers. Indeed the least minimizer and, for each possible left leaf \(i\), the intersection of all minimizers containing \(i\) are themselves minimizers. A set obeying all the tests is their union for its chosen leaves, hence belongs to the family. Apply the earlier SCC balancing algorithm to these exact implications. A returned cut has value at most \(K\); if a balanced cut of such value exists, its seeds will succeed.

Constrained submodular minimization here has a direct bounded-range implementation. An a priori integer range \([0,C]\) follows from the ambient row counts times the precisions plus the number of links. For pinned-in \(A\) and pinned-out \(B\), set \(F(T)=\lambda(A\cup T)\) on the \(m\) free leaves. The Lovász extension on \([0,1]^m\) is the threshold average of the values on the chain obtained by sorting coordinates. Differences of successive chain values give a subgradient \(g\) with \(|g_i|\le C\). In detail every greedy difference vector gives a modular lower bound \(F(T)\ge F(\varnothing)+g\cdot1_T\), by diminishing returns. Threshold averaging makes it a lower affine function on the box, with equality for the sorted chain used at the current point. This proves both convexity and the stated subgradient rule.

Starting at zero, take projected subgradient steps of size \(1/D\), \(D=2mC^2\), for \(2mD\) rounds. Nonexpansiveness of box projection and summing the squared distances to a minimizing indicator bound the average excess by

\[
                  \frac{mD}{2(2mD)}+\frac{mC^2}{2D}=\tfrac12 .
\]

Some visited chain therefore contains an integer set value equal to the minimum. Keep the smallest chain value. The cases \(m=0\) or \(C=0\) are immediate. Every iterate lies on the fixed denominator-\(D\) grid. This proof uses polynomial work in \(N,C\) per constrained minimum and needs no separation tolerance. A running average of the greedy modular bounds can certify the optimum earlier. The numerical range \(C\) is polynomial in the matrix dimensions and written precisions in the application.

At each recursive node enumerate the small packages as described below and run this selector. If there is a hidden mixed tree with socle budget \(k\), restricting its balanced edge to the current set only shrinks the true overlap at each place and decreases the link count. Thus a package that worked for that hidden edge, trimmed to small precisions, witnesses \(K=O(k\log(T_0+1))\) here. This remains true after any previously accepted balanced split. The length selector and socle-coordinate transfer give quasipolynomial work for polylogarithmic \(k\) and polynomial \(H_0\), with **no freeness assumption** on any restricted column span. Large individual primes still use the exceptional-prime search. The extra precision factor in the guaranteed width is avoidable in the special cases below.

### Direct search at socle width

For **field** packages, enumerate pivot row and column guesses separately at each chosen place, with total pivot size at most \(k\). Keep all pins and directed implications together and run the single closed-coloring test on their union. This exactly finds a balanced split of total width at most \(k\). Searching one split separately at each place and intersecting the outputs would miss cuts with different pivot rows. The direct algorithm uses \(N_{\rm col}^{O(k+1)}(k+1)^{O(b)}\operatorname{poly}(S_{\rm in},b)\) work for \(b\) places. An additional exact-field representation of link cost can be included in the same search.

For **prime powers** the following version applies directly if the column span of the current restricted matrix at each chosen place is free as an \(A\)-module. Select an actual basis among the generating columns by reduction in the module modulo \(\pi\), and express the matrix as \([I\mid C]\) in this basis. For every cut the overlap is the direct sum of the images of \(C_{B_X,N_Y}\) and \(C_{B_Y,N_X}\) on the opposite basis coordinates. The reason is that each side already spans all its own basis coordinates and may eliminate them from the other columns on that side. Smith ranks, meaning numbers of nonzero invariant factors over \(A\), are invariant under transpose. Therefore the same symmetric cut matrix \(P\) measures \(h(D)\) by the minimum number of generators of its cross-column span.

Guess \(j\le k\) cross columns \(J\) generating this span and \(j\) original rows \(I\) separating its socle. Such columns exist by choosing a spanning subset modulo \(\pi\) *inside the cross module*, followed by Nakayama. Put \(K=P_{I,J}\), allowing nonunit pivots. Pin \(I\) left, \(J\) right. A row \(i\) can go left only if \(P_{i,J}\) annihilates \(\ker K\); otherwise pin it right. A column \(l\) can go right only if \(P_{I,l}\in\operatorname{im}K\); otherwise pin it left. For each right-eligible column choose any solution of \(K a_l=P_{I,l}\). For every eligible ordered pair whose equality \(P_{il}=P_{i,J}a_l\) fails, add the same directed implication as before. The row test makes the equality independent of which solution was selected. Every closed assignment has cross-column span generated by the guessed columns. Conversely with the true generators and socle-separating rows the true assignment passes all these tests. Thus combining the pins and implications for all places still discovers a common balanced cut. Freeness of the ambient \(A^m\) alone does not suffice here; the condition is on the **restricted column span**.

There is a bounded loss when this span has a small nonfree part. Write it by Smith as \(M=F\oplus W\), with \(F\) free and \(W\) the direct sum of \(a\) nonfree cyclic factors. Project to \(F\). For the two side modules let \(I=\operatorname{proj}U\cap\operatorname{proj}V\). The difference between any two opposite lifts defines a map

\[
       I\longrightarrow W/((U\cap W)+(V\cap W)).
\]

Its kernel is \(\operatorname{proj}(U\cap V)\), and the kernel of projection on \(U\cap V\) is contained in \(W\). Every subquotient of \(W\) needs at most \(a\) generators. Generator counts are subadditive in short exact sequences, monotone on quotients, and monotone on submodules here by their socle description. It follows that \(|h(I)-h(U\cap V)|\le a\). If the desired true total width is \(k\) and the package has at most \(a_*\) such summands in total, the free-projection search at width \(k+a_*\) finds a split of true width at most \(k+2a_*\). Check the true widths before using it. For a recursive discovery guarantee the witness package at each encountered subset must have a small nonfree part there. Freeness of a whole input need not persist under restriction. On a supplied tree the direct socle pricing theorem needs no freeness or defect bounds.

Small candidate packages can be acquired without a supplied list. Assume \(H_0\ge1\). For fixed prime, multiplication by \(\pi\) embeds the socle of an overlap at precision \(t\) into the socle of the same overlap at precision \(t+1\). Indeed multiply any pair of matching lifts by \(\pi\), which gives a matching pair one digit deeper, and this scalar embedding is injective from \(A_t^m\) to \(A_{t+1}^m\). Hence decreasing precision never increases \(h(D)\). It also cannot increase the number of nonfree Smith factors of the restricted span, by truncating its invariant exponents. A package containing a prime ideal of residue-field size greater than \(T_0\) can be replaced by that single prime ideal at precision one, using the earlier exceptional-prime search. For other packages reduce exponents or remove places until no further removal of a prime-ideal factor preserves the strict product inequality. At most \(1+\lfloor\log_2 T_0\rfloor\) factors with multiplicity remain, and each \(t_j\le1+\lfloor\log_{N\mathfrak p_j}T_0\rfloor\). List the split primes of norm at most \(T_0\), their orientations and these exponent choices. Brute enumeration gives \(2^{O(\log^2(T_0+1))}\) packages. The joint length search applies to all of them. Its total cost is quasipolynomial when \(H_0\) is polynomial in the physical size and \(k\) is polylogarithmic. The direct pivot search can use the smaller width on eligible packages. A nontrivial congruence on a true child only requires one correct bounded lift; the product bound gives this for *every* candidate and is the reason fields can change across the hierarchy.

## Strict mixed-place control

The replay uses a constructed integer linear check with four grouped leaves. For \(p=211,227\), let \(T_p\) be the eight-row matrix whose first seven rows read \(x_{j+1}-2x_j\) and whose last row uses the binary digits of \(p\). Its determinant is \(\pm p\); the first seven rows always have rank seven. In each of two eight-coordinate blocks the input has column groups \(T_p,I_8\). One more coordinate sums the first \(T_p\) reading of both blocks. The domains of a \(T\) group are zero and its signed individual columns. An \(I\) group may contribute zero, a signed unit, or one of those signed \(T\) columns, all as choices in the identity coordinates. Every partial coefficient has magnitude at most four. Both exceptional primes exceed \(12\cdot4^2\).

Over \(E\), every whole-ground singleton group has cut width eight, both internal group-pair splits have width seven, and the central split has width one. At 211 the left internal width is six and at 227 the right internal width is six. The other internal width stays seven in each case. No single place gives both reductions because the only possible determinant divisors are 211 and 227, respectively. The global tree statement is also strict. At every single place some compulsory leaf cut has width eight, whereas using the places independently gives width seven for every leaf cut and width one at the central cut.

The root pass used 251 and nine bounded targets. After switching to 211 and 227 at the internal nodes, 306 actual leaf proposals gave 173 compatible assignments, with five different shared-coordinate values, four of them nonzero. A separate scan of all 314,721 assignments agreed. An independent test compared the balanced-cut implication search with every partition on 40 small matrices, including rejection at the preceding width. These experiments validate mixing and acquisition on finite checks; the four grouped leaves were constructed independently of a native lattice. Run `python3 experiments/mixed_place_separators.py`. [Executable](../code/experiments/mixed_place_separators.py)

The same command checks socle-coordinate injectivity, monotonicity from precision one to two and the free-projection bound on 124 cuts over \(\mathbb Z/9\). The true and projected widths differ on 78 of them. For \(a,b\in[-2,2]\), the selected places over 11 and 19 give only 11 and 17 distinct residues separately; together they distinguish all 25 elements \(a+b\sqrt{-2}\).

The terminal-seed implementation also finds the exact least balanced length on four grouped instances over simultaneous moduli 9 and 121 with an extra crossing-link term. Each full image at each place has length three with a nonfree factor. The discovered widths were 5, 3, 5 and 4. The code uses lazy Smith length oracles and the bounded-range minimization above. Across increasing width trials it made 9,272 pinned minimum cache misses, including conflicting pins, and 6,245 projected iterations. An independent scan of all cuts checked each minimum after discovery.
