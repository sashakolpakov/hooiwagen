# Minimizing a signed cycle with unknown endpoint values

Alexander Kolpakov

Let \(a,b\) be integer rows on \(\mathbb Z^D\). We minimize \(\sum_i\|w_i\|^2\) over nonzero integral site words with \(aw_i=bw_{i-1}\), taking \(w_{-1}=-w_{n-1}\). In the [monic kernel](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md) we have \(a=-(\gamma,c)\) and \(b=e_1^{\mathsf T}\). For any \(t\ge0\) we can compute the **least cost among words with at most \(t\) distinct nonzero boundary magnitudes \(|bw_i|\)** and return a word, or certify the set empty. The numerical magnitudes, sites, and multiplicities are unknown. At fixed \(D\) the bit cost is
\[
                 2^{O_D(t\log(2+t))}\operatorname{poly}(n,\beta).
                 \tag{1}
\]
The integer variables for each endpoint are shared by every site at which it occurs.

## Joint optimization for a signed directed graph

Use \(V\le t+1\) vertices, one per used nonzero magnitude, and optionally one for zero. A site makes an edge from \(|aw_i|\) to \(|bw_i|\). If both endpoints are nonzero, also record \(\delta=\operatorname{sign}((aw_i)(bw_i))\). An edge meeting zero needs only one type. A representative \(y_e\in\mathbb Z^D\) for an edge \(u\to v\) satisfies
\[
               a y_e=\alpha_u,\qquad b y_e=\delta_e\alpha_v,
               \tag{2}
\]
where the formal zero has value zero, and \(\delta_e=1\) on edges meeting zero. Normalize an actual record by its sign, using the nonzero endpoint if only one is nonzero.

Positive integer multiplicities \(m_e\) sum to \(n\). Indegree equals outdegree and the undirected support on the used vertices is connected. When there is no formal zero vertex, require \(\prod_e\delta_e^{m_e}=-1\). These conditions turn every integer solution of (2) into a physical word. Take an Euler circuit. Multiply successive records by signs so adjacent readings agree. On a circuit avoiding formal zero the sign product gives the negative seam. Otherwise start at formal zero and restart signs at each visit there; both readings at the seam vanish. This remains valid if the computed \(\alpha\)'s coincide, vanish, or are negative.

For fixed multiplicities minimize \(\sum_e m_e\|y_e\|^2\) over nonzero integral record tuples in (2). Each \(\alpha\) is determined by the records on its incident edges. Eliminating these heights gives a lattice by integer HNF of rank at most \(D\) times the number of types. A zero-dimensional section contributes no word. Otherwise use exact ordinary SVP with this positive Gram. An integral Euclidean implementation repeats each record \(m_e\) times, preserving the rank and using \(O(nD)\) physical coordinates. [Exact Euclidean SVP](https://doi.org/10.1137/100811970)

In a shortest constrained word with a nonzero boundary, all occurrences of a type can use one least-cost representative at the actual endpoints. Substitution preserves the nonzero boundary and all compatibilities. Zero-to-zero occurrences can use zero. Also compare the pure sector by placing a shortest nonzero vector of \(\ker_{\mathbb Z}(a,b)\) on one site, if it exists. This handles \(t=0\) and avoids charging a pure record \(n\) times.

## At most linearly many edge types suffice

Fix the true labels and representatives of a constrained optimum with some nonzero boundary. Keep its edge types available and reserve one copy of each edge in a weak spanning tree on the \(V\) vertices. Vary all multiplicities subject to the reserved lower bounds, nonnegativity, degree balance, total length, and the sign parity if required. Every such flow gives a physical word by the same Euler construction. When the tree is empty and \(V=1\), the length still forces that vertex to occur. The objective is linear for the fixed representatives. It attains its minimum at a vertex of the convex hull of the finitely many **integral** feasible flows.

Suppose \(L=16V\) distinct edge types are strictly above their reserved lower bounds at such a vertex. For every subset record its incidence sum, its size and the parity of its negative edges. Incidence sums have \(\ell_1\) norm at most \(2L\) in \(\mathbb Z^V\); there are at most \(2^V\binom{2L+V}{V}\) possibilities by stars and bars. There are at most \(2(L+1)\) choices for the remaining data. With \(L=16V\) this product is at most \(2(16V+1)(66e)^V<2^{16V}\). Two different subsets agree. Adding and subtracting the difference of their indicators gives two different feasible integral flows with the same midpoint, contradicting the vertex property. Including the tree, fewer than \(17V\) distinct types suffice. This sparsification lets the algorithm enumerate just \(O(t)\) edges from \(O(t^2)\) signed possibilities.

## Multiplicities without a numerical search

For each such connected support guess each positive multiplicity modulo two. Write \(m_e=m^0_e+2j_e\) where \(m^0_e\) is one or two and \(j_e\ge0\). Reject the wrong parity or inconsistent totals. Degree balance and length leave \(A j=q\), with \(A\) the directed incidence matrix followed by one row of ones. Delete a redundant incidence row. Every square minor has absolute value at most \(V\): incidence minors are \(0,\pm1\), and expansion along the extra row has at most \(V\) terms. Loops and signed parallel edges satisfy the same estimate.

At any integer-hull vertex, the columns with \(j_e\ge V\) are independent. A minimal dependence would have a nonzero integral circuit with coefficients of magnitude at most \(V\), using its signed maximal minors; a zero column can be treated separately. Both signs of this circuit would preserve nonnegativity and the constraints. Enumerate the set of large columns, and the \(0,\ldots,V-1\) values on all others. Linear independence determines the remaining counts by one rational linear solve. Test integrality and feasibility. The list includes a minimizing vertex for every fixed choice of the physical representatives. Reserving positivity on the support in this second step preserves its connectivity.

There are \((V+1)^{O(V)}\) sparse supports, parities and assignments of small counts in total, and each SVP has rank \(O(DV)\). Arithmetic on counts uses \(O(\log(n+1))\) bits per entry; expanding the resulting circuit takes polynomial time in \(n,D,\beta\). This proves (1) for minimum and witness. The method can return a different multiplicity or local tie from the one used to prove the bound.

## A certified stopping rule on an unrestricted input

For the monic row with \(c\ne0\), put \(\omega=1+(|\gamma|-1)^2/\|c\|^2\). The signed shift is isometric. Hence \(\|(X+\gamma)x\|\ge ||\gamma|-1|\,\|x\|\), and the row and Cauchy–Schwarz give total grade at least \(\omega\|x\|^2\). A cycle with \(j\) distinct nonzero magnitudes therefore costs at least \(\omega\sum_{i=1}^j i^2\). If \(c=0\), the first track vanishes since \(X+\gamma\) is invertible over the rationals, and the pure sector suffices. A separate input-dependent bound uses
\[
 d(u)=\min\{(\|v\|^2+\|w\|^2)/2:\ av=bw=u,\quad v,w\in\mathbb Z^D\}.
\]
An unattainable \(u\) has infinite price. On each actual nonzero magnitude choose a site entering it and a site leaving it. Distinct magnitudes do not repeat a site on either side, and signs may be changed when pricing either site. Thus the sum of their \(d(u)\)'s is a lower bound. Let \(L_j\) be the sum of the \(j\) smallest finite prices on distinct positive \(u\), or infinity if fewer exist. Use the maximum of this bound and the weighted sum of squares.

These prices can be acquired without scanning the numerical labels. Fix a public feasible upper bound \(B\) on the first grade. Each magnitude on a word through \(B\) has \(d(u)\le B\). Restrict positive readings to \(1,\dots,\lfloor\|b\|\sqrt{2B}\rfloor\). On a named interval minimize the cost of \(v,w\) with common reading there and squared cost at most \(2B\), using bisection and fixed-dimensional convex integer feasibility. Split the minimizing interval at the returned reading, keeping all unreported intervals in a queue ordered by their actual minima. The first \(j\) values take \(O(j+1)\) such interval optimizations. On exhaustion, further values can be treated as infinite solely for decisions through \(B\).

Run the pattern search at increasing \(t\). If its finite answer \(B_t\le B\) is no greater than the lower bound for \(t+1\) distinct magnitudes, it is a global minimum. At \(t=n\), no other patterns exist. Using just the weighted sum of squares gives the unconditional alternative
\[
        2^{O_D(T\log(2+T))}\operatorname{poly}(n,\beta),\qquad
        T=\min(n,\ 1+\lfloor(3\mu/\omega)^{1/3}\rfloor)
\]
at the true squared minimum \(\mu\), without supplying it. In particular this gives the requested quasipolynomial bound whenever \(T\log(2+T)=O_D(\log^2 n)\). For a threshold decision, a feasible returned word answers YES. Excluding all omitted patterns on a closed threshold requires the lower bound to be strictly greater than that threshold.

## The endpoints on the unrestricted reduction

On the [cyclic numerator](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#a-rotation-preserving-every-numerator-grade), every first-track coefficient reduces modulo the odd modulus \(m\) to \(a\xi^i\), where \(\xi^n=-1\bmod m\). All other tracks reduce to specified unit multiples of the first. If the parameter \(a\) vanishes, every coefficient is divisible by \(m\). Every nonzero numerator word of grade below \(m^2\) therefore has nonzero parameter. Set \(m'=m/\gcd(a,m)>1\). Modulo \(m'\), the order of \(\xi\) divides \(2n\) and does not divide \(n\). Since \(n\) is dyadic, its order is exactly \(2n\). No two of the first \(n\) powers agree up to sign, and none times \(a\) is zero modulo \(m\). Thus the first track uses **exactly \(n\) distinct nonzero absolute integer values**.

Write \(L=\alpha m^2\) for the monic reduction's cap. Its closed ball has exact inverse on the numerator, with grades multiplied by \(\alpha\). The numerator's first-track axis \(m e_0\), with other original tracks zero, lifts to grade \(L\) and has one nonzero boundary magnitude. For **every** \(1\le t<n\) the restricted optimum is consequently **exactly \(L\)**. The [all-input conversion](SAME_RANK_CYCLIC_CUBE.md#recovering-the-original-shortest-word) places the source winner strictly below the axis cap. Thus searching smaller endpoint alphabets can recover the public axis on these instances, while every improvement requires all \(n\) endpoint magnitudes. The calculation only measures this restriction on physical words. An arithmetic description of a long orbit can still be very short.

## Exact small checks

The [Euler-pattern replay](../../experiments/monic_euler_patterns.py) compares pattern-lattice minimization with a separate finite search over physical coordinates and local lifts. It examined 83 patterns across four rows, reconstructing 256 minimizing pattern assignments. For \(n=4,\ \gamma=-3,\ c=(1,6)\), the restricted minima for \(t=0,1,2\) were \(37,9,8\). Eight assignments merged nominal labels at a common nonzero magnitude, and 85 used negative nominal heights. Two length-32 flow examples had 64 and 56 feasible multiplicity vectors. Exact plane hulls gave three and four vertices respectively, all retained by the independent-large-column test. The sparsity bound for general support sizes is proved by the subset argument above.
