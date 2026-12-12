# Conductor descent with at most one additional rank per level

Let the ring degree be \(n\), the initial ring rank \(r\), and the input bit length \(S_{\rm in}\). One deterministic classical recursion for exact SVP uses only **rank-one and rank-two modules after its first edge**. Its width parameter \(W\) counts directions in two-coordinate projections. Another recursion uses residuals in \(k\) coordinates at a current rank \(k\) and has leaf dimension at most \(2(r+\lceil\log_2 n\rceil)\). Its time bound is

\[
 \operatorname{QP}_r(S_{\rm in})\,(1+\Lambda)^{O(\log(2n))}.
\]

Here \(\Lambda\) counts **rational lower-field lines containing an actual bounded-energy residual** at the widest node of the exhaustive decision tree rooted at the coefficient lattice's own minimum, including auxiliary searches. All witnesses and decision tests are accounted for. The number of points on a given line, the order of the gluing quotient and the numerical determinant heights do not occur in this bound. A separate algorithm below uses canonical filtrations when a determinant bound is favorable.

## Searching the actual residual directions

First use the [single coefficient-norm reduction](COEFFICIENT_REDUCTION.md). Throughout the recursion \(L\subseteq R^A\) has the standard coefficient norm, with true ring rank \(k\), which can be smaller than the ambient number of coordinates \(A\). The search asks for \(x\in L\setminus L_0\) with \(q(x)\le B\). Ordinary SVP starts with \(L_0=0\). Auxiliary calls may also have one invariant sublattice of index two as \(L_0\). Equality \(L=L_0\) gives an immediate NO.

**One conductor edge.** Write \(R=\mathcal O_F\oplus\zeta\mathcal O_F\), where \(\eta=\zeta^2\), \(m=[F:\mathbb Q]\) and \(Jx=\zeta x\). Choose \(k\) ambient coordinates whose joint projection is an isomorphism on the parent rational field span. Such pivot coordinates are found by field-linear elimination. For a selected coordinate \(x_i=a_i+\zeta b_i\), let \(Dx=(b_i)_i\in\mathcal O_F^k\), and set \(P=D(L)\). This is a full rank-\(k\) child module. In the selected coordinates \(D(Jx)=(a_i)_i\), so

\[
 \|Dx\|^2+\|D(Jx)\|^2\le q(x).
\]

Set \(T=\lfloor B/2\rfloor\). At least one of \(x,Jx\) has residual energy at most \(T\). Both are outside \(L_0\) whenever one is, since \(L_0\) is stable under \(J\) and its inverse. For residual zero search \(\ker D\cap L\). For nonzero residuals, list the distinct \(F\)-lines containing a vector \(0\ne y\in P\) of energy at most \(T\). For each line search \(L\cap D^{-1}(Fy)\), with the original energy and the intersection with the inherited \(L_0\). The dimensions over \(F\) are \(k\) and \(k+1\), respectively. Every YES returns an original vector, and the list covers a rotation of every eligible witness. When \(k=1\) the sole possible nonzero direction is \(F\) itself, so one may immediately restrict scalars on the entire input. When \(T=0\), the kernel suffices.

**The local list uses the same algorithm at smaller degree.** Write \(\pi=1-\eta\) and \(O=\mathcal O_F\). For each nonzero feasible residual let \(a\) be the largest integer with \(y\in\pi^a O^k\). Some nonzero coordinate has absolute field norm at least \(2^a\) and at most \(T^{m/2}\), by arithmetic-geometric mean in the normalized coefficient metric. Loop over \(0\le a\le\lfloor\log_2(T^{m/2})\rfloor\) when \(T\ge1\). The divided vector \(y/\pi^a\) has a unit coordinate at \(\pi\).

At depth \(j\ge1\), a prefix is a free direct-summand line \(\ell\subseteq (O/\pi^j)^k\). Let \(\widetilde\ell\) denote its inverse image in \(O^k\). Test a prefix by the recursive bounded search at degree \(m\), threshold \(T\), on

\[
 M=P\cap\pi^a\widetilde\ell,\qquad
 M_0=M\cap\pi^{a+1}O^k.
\]

The quotient \(M/M_0\) injects into the one-dimensional reduction of \(\ell\) over \(\mathbb F_2\). Its order is one or two. A YES therefore gives an actual short \(y\) of **exact valuation** \(a\) whose divided residue generates \(\ell\). This excludes the imprimitive points that otherwise pass every prefix test. A probe receives this single new flag. A main child receives only the inherited flag. Both types of calls halve the field degree.

Start with the \(2^k-1\) lines modulo \(\pi\); extend each positive prefix by its \(2^{k-1}\) lifts at the next digit. These counts follow by normalizing the first unit coordinate to one and lifting each remaining coordinate by one binary digit. At fixed \(a,j\), two integral primitive local generators on the same rational \(F\)-line differ by a unit in \(O_{(\pi)}\), so they give the same prefix. Consequently the number of positive prefixes at that level is at most the number of cheap **directions**, regardless of the number of cheap multiples.

Stop at the first \(j\) with \(2^j>(2m\max(1,T))^m\). Two feasible vectors \(y,z\) on the same terminal prefix have all \(2\times2\) coordinate minors in \(\pi^j O\). Each embedding of each coordinate has modulus at most \(\sqrt{mT}\), so a nonzero minor has absolute norm at most \((2mT)^m\). Divisibility would make that norm at least \(2^j\). Thus all minors vanish and \(Fy=Fz\). Keep one returned witness per terminal prefix and deduplicate its rational line across valuations. This proves both completeness and soundness of the list using only lower-degree calls.

**Total cost.** Let \(D\) be the original coefficient ambient integer dimension. Regrouping and selecting ambient coordinates never increases it. The valuation count and the digit depth are \(O(m\log(2m(B+2)))\). With \(\Lambda_v\) cheap directions at a node, the total number of child calls, counting every failed probe, is bounded by

\[
 2^{O(k)}\operatorname{poly}(D,\log(B+2))(1+\Lambda_v).
\]

Thresholds never increase down a path. Module presentations have controlled bit length even when unsuccessful prefixes are numerous. Build a prefix lattice directly as \(\pi^a(Ov_\ell+\pi^j O^k)\) before intersecting with \(P\), using a binary \(\pi\)-adic lift \(v_\ell\). These entries have \(O(a+j+\log(2m))\) bits. A main child uses the equations \(y_i(Dx)_h-y_h(Dx)_i=0\) for one \(y_i\ne0\), with \(\|y\|^2\le T\). A constant number of integer projection, kernel and HNF intersection operations computes each new module and its flag. Determinant bounds for matrices of dimension \(\operatorname{poly}(D)\) give \(H_{\rm child}\le D^{O(1)}(H_{\rm parent}+\log(B+2)+1)\) for coefficient bit length \(H\). For example, pivot on a nonsingular minor of an integer system. The admissible free coordinates in its kernel contain the minor's determinant times the full free-coordinate lattice. An HNF there followed by Cramer's rule bounds the entire kernel basis. Intersections use one such kernel. Building each prefix directly avoids any such factor per digit. Across the entire conductor depth the resulting heights are at most \(D^{O(\log(2n))}\operatorname{poly}(S_{\rm in})\).

At degree one or two, use bounded integer quadratic feasibility. For \(L_0=0\) split into the signed nonzero-coordinate cases. For index two, compute a coset representative and a basis of \(L_0\), substitute the one eligible coset, and solve the integral inequality \(q<B+1\). A coordinate bound follows from the inverse positive Gram matrix and the known offset. Dimension \(d\) costs \(2^{O(d\log(d+2))}\) times polynomial bit work. Multiplying the displayed branching bound over at most \(\lceil\log_2 n\rceil\) levels gives the stated total time. In particular this is a classical quasipolynomial algorithm whenever all the local direction counts are quasipolynomial in \(S_{\rm in}\). [Bounded integer optimization](https://arxiv.org/abs/1006.4661)

**Charging the unknown minimum.** Fix canonical column HNFs in the ambient coordinates, a fixed ordering for pivot coordinates and local digits, and deduplicate main children by rational span. Define the exhaustive tree at a root threshold by including every kernel child, every direction with a bounded witness, and every probe needed to build the complete list, even when a decision could return early. At rank one one may include the kernel and the whole lower-field child at every positive projected threshold. A computation at \(B'\le B\) embeds node by node into this tree at \(B\), with smaller or equal thresholds. Indeed valuation ranges and terminal depths grow with \(T\). The same local prefix modules are tested through the smaller depth because every positive smaller-threshold prefix stays positive. Every smaller-threshold rational direction still occurs when the larger search reaches its terminal depth. Its child and flag are identical after canonicalization, independently of which witness identified the line. Induction on degree proves the claimed inclusion for the probe calls as well.

Let \(\mu\) be the unknown coefficient minimum and \(U\) the energy of any known nonzero vector. Run binary searches in \([1,U]\) with doubling **bit-operation** budgets per decision. A completed NO advances the lower endpoint. A completed YES or timeout lowers the upper endpoint. Accept a proposed integer \(b\) only after obtaining an actual witness at \(b\) and a completed NO at \(b-1\). Once the budget covers all decisions at \(B'\le\mu\), the search finds \(\mu\): above it a completed answer is YES and a timeout moves the same endpoint. No monotonicity of the timeout event is needed. The exhaustive tree at \(\mu\) bounds the necessary budget by the preceding inclusion. The geometric budget sum and \(O(\log(2U))\) decisions per search give the bound at the top of this note. In particular it charges neither a tree at a large initial upper bound nor any unverified timeout as a proof of optimality.

**Why joint energy still matters.** Take \(n=4m\), \(f=b+\zeta+\zeta^2\), \(L=fR\), and \(b=\lfloor n^{1/4}\rfloor\ge8\). Its minimum is \(B=b^2+2\), attained only at the signed monomial multiples of \(f\). Indeed every nonmonomial nonzero multiplier has squared coefficient norm at least two, and multiplication by \(f\) has smallest singular value at least \(b-2\), with \(2(b-2)^2>B\). After one plain restriction the second edge takes \(D(x)=(x_2,x_3)\) in the decomposition \(x=\sum_{i=0}^3\zeta^i x_i\) over \(F=\mathbb Q(\zeta^4)\). The residual image is \(O^2\). In the product \(fz\), the coefficients \(z_0,z_1\) contribute \((z_0+z_1,z_1)\) to these two coordinates, a unimodular minor. At the true minimum, \((1,w)\) is locally feasible for every sum \(w\) of \(h=\lfloor B/2\rfloor-1\) distinct power-basis monomials. This gives \(\binom{m}{h}\) rational directions. The global minimum orbit has at most **four** projected nonzero \(F\)-lines since multiplication by \(\zeta^4\) preserves each such line. Thus a uniform bound needs a way to exploit the energy of extending a residual to the parent, or another constructor. This example concerns the specified projection and cost parameter.

### Keeping the original parity in the residual

For a supplied invariant parity \(f:L\to\mathbb F_2\), the projection can instead retain the parity of **every** lift, directly in the input metric. Choose \(e_1,\ldots,e_k\in L\) lifting a basis of \(L/(1-\zeta)L\). Their full scalar orbits generate a sublattice of odd index \(\Delta\). Indeed generation modulo \(1-\zeta\) implies generation modulo \(2\) by iteration, since \((1-\zeta)^{2m}O_K=2O_K\). The orbit matrix is invertible modulo two. Write

\[
 \Delta x=\sum_i e_i(A_i+\zeta B_i),\qquad D x=(A_i+B_i)_i\in O^k .
\]

The adjugate of the integer orbit matrix gives the coordinates. Then \(f(x)=g(Dx)\), where \(g(y)=\sum_i f(e_i)y_i(1)\bmod 2\). In particular every eligible \(y\) is already primitive at \(\pi\). Give \(P=D(L)\) the rational quotient Gram \(Q=(DG^{-1}D^{\mathsf T})^{-1}\) in coefficient coordinates. Minimizing over the real fiber proves \(Q(Dx)\le q(x)\). Search only the root residue lines with \(g=1\), with valuation zero and threshold \(B\) in \(Q\). Use \(g|_M\) on each probe and \(f\) restricted to each main child. There is no kernel child. This version charges only directions with the correct parity and \(Q(y)\le B\). The pivot version above has the smaller threshold \(B/2\) in its coefficient metric.

The same terminal and bit bounds hold with \(Z=m\lceil\sqrt{B\,\operatorname{tr}(Q^{-1})}\rceil\) bounding each embedding and \(2^j>(2Z^2)^m\). For the height estimate, compute powers of \(\pi\) in the reduced power basis before evaluating them in the integral scalar-action matrix. The bit length is then \(O(j+\operatorname{poly}(D)(H+1))\). For ordinary SVP one may initialize this parity version by testing the \(k\) coordinate parities on each \((1-\zeta)^aL/(1-\zeta)^{a+1}L\). The identity \((1-\zeta)^nL=2L\) and the original ellipsoid coordinate bound give polynomially many initial valuations. For a specified nonzero class in \(L/(1-\zeta)L\) of rank greater than one, first restrict to the preimage of its binary span. Its desired class is the unique odd class in that submodule. The unproved bound is still how many locally eligible directions need an integral lift test.

## Keeping all recursive ranks at one or two

Return to the coefficient model. At a rank-\(k\) node let \(c_1,\ldots,c_{2k}\) be **both** lower-field coefficients of each of the \(k\) pivot coordinates. Together they identify the rational parent span with \(F^{2k}\). Each pair of distinct coefficient coordinates satisfies \(\|c_p(x)\|^2+\|c_i(x)\|^2\le q(x)\).

1. Try each pivot \(p\in\{1,\ldots,2k\}\). For every \(i\ne p\), form the actual projected module \(P_{pi}=(c_p,c_i)(L)\subseteq O^2\). List its \(F\)-directions containing a nonzero pair \((u,v)\) of energy at most \(B\), using the valuation, prefix and terminal-minor procedure above with two coordinates. Each probe is a homogeneous lower-degree search on a **rank-two** module with a single parity exclusion. Omit the direction \(u=0\) from the ratio list. Keep a bounded pair as a representative of each ratio \(v/u\).
2. For a choice \((u_i,v_i)\) from every ratio list at this pivot, form the actual child

   \[
    L_{\boldsymbol w}=\{x\in L:u_i c_i(x)=v_i c_p(x)\ \text{for all }i\ne p\}.
   \]

   Its rational span is an \(F\)-line by independence of the \(2k\) coordinates. Search this **rank-one** child at \(B\) with the full parent energy and the restriction of the parent flag. These integral cross equations avoid dividing algebraic numbers in the lattice presentation.

Every eligible short \(x\) has \(c_p(x)\ne0\) for some \(p\). Its ratios appear in all the corresponding lists and its actual vector is in the resulting child. Conversely every returned vector satisfies the original lattice, energy and eligibility tests. The pair witnesses need not lift simultaneously. Their role is to specify a possible rational line; the last search checks the integral points on it.

Apply these same two steps inside **every** prefix probe and main search. Thus the rank bound holds for unsuccessful calls as well. Let \(W\) be the maximum number of bounded directions in any pair image in the exhaustive tree at the unknown coefficient minimum, counting also \(u=0\) during prefix enumeration. There are at most \(2k(1+W)^{2k-1}\) main-child calls at the initial node and at most \(4(1+W)^3\) at any later node. Prefix probes cost \(\operatorname{poly}(D,\log(B+2))(1+W)\) per pair. Every call halves the degree. The earlier height proof applies since all \(u_i,v_i\) are short and all equations are in actual coefficient coordinates. The nesting proof applies to each ratio list and to their Cartesian product. Consequently ordinary exact SVP has a **deterministic total** bound

\[
 \operatorname{QP}_r(S_{\rm in})\,
 (1+W)^{\,2r+3\lceil\log_2 n\rceil}.
\]

The computation uses fixed-dimensional integer optimization at its leaves once it has descended one edge. Its remaining cost is the search among short pair directions and their combinations. For a fixed rank-two input exhibiting this cost at its root, present the family \(L=fR\) above by restriction to \(\mathbb Z[\zeta^2]\), in its two coefficient coordinates. Both coordinates are pivots. The pair \((x_2,x_3)\) has image \(O^2\) and the same binomial lower bound already at the actual minimum. More generally a large marginal list can contain many ratios with no common short lift. Rank-two closure alone does not bound \(W\).

## Testing integral parent energy with one additional rank

For the earlier rank-\(k+1\) recursion with the parity projection \(D\), rational orthogonalization of an \(F\)-basis decomposes \(\ker D\) into \(k\) mutually orthogonal \(F\)-lines. Indeed the orthogonal complements of the successive rational \(F\)-spans are stable under the scalar isometry. Write \(z_i(x)\) for the projection onto line \(i\). Then \(q(x)=Q(Dx)+\sum_i q_i(z_i(x))\). For a prefix \(M\) and parity \(g(y)=1\), form the actual integral images \((y,z_i)=(Dx,z_i(x))\) of \(\{x\in L:Dx\in M\}\), imposing the parity on each image. On these images let \(h_i\) minimize \(Q(y)+q_i(z_i)\) and let \(b_i\) minimize \(Q(y)/k+q_i(z_i)\). If \(c(M)\) is the true integral parent minimum on the eligible prefix, then

\[
 \max\{\max_i h_i,\ \textstyle\sum_i b_i\}\ \le\ c(M)\
 \le\ \min_i(h_i+R_i^2),\qquad
 R_i^2=\tfrac14\sum_j\|v_{ij}^*\|^2 .
\]

Here \(v_{ij}^*\) are the Gram–Schmidt vectors of an integer basis of \(L\cap\ker(D,z_i)\). For the lower bound evaluate all terms at one eligible parent. For the upper bound take an integral lift of a minimizing pair and use nearest-plane rounding in its kernel toward the real minimum-energy lift. The pair fixes the parity. The Gram–Schmidt errors are at most one half per coordinate, which proves the bound and yields a checkable parent vector.

Each marginal query has rank \(k+1\) at half the field degree. At threshold \(B\) its value need only be resolved up to \(B\), using exact rational-grid decisions. These tests can discard a whole prefix or return a verified YES there. If the inequalities leave the threshold undecided, the complete search above remains available. A uniform bound would follow from controlling the number of unresolved prefixes at each depth, **including** those encountered while computing the marginal bounds. Different marginal minima may use incompatible integral representatives. We have no general estimate on how often that happens.

## An alternative listing bound from normalized determinants

Let \(P\) be a rank-\(s\) lattice over \(\mathcal O_F=\mathbb Z[\eta]\), where \(m=[F:\mathbb Q]\ge2\) is a power of two. Use a positive rational metric invariant under \(\eta\). Write \(\operatorname{nd}(A)=\operatorname{covol}(A)^{1/\operatorname{rk}_{\mathbb Z} A}\) and \(g=\operatorname{nd}_{\min}(P)\). A direction is a saturated line \(C=P\cap Fv\) with \(v\ne0\). We list every \(C\) with \(\operatorname{nd}(C)\le t\).

If \(t<g\), the list is empty. For \(s=1\), test \(P\) directly. Otherwise let

\[
 X=(t/g)^m,\qquad a=\min\{j\ge1:2^j>X^2\},\qquad \pi=1-\eta .
\]

Compute \(g\) from the first canonical filtration term. Rational squared thresholds permit exact comparisons by raising Gram determinants to integer powers. The ring \(\mathcal O_F/\pi^a\) is local of size \(2^a\). The projective module \(P/\pi^aP\) is free over that ring. Lift a basis modulo \(\pi\) using integer linear algebra. Nakayama's lemma and cardinality show these lifts form a basis modulo \(\pi^a\). A free direct-summand line has a generator whose first unit coordinate is one. Entries before that coordinate belong to the maximal ideal. Hence the number of branches is precisely

\[
 N(a,s)=(2^s-1)\,2^{(a-1)(s-1)} .
\]

For each such line, take its inverse image \(M\subset P\). Compute the first nonzero canonical filtration term of \(M\). When it has \(F\)-rank one, saturate its rational span in \(P\), test its determinant, and retain the line if it passes. Equal spans give one output.

**Completeness.** Fix an eligible \(C\), and let \(c=\operatorname{nd}(C)\). The quotient \(P/C\) is torsion-free and projective, so the reduction of \(C\) is a direct-summand line, including when its ideal class is nontrivial. On that branch \(M=C+\pi^aP\). The metric on \(M/C=\pi^a(P/C)\) is the restriction of the orthogonal quotient metric on \(P/C\).

Let \(Z\subseteq P/C\) realize its first canonical slope. Invariance under \(\eta\) gives \(d=\operatorname{rk}_{\mathbb Z}Z\ge m\). The inverse image of \(Z\) in \(P\) has covolume \(c^m\operatorname{nd}(Z)^d\). Since \(c\ge g\),

\[
 \operatorname{nd}_{\min}(P/C)=\operatorname{nd}(Z)
 \ge g(g/c)^{m/d}\ge g^2/c .
\]

Multiplication by \(\pi^a\) multiplies the covolume of every stable rank-\(j\) module by \(2^{aj}\). This scales the first canonical slope by \(2^{a/m}\). Indeed the minimizing canonical term is stable on either side, and one may compare its image or inverse image. Therefore

\[
 \operatorname{nd}_{\min}(M/C)
 \ge 2^{a/m}g^2/c>t .
\]

The first canonical term of \(M\) has normalized determinant at most \(c\), since \(C\subset M\). It is stable. If it meets \(C\) trivially, projection to \(M/C\) decreases covolume and forces its normalized determinant above \(t\). If it meets \(C\) nontrivially, saturation makes it contain \(C\). A proper extension of \(C\) then has normalized determinant strictly greater than \(c\) by the quotient formula. Thus the term is exactly \(C\).

## Applying the list at an edge

Write \(Jx=\zeta x\) in degree \(2m\). For an instance \(L\) of current rank \(k\), use the surjection \(D:L\to P\) of lower-field rank \(k\) and the verified metric bound

\[
 Q(Dx)+Q(DJx)\le\rho q(x).
\]

For example, the integral graph lift gives \(D(a,b)=a-Ub\). At squared threshold \(B\), take \(t^2=\rho B/2\). A feasible \(x\) or its rotation has residual \(y\) with \(Q(y)\le t^2\). If \(y=0\), search the kernel child of \(F\)-rank \(k\). Otherwise \(y,\eta y,\ldots,\eta^{m-1}y\) are independent over \(\mathbb Q\), each of length at most \(t\). Hadamard's bound and saturation give \(\operatorname{nd}(P\cap Fy)\le t\). For each listed \(C\), search \(L\cap D^{-1}(FC)\), a child of \(F\)-rank \(k+1\). Every feasible point is retained up to an energy-preserving rotation. Each returned child witness belongs to the original lattice. [Construction of the residual map](CONDUCTOR_GRAPH.md)

The depth is at most \(\log_2 n\). The maximum ring rank on a path is \(r+\log_2 n\). At degree one or two, bounded integer quadratic feasibility in dimension \(d\le2(r+\log_2 n)\) costs \(2^{O(d\log(d+2))}\operatorname{poly}(S_{\rm node})\). Exclude zero by splitting on one signed nonzero coordinate, use the integral threshold \(q<B+1\), and bound the coordinates by the ellipsoid. The algorithm returns a witness. [Hildebrand–Köppe, Theorem 1.1](https://arxiv.org/abs/1006.4661)

Let \(X_{\max}\) be the maximum \(X\) over the displayed lists with \(s\ge2,\ t\ge g\), or one if there are none. With \(k_*=r+\lceil\log_2 n\rceil\), the number of nodes and list branches over a decision tree is at most

\[
 \exp\!\big(O(k_*\log(2n)\log(2X_{\max}))\big).
\]

Each branch uses polynomial-bit module arithmetic and the released canonical-filtration algorithm of cost \(\exp(O((k_*^2\log(2n)+k_*^4)^2))\operatorname{poly}(S_{\rm node})\). Apply the canonical cutoff at \(B\) and refresh each retained child with LLL, as in the graph descent proof. This bounds physical basis lengths, coordinates in the original lattice and scalar-action bit lengths polynomially in the original bit length on a logarithmic scale. The lift, rational PSD bound and the local exponent \(a\) then have polynomial bit complexity. Give the \(j\)-th randomized call failure budget \(\delta/[j(j+1)]\), so the complete tree has failure probability at most \(\delta\). Ordinary exact SVP uses binary search on the original integer energy, with \(X_{\max}\) taken over all decision calls. [Filtration algorithm](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390) · [Child height control](CONDUCTOR_GRAPH.md)

Thus \(\log X_{\max}=\operatorname{polylog}(S_{\rm in})\) suffices for quasipolynomial **total** cost at fixed initial rank. The rank bound holds for every input. The remaining question is how to select directions at the original minimum when the certified determinant threshold includes too many of them. The formula for \(N(a,s)\) charges each inspected local direction, including branches that yield no child.

Lean checks the quotient-slope inequality in logarithmic coordinates, strict separation at the chosen modulus, and the decision equivalence for a covering list with an arbitrary rotation-invariant eligibility predicate. Lean also checks divisibility of the terminal minors and proportionality over a field. List construction, arithmetic complexity, and the complete recursion are proved on paper. [Lean statements](../formalization/ConductorDirections.lean)
