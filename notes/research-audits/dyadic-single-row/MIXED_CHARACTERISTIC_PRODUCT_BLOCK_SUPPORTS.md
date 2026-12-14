# Mixed-characteristic polynomial exclusions on product blocks

Alexander Kolpakov

Consider a product of \(D\) affine lattice blocks. Its cost is the sum of positive definite rational squared distances on the individual blocks. Test \(i\), for \(1\le i\le s\), excludes the coset \(b_i+H_i\) in the abelian value group of \(F_i\). Suppose \(F_i\) has mixed additive degree at most \(d_i\) on this product. Thus every \((d_i+1)\)-fold difference vanishes, including differences taken along distinct block directions. Write \(d=\max(\{0\}\cup\{d_i\})\) and \(a=\sum_i d_i\).

Choose any nearest point in each block. If an eligible tuple exists, **one actual optimum changes at most \(H(d,2^s)\) blocks** from these choices. The computable function \(H\) below is independent of the target groups, their characteristics and their exponents. With \(d,s\) fixed, enumerating the indicated supports and pricing the original constraints gives a deterministic algorithm polynomial in the block count and singly exponential in the maximum block rank. The degree-one bound \(2^s-1\) and the common-field bound \(\sum_i d_i\) have shorter direct proofs. [Affine product-block bound and sharp quadratic example](PRODUCT_BLOCK_FORBIDDEN_COSET_AUDIT.md) · [Common-field support and univariate affine-lattice pricing](PARITY_CVP_FOR_AFFORDABLE_AFFINE_HULLS.md)

## A bound for a Boolean corner

Among the optima choose \(v\) with the fewest changes, say \(m\). On each of those blocks choose either its baseline or its value in \(v\). Every proper reversion has weakly smaller cost and strictly smaller support. The only eligible vertex of the resulting Boolean cube is therefore \(\mathbf1\), even if some block costs tie.

Work in the quotient by \(H_i\) and translate \(F_i\) by \(-b_i\). On this finite cube the values generate a finitely generated abelian group. Choose a character \(\chi_i\) on that group with \(\chi_i(F_i(\mathbf1)-b_i)\ne1\). The structure theorem gives such a character for each nonzero element, including those with a nonzero free coordinate. The function
\[
             \prod_{i=1}^{s}\bigl(1-\chi_i(F_i(\epsilon)-b_i)\bigr)
\]
vanishes at every proper vertex and is nonzero at \(\mathbf1\). Its expansion is a sum of at most \(K=2^s\) terms \(c_\ell\exp(2\pi iP_\ell(\epsilon))\). Each \(P_\ell\) has a squarefree multilinear expansion over \(\mathbb R/\mathbb Z\) of degree at most \(d\). Indeed the coefficient of a set of variables is the alternating sum over its subcube at the origin. The character sends this sum to the corresponding sum of phases, and all coefficients above the mixed degree vanish. These characters are used only in the proof.

For a nonconstant phase of actual degree \(j\), its leading coefficient vector consists of all coefficients on \(j\)-subsets. Count the distinct nonzero leading vectors at that degree as \(w_j\). Set \(w_0=1\) if a constant term remains and \(w_0=0\) otherwise. Combine phases differing by constants when convenient and discard terms with zero coefficient. Order \(w=(w_d,\ldots,w_0)\) lexicographically, starting with the highest degree. This use of leading classes and lexicographic descent follows the polynomial exhaustion technique (PET). [Bergelson and Leibman, §§4.1–4.4](https://www2.math.ethz.ch/EMIS/journals/Annals/150_1/bergelson.pdf#page=24)

If \(m>0\), choose a phase of lowest degree \(\delta\), divide the entire function by its exponential and subtract the slice at \(\epsilon_m=0\) from the slice at \(\epsilon_m=1\). This gives another nonzero corner function, now on \(m-1\) variables and represented by at most \(2K\) terms. Its weight is strictly smaller. To check this, inspect degrees \(j>\delta\) downwards. Subtracting the pivot preserves the top vector of a degree-\(j\) phase. Both slices have the same degree-\(j\) coefficient vector, obtained by dropping the entries involving the last bit. If the count at this degree is preserved, all its original top vectors survived as distinct nonzero vectors, so every phase in those classes still has degree \(j\). None can enter a lower degree. Any loss or merger at the highest affected degree already gives strict descent. If no such loss occurs above \(\delta\), the pivot's entire leading class falls below \(\delta\) after division, and the other classes at that degree each contribute at most one top vector after slicing. When \(\delta=0\), the constant terms cancel between the two slices. Combining or canceling terms can only reduce the resulting counts.

Here is an explicit terminating recursion. For nonzero admissible \(w\) with \(|w|_1\le K\), let
\[
 L(w,K)=\max\bigl(\{0\}\cup
   \{1+L(v,2K):\ 0<|v|_1\le2K,\ v_0\le1,\ v<_{\rm lex}w\}\bigr).
\]
All entries are nonnegative integers. Set \(H(d,K)\) to the maximum of \(L(w,K)\) over admissible initial weights of length \(d+1\), taking zero for an empty maximum. Each node has finitely many successors and no infinite branch can decrease lexicographically in this fixed number of coordinates. The recursion therefore has finite depth and is computable. The slice argument gives \(m\le H(d,K)\). For \(d=0\), or with no tests, a feasible baseline already attains the optimum. Under degree one the direct subtraction of one exponential term at each step gives the stronger \(m\le K-1\). Under one test the mixed difference of its abelian-valued residue already gives \(m\le d\).

## Pricing the original blocks

Write \(b\) for the maximum ordinary block rank and \(\beta\) for the written bit size. Compute the baselines by exact CVP. Enumerate each subset of \(j\le\min(D,H(d,2^s))\) blocks, fixing the complement at baseline. On its rank-\(\le bj\) affine product choose one closest word in each class modulo \(2^a\) times its direction lattice. Evaluate the actual exclusions and cost on these words. The univariate coset-avoidance lemma shows that these representatives include an eligible optimum whenever the restricted problem is feasible. It uses only degree \(\le d_i\) on integer lines, as supplied by the mixed-degree hypothesis. One can impose a given cap throughout or minimize without one. Returning the cheapest actual eligible witness also handles ties and infeasible instances. [Univariate lemma, including arbitrary subgroup indices](PARITY_CVP_FOR_AFFORDABLE_AFFINE_HULLS.md#avoiding-several-polynomial-value-cosets) · [Deterministic exact Euclidean CVP](https://doi.org/10.1137/100811970)

With polynomial-bit predicate evaluation and membership in the written cosets, the cost for fixed degree and test count is
\[
 \left(D\,2^{O(b)}
       +\sum_{j=0}^{\min(D,H(d,2^s))}
          \binom Dj\,2^{O((1+a)bj)}\right)\operatorname{poly}(\beta).
\]
For variable parameters one may charge the recursion separately or cap the enumeration at all \(D\) blocks. Each residue coordinate has at most \(a+1\) bits. CVP and exact predicate evaluation are on the original rational data and these written representatives. One optimal support has been certified. Other ties can change more blocks.

The distinction between the two degree hypotheses matters. For example, the product of the \(D\) coordinate parities has degree at most one on each integer line as an \(\mathbb F_2\)-valued sequence, because every such sequence is periodic with period two. Its mixed Boolean degree is \(D\). Also, a restriction only to two fixed values in each block would say nothing about optimizing across all integer points of that block. Applying the algorithm to a coupled cyclotomic graph requires a product presentation and priced predicates covering a true minimum.

## One rational and one finite-field test

On a Boolean cube let \(f\) have rational degree \(\delta\) and \(g\) have degree \(D_f\) over \(\mathbb F_{p^a}\). If both can be nonzero together, some hit differs from any chosen baseline in at most
\[
                     K=(p-1)D_f(2^{\delta+1}-1)+\delta
\]
positions. Take a nearest hit and restrict to its changed positions. In deletion coordinates it is the sole hit at zero. Choose a prime-field linear reading \(h\) of \(g\) nonzero there. Given \(j\) disjoint blocks preserving \(h(0)\) on all their unions, use \((p-1)D_f2^j+1\) fresh variables to impose \(h(\mathbf1_A+y^{p-1})=h(0)\) for each old union \(A\). The origin solves these equations, and Chevalley–Warning gives another solution since the number of variables exceeds their total degree. Its nonzero support supplies the next block. More than \(K\) changed positions would produce \(\delta+1\) such blocks. On their unions \(f\) would be supported only at the origin, contradicting its degree.

This bound also gives actual representatives on an explicit acyclic graph with additive original-word outputs and a fixed signed additive price. Give ties a unique secondary order by summing distinct powers of two on the edges, and compute the cheapest path between every reachable pair of vertices. A cheapest passing path is a concatenation of these paths and at most \(K\) individual edges. To see this, scan up to the first prefix that differs from the cheapest path to its endpoint, mark its last edge, and restart there. Replacing any nonempty collection of the resulting noncanonical segments by their cheaper alternatives gives a genuine path with the same segment endpoints. On the Boolean cube of replacements only the original path passes. Enumerating the marked edges therefore preserves every cutoff and both tests with a single bank of at most \(\sum_{j\le\min(K,E)} E^j\) paths, including the empty choice. For \(V\) vertices, \(E\) edges and word dimension \(N\), the time is \((E+V+N)^{O(K+1)}\operatorname{poly}(\beta)\). At fixed \(p,\delta\), degree \(D_f=O(\log N)\) gives strict quasipolynomial time with polynomial bit-height dependence when \(E+V=N^{O(1)}\). Implicit letters require a separate priced compression.

On an independent uniform \(m\)-bit product, every nonempty common support has probability at least \(2^{-\min(K,m)}\). Repeatedly fixing the smaller nonempty side isolates one hit in at most \(\lfloor\log_2|\mathrm{support}|\rfloor\) fixes. The remaining face has dimension at most \(K\) by the same bound from the opposite corner. With independent biased bits the lower bound is the product of the \(\min(K,m)\) smallest one-bit atom probabilities, one minimum per coordinate. This follows by mixing fair coordinate faces about the modal baseline. Applied to a field-linear separator of an incomplete eligible row span, the bound pays for each sampled rank increase. Exact certification after sampling, or conditioning the law on a price cutoff, requires a separate argument.

A product of disjoint balanced cardinality slices also has a normalized bound. In group \(i\) fix \(t_i\) ones among \(2t_i\) bits. From a hit, match the ones to zeros uniformly and independently swap each matched pair with probability \(1/2\). Each matching gives a Boolean cube, so the hit probability after the swaps is at least \(\rho=2^{-\min(K,\sum_i t_i)}\). In one group a point reached by \(j\) swaps has probability \(2^{-t_i}/\binom{t_i}{j}\). Relative to the uniform slice law the squared row norm is therefore \(\binom{2t_i}{t_i}(t_i+1)/4^{t_i}\le t_i+1\). Cauchy–Schwarz on the product gives uniform density at least \(\rho^2/\prod_i(t_i+1)\). With a certified density \(u>0\) for every nonempty outside-span predicate, reversible record unranking and feature evaluation give bounded-error span acquisition in \(O((M+1)u^{-1/2}\log((M+1)/\varepsilon))\) evaluations at feature dimension \(M\) and total error \(\varepsilon\), including the last empty search. Every returned row is verified. [Boolean-slice matching construction](https://doi.org/10.4230/LIPIcs.ICALP.2025.11) · [Finite quantum search and end-to-end error](../../QUANTILE_JOIN.md)

## A sharper common-prime bound

Suppose the tests at the eligible corner admit separating homomorphisms into cyclic groups of orders \(p^{e_i}\) for a common prime \(p\). This holds for finite abelian \(p\)-group quotients. In the translated scalar image let \(a_i<e_i\) be the \(p\)-adic valuation of the nonzero value at \(\mathbf1\). Then
\[
                     m\le\sum_i d_i p^{a_i}
                          \le\sum_i d_i p^{e_i-1}.
\]
Lift the squarefree coefficients of the scalar value polynomial on the cube to integers, obtaining \(T_i\) of degree at most \(d_i\). The integer-valued polynomial \(\binom{T_i}{p^{a_i}}\) modulo \(p\) gives the digit in position \(a_i\). Indeed, modulo \(p\) it has period \(p^{a_i+1}\) as a function of \(T_i\), by Vandermonde's identity. On the nonnegative residues the digit identity follows by expanding \((1+Z)^{T_i}\) in base \(p\). Periodicity also covers negative lifts. The digit is nonzero at the corner and zero on each vertex forbidden by test \(i\).

As a rational polynomial this binomial has degree at most \(d_i p^{a_i}\). Its unique squarefree reduction on a Boolean cube has integral coefficients, since each coefficient is an alternating sum of integer values. Thus after reduction modulo \(p\), the product of the digit polynomials has Boolean degree at most \(\sum_i d_i p^{a_i}\). It is supported only at \(\mathbf1\) and is nonzero there. Its coefficient on the full monomial is nonzero, proving the bound. The exponent bounds \(e_i\) give an input-based support cutoff whenever supplied. A sharper cutoff using \(a_i\) requires a justified bound at a minimum.

## An exponential lower example with one prime

Fix a prime \(p\), let \(s\ge1\), and set \(m=p^s-1\). For \(W=\sum_{i=1}^m x_i\), test \(j\), \(0\le j<s\), requires
\[
 \prod_{r=0}^{p-2}\bigl(W-(p^j-1+r p^j)\bigr)
                           \ne0\pmod {p^{j(p-1)+1}} .
\]
Each test has mixed degree at most \(p-1\). Given the earlier successes, write \(W=p^j-1+p^j t\). The product is \(p^{j(p-1)}\prod_{r=0}^{p-2}(t-r)\), so the next test passes exactly when \(t\equiv p-1\bmod p\). By induction the conjunction accepts precisely \(W\equiv-1\bmod p^s\).

On \(\mathbb Z^m\) use independent squared costs \((x_i-(1-\varepsilon)/2)^2\), with \(\varepsilon=1/(m+1)\). Zero is the unique local nearest choice. Changing to one costs \(\varepsilon\) above baseline. Changing outside \(\{0,1\}\) costs at least \(2-\varepsilon\), with every other increment nonnegative. The all-one tuple is the only eligible Boolean word, at increment \(m\varepsilon<1\). It is the unique integral optimum and changes \(p^s-1\) blocks. Thus even one prime with varying exponents can force exponentially many changes at fixed degree. This example has a shared unit-coefficient sum and also admits the separate direct sum-congruence solver. [Shared-sum optimization](PRODUCT_BLOCK_FORBIDDEN_COSET_AUDIT.md#a-polynomial-bit-joint-solver-for-one-shared-sum)

The example also attains the minimum total degree for encoding its scalar equality on the entire integer line. More generally a conjunction accepting exactly \(W\equiv0\bmod l\), \(l\ge2\), needs and suffices to have total degree \(\sum_{p\mid l}v_p(l)(p-1)\). To verify the lower bound, apply the univariate lemma's root-ball construction at the accepted endpoint zero. All forbidden integers are covered by at most \(\sum d_i\) single prime-power residue classes, each omitting zero. A nonzero residue class modulo a prime power fixes the valuation and first nonzero digit at that prime. For each \(p\mid l\), \(h<v_p(l)\) with \(h\ge0\), and digit \(1\le c<p\), CRT gives a forbidden integer congruent to \(cp^h\bmod p^{h+1}\) and divisible by all the covering steps for other primes. Its covering class must be at \(p\) and have precisely this valuation and digit. Distinct triples need distinct classes. Conversely, excluding those \(cp^h\bmod p^{h+1}\) by individual linear tests attains the sum. Translation applies to any allowed residue. The lower bound uses the full integer domain. [Scalar equality degree and its univariate root-ball argument](PARITY_CVP_FOR_AFFORDABLE_AFFINE_HULLS.md#avoiding-several-polynomial-value-cosets)
