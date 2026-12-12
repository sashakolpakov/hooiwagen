# A correlated half-field cost at an exponential odd index

Let \(n=8e\ge64\) be dyadic, \(d=n/2\), \(K=\mathbb Q(\zeta_{2n})\), \(E=\mathbb Q(\eta)\) with \(\eta=\zeta_{2n}^2\), and \(R=O_K\). Put \(\theta=\eta^e=\zeta_8\), \(F=\mathbb Q(\theta)\), \(h=1-\theta\) and \(k=\log_2 e\). Use the positive lower weight
\[
    \alpha=|4+\theta|^2\prod_{j=0}^{k-1}|32+\eta^{2^j}|^2.
\]
In either field the squared norm is the normalized trace with this weight. At the top the coordinates \(x+\zeta y\), \(x,y\in E\), have cost \(q_E(x)+q_E(y)\). The normalization is a consequence of the relative trace. Set \(s=1025^k\).

For \(L=(h+\zeta)R\) the true minimum is \(43s\) and all its \(2n\) words are the signed rotations of \(h+\zeta\). They all have two nonzero lower coordinates. The two separate image minima in these coordinates give only \(34s\). The common odd quotient has order exponential in \(n\). The following proof uses its defining congruence and the lower first and second shells. The earlier bounded-radius binomial algorithms also apply to its lower metric. [All-depth binomial lists](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md) · [Residue-support and lower-packet tests](SOCLE_DISTANCE_TESTS_ON_RECOVERED_PACKET_IDEALS.md)

## Two lower shells and a bounded list

In \(O_F\) the first and second distinct grades for \(|4+\theta|^2\) are \(17\) and \(26\). The words are respectively the signed powers of \(\theta\) and those powers times \(h\). The smallest embedding weight is \(17-4\sqrt2\), so through grade \(26\) the ordinary coefficient squared norm is at most two. The signed roots cost \(17\). For two distinct signed monomials, only adjacent positions on the negacyclic four-cycle interact. Exactly the differences of adjacent powers attain \(34-8=26\).

At any following doubling, division by \(1025\) leaves the old grade on a single occupied child. The normalized cost for two children is at least \(\rho=961/1025\) times the sum of their previous grades, by \(|32+z|^2\ge31^2\) on the unit circle and the orthogonal lower splitting. Since \(2\rho\cdot17>26\), induction gives lower grades \(\mu=17s\), \(\nu=26s\), with respective \(O_E\)-root orbits of \(1,h\).

A lower vector of grade at most \(43s\) has at most two nonzero coefficients in its expansion \(\sum_{j<e}a_j\eta^j\) over \(O_F\). Before the first branching node all normalizations preserve the grade. If at least three coefficients survive, one of its two children costs at least \(2\rho\cdot17\) in base units and the other at least \(17\). This gives at least \(17\rho(1+2\rho)>43\). For two coefficients the price in base units is at least \(\rho\) times their two base grades, since there is a single branching level on their paths. Each surviving coefficient has ordinary squared norm at most \(43/(\rho(17-4\sqrt2))<5\), hence house at most four by Cauchy–Schwarz. Enumeration of these lower vectors, including all failed tests, costs \(O(d^2)\) times polynomial written-bit work.

## Using the joint odd quotient

The scalar \(h+\zeta\) is a dyadic unit, so its ideal index is odd. Both coordinate images of \(L\) equal \(O_E\). Indeed multiplication by \(h+\zeta\) sends \((x,y)\) to \((hx+\eta y,x+hy)\). The pure lower intersection is \(A=(h^2-\eta)O_E\) by the same formula. In \(O_E/A\), evaluation at \(\eta=h^2\) gives the quotient \(O_F/(h^{2e}-\theta)\) because \(O_E=O_F[\eta]\) with relation \(\eta^e=\theta\). The upper quotient has the same order, by evaluation at \(\zeta=-h\). Its norm is comparable to \((2+\sqrt2)^{2e}\) by the two expanding and two contracting conjugates of \(h^2\).

No nonzero member of \(A\) has grade at most \(43s\). Rotate an alleged word by a power of \(\eta\) across the longer cyclic gap in its support. Its two possible positions are now \(0,j\), \(j\le e/2\), and the surviving coefficients still have house at most four. Its evaluation \(a_0+a_j h^{2j}\), with the second term absent for a singleton, is divisible by \(h^{2e}-\theta\). At the two expanding embeddings the quotient has absolute value at most \(4/((2+\sqrt2)^{e/2}-1)\). At the other two it has absolute value at most \(8/(1-(2-\sqrt2)^e)\). Its absolute field norm is therefore at most
\[
     \left(\frac{32}{((2+\sqrt2)^{e/2}-1)(1-(2-\sqrt2)^e)}\right)^2<1
\]
for \(e\ge8\). The quotient is an algebraic integer and must vanish. A singleton cannot do so. In the two-term case \(a_0\) is then divisible by \(h^2=(1+i)(1-\sqrt2)\), and \(1-\sqrt2\) is a unit. Its base grade is at least \(2\cdot17\). The other nonzero coefficient costs at least \(17\); their normalized grade exceeds \(43\) since \(51\rho>43\).

In a mixed vector through \(43s\), the two coordinates are either both firsts or a first and a second. Two firsts give a root multiple of \(1+\zeta\omega\) with \(\omega\in\mu(E)\). This element has support only at the dyadic prime as an ideal, since \(\zeta\omega\) is a primitive \(2n\)-th root. It cannot lie in the proper odd ideal \(L\). For one second and one first, write \(h\omega_1+\zeta\omega_2\). Reducing \(\zeta=-h\) gives \(h(\omega_1-\omega_2)\). Any nonzero difference of two \(2\)-power roots, as well as \(h\), has no odd prime divisor. Thus \(\omega_1=\omega_2\); conversely every such word belongs to \(L\). Rotating by \(\zeta\) handles the reversed order and gives all ties. This proves the stated grade and count.

This computation can be used as a threshold test on an arbitrary written odd-index upper ideal \(L'\subseteq R\) with the displayed metric. Determine \(L'\cap E\) by HNF and test the complete polynomial lower list from the preceding section. For mixed candidates use the two certified lower shells and exact \(L'\)-membership. The test returns all actual words through \(43s\) in polynomial bit time and may return an empty list. Its price is independent of the numerical quotient order. The quotient-norm argument above proves in advance the answer for the displayed \(L\).

## Nonprincipal inputs and normalized grade

More generally use \(L'=(h+\zeta)\mathfrak D^{-1}\) for any integral upper ideal \(\mathfrak D\). Compute \(\mathfrak D=(h+\zeta)(L')^{-1}\) from the written ideal and verify integrality. At every embedding \(|h+\zeta|>1/5\) because \(|h|\) is one of \(\sqrt{2\pm\sqrt2}\). A through-\(43s\) word \(z=(h+\zeta)u\) therefore has unweighted coefficient grade
\[
               q_0(u)<100(1025/961)^k .
\]
The denominator of \(u\) divides \(\mathfrak D\). By the sharp denominator-energy inequality, if \(400(1025/961)^k\log_2 N\mathfrak D<n\), every such \(u\) is integral. A deterministic sufficient test uses the integer bit-length of \(N\mathfrak D>1\) in place of its logarithm; \(\mathfrak D=R\) needs no test. The entire small ball is then identical to that of \(L\). Both coordinate images contain \(O_E\), so their separate minima still sum to at most \(34s\). [Sharp denominator-energy inequality](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

For example choose a degree-one \(\mathfrak D\) over an odd completely split prime \(p\le n^C\) at a sufficiently large absolute \(C\). Effective Linnik and a polynomial numerical scan supply such a prime; the inequality holds for sufficiently large \(n\). The class of \(\mathfrak D^{-1}\) has trivial Galois stabilizer by the established norm-one denominator test for a single small split prime. These examples are nonprincipal and outside all proper subfield extension classes. [Prime supply and nonextension proof](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#constructing-strict-inputs-and-measuring-their-minima)

Finally \(g(L)=(\det\operatorname{Gram}(L))^{1/n}\) is comparable to \(1024^k\). Each doubled-level factor at degree \(m\) contributes \((32^m+1)^{2/m}\) to the squared determinant scale. Their product divided by \(1024^k\) is bounded above and below by absolute constants. The base weight and \(|N(h+\zeta)|^{2/n}\) also contribute bounded positive factors. The polynomial-prime version divides \(g(L)\) by \(p^{2/n}\). Thus the normalized minimum grows as \((1025/1024)^k\) up to bounded factors. This is a weighted family; the earlier generic projection obstruction uses a distinct uniform population of canonical selfdual classes.

In an exact check at \(n=64\), the odd index was \(334325249\). The lower support enumeration gave \(3968\) nonzero words through the stated cap and \(64\) on each of the first two shells. Residues in \(O_F/(h^{16}-\theta)\) gave zero pure hits, zero two-first hits, and \(128\) mixed hits at the minimum \(46\,306\,296\,875\).
