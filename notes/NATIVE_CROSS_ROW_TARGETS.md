# What a lifted cross-slot reading determines

Let \(n\) be a power of two, \(K=\mathbb Q(\zeta)\) for \(\zeta\) of order \(2n\), and \(P=\ker(\mathbb Z[\zeta]\to\mathbb F_p,\zeta\mapsto\omega)\). Take \(2^{n/4}\le p<2^{1+n/4}\) and \(p\equiv1\pmod{2n}\). Write \(f=\sum_{i<d}\zeta^i a_i(Y)\) with \(Y=\zeta^d\), \(d\mid n\), and \(m=n/d\). The coefficient squared length is \(q(f)=\sum_iq(a_i)\). Use \(B=.067310n\), which includes every native minimum for all sufficiently large \(n\). [Energy bound](SIGNED_JOHNSON_JOIN.md)

## Local congruences on a short word

Fix a family of at most \(\exp(\operatorname{polylog} n)\) equations over \(K\), independently of the prime. Each equation uses at most \(u\) of the physical slots. It may use several different Galois conjugates of the same participating slot. Write equations in cleared numerator form. Suppose that on integral slot inputs of total squared length through \(B\), every resulting numerator has integral power-basis coefficient bit lengths at most \(\exp(\operatorname{polylog} n)\). For rational expressions, proposed denominators must be units at the tested place. These hypotheses allow sparse affine cross-row sums with root-of-unity coefficients, bounded rational scalings and their short compositions. A choice of readings may depend on the prime when all possible lifted equations belong to the indicated family.

If \(um\le n/8\), then outside at most \(2^{(.201+o(1))n}\) rational primes in the native interval the following holds simultaneously. For every choice of \(\omega\), every tested equation and every physical word of energy through \(B\), its reduction holds exactly when its numerator is zero **over \(K\)**. The same result holds with \(um\le .19n\) and exception bound \(2^{(.248+o(1))n}\).

Count choices of all participating physical coefficients together. For \(r\) coefficients of joint energy at most \(B\) their number is at most

\[
 z^{-B}\left(1+\frac{2z}{1-z^3}\right)^r,\qquad 0<z<1 .
\]

Positive squares start at one with successive gaps at least three. Taking \((r/n,z)=(1/8,3/8)\) gives base-two exponent below \(.200418n\). Taking \((.19,1/4)\) gives below \(.247210n\). Any nonzero resulting algebraic integer \(v\) has \(\log|N_Kv|\le n\log\|v\|_1\). The number of primes at least \(2^{n/4}\) dividing this norm is quasipolynomial under the height hypothesis. A zero at any split place forces this divisibility. Sum over the rows and the participating coefficients. The progression in the specified interval has \(\gg2^{n/4}/n^2\) primes by Siegel–Walfisz. Thus the exceptional proportion tends to zero exponentially. [Prime count](RAMIFIED_BLOCK_TRANSFER.md)

Take \(8\le d\le\operatorname{polylog} n\) and a quasipolynomial catalogue of possible named values obtained by reducing fixed small-height elements of \(K\). On almost every prime in the interval, no nonzero native word through \(B\) can have \(d-1\) slots with even one correct prediction each, regardless of their sites. In fact the same holds when the total dimension of the remaining slots is at most \(n/8\). Every hit lifts to an exact identity in \(K\), and inversion of its Galois action gives the literal slot as a member of a quasipolynomial catalogue. There are quasipolynomially many pinned tuples since \(d\le\operatorname{polylog} n\). The remaining integral slots have at most \(2^{.200418n}\) possibilities by their joint energy. For each resulting nonzero full word, \(|N_K f|\le B^{n/2}\) by Parseval and AM–GM, so only \(O(\log n)\) native primes can divide its norm. This second union bound proves the claim for the fine-slot search with its free final native reading. [Fine-slot decoder](INDEPENDENT_NATIVE_HALF_SITES.md)

Short sequences of affine predictions also fit the count. Regard \(v=\alpha u+\delta\), \(\alpha\ne0\), as a reversible edge between two named evaluation sites. A cycle yields \(v=Av+C\). If \(A\ne1\) at the native place, it supplies \(C/(1-A)\), which paths transport to their endpoints. For polylogarithmic path and cycle lengths from a quasipolynomial algebraic catalogue with quasipolynomial expanded bit heights, all these values belong to a quasipolynomial universe with the required height. Products and sums of algebraic integers have additive bit-height bounds up to dimension overhead, and a final inversion uses the multiplication matrix and Cramer's rule. Rational coefficients can be written as a numerator and denominator and updated without intermediate inversions. The result allows adaptive selection of the paths. A consistent cycle of multiplier one can retain a free parameter. Dense prime-specific coefficients may range beyond the prescribed catalogue.

For two balanced slots, a half with squared length at most \(.041n\) has fewer than \(2^{.245608n}\) possibilities using \(z=1/22\). On almost every native prime, no nonzero word with both halves under this cap can have even one named reading from such a catalogue. First use the bound to lift the named half to a literal word. Use it again on the opposite half and charge the full native norm. This assertion is conditional on the two energy caps.

## Reindexing the native row

Write \(d=2\), \(\theta=\omega^2\), and take a mixed original minimum \(a+Xb\). Both \(a(\theta)\) and \(b(\theta)\) are nonzero, since otherwise each nonzero half would be a shorter native word. An integral linear isometry commuting with multiplication by \(Y\) on both slots sends \((1,0),(0,1)\) to signed coordinate monomials. Each monomial's rotations span its entire slot. The images therefore occupy different slots. Signs are powers of \(Y\). If a diagonal isometry \((a,b)\mapsto(Y^i a,Y^j b)\) preserves the known native row on this minimum, then \(\theta^i=\theta^j\). If an exchanged isometry \((a,b)\mapsto(Y^i b,Y^j a)\) preserves it, then \(\theta^i=\theta^{j+1}\). In both cases it is ordinary multiplication by a power of \(X\). This conclusion uses native membership of just the individual mixed minimum.

For a cross form at one lower root, simultaneous even rotations scale \(\alpha a(\theta^j)+\beta b(\theta^j)\) by powers of \(\theta^j\). For any quasipolynomial \(H\), almost every prime in the given interval has the following property. Each nonzero scalar coset of \(\langle\theta\rangle\) meets the integers in \([-H,H]\) in at most one antipodal pair. Indeed two nonopposite nonzero small values \(a,b\) give \(a-bY^t=0\) modulo the prime. The corresponding algebraic integer is nonzero since \(Y^t\) could only be rational at \(\pm1\). Summing the possible large prime divisors over \(a,b,t\) excludes quasipolynomially many primes. This permits a single useful rotation or an exactly zero reading. It limits frequent small unwrapped readings even for adaptively chosen \(\alpha,\beta\).

## An affine reading at degree 128

Use the in-interval prime \(6{,}394{,}600{,}193\), the root \(2{,}277{,}866{,}849\), and the mixed grades \(q(b)=1,\ q(a)\le4\). Every signed unit monomial \(b\) can be normalized to one by an even rotation, and an odd rotation exchanges the slots with a unit. The replay first determines the whole normalized mixed branch from the native input. It enumerates 8,321 lower words of \(\ell_1\)-length through two and uses 8,321 dictionary queries for opposite residues summing to \(-\omega\). Every possible \(a\) is a sum of two such words because \(\|a\|_1\le q(a)\le4\). There are six ordered matches. They give one affordable word, \(a=1+Y^5+Y^7+Y^{53}\), of physical parent energy five. A separate original-lattice enumeration proves this orbit is the whole first shell. [Full original-shell check](UNIMODULAR_NEIGHBOR_FOLD.md) · [Cross-row replay](../code/experiments/native_cross_row_targets.py)

Independent lower Galois reindexings and signed rotations would offer the zero test \(a(\theta^j)\in\omega\langle\theta\rangle b(\theta^k)\) for odd \(j,k\). Since \(b=1\), all these tests together hit only the heavy site's original index \(j=1\). Allow instead the prospective affine bank

\[
 c\,a(\theta^j)=d'\omega\theta^h b(\theta^k)+e\omega^l,
 \qquad 1\le c,d'\le K,\qquad 0\le e\le K .
\]

At the normalized branch each site has at most \(K^2(2m)(1+4mK)\) named heavy values. The exact scans first hashed the two term families and tested the difference. The table records membership lookups after building the two hashes.

| \(K\) | Correct heavy sites \(j\) | Lookups |
|---:|---|---:|
| 1 | 1 | 8,129 |
| 2 | 1, 65 | 31,746 |
| 4 | 1, 65 | 126,978 |
| 8 | 1, 65 | 507,906 |
| 16 | 1, 65 | 2,031,618 |
| 32 | 1, 5, 17, 47, 53, 65, 87, 93 | 7,797,247 |

For example, \(a(-\theta)=\omega+2\). For a heavy cap of four the least \(s\) with \(p^{2s}>16^{64}\) is four. Three of the seven added sites at \(K=32\), together with the native reading from \(b=1\), therefore suffice for the scaled rank-two component decoder. The finite implementation measures coverage by enumerating this inexpensive native branch before evaluating the bank. The prime, split, and bank were explored on the instance. The native branch costs 8,321 lookups by itself. The separate site scan measures which inputs it could provide to the quantum filtration. [Determinant cutoff](INDEPENDENT_NATIVE_HALF_SITES.md)
