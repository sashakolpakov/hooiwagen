# Sparse denominators on an occupied physical child

Work in the cyclic group ring \(\mathbb Z[X]/(X^p-1)\) for an odd prime \(p\). A child word with fixed squared coefficient norm \(e>0\) has a residue in \(\mathbb F_p\) under the original native evaluation. Let \(C\) be the histogram of the chosen child words. They can be all words at this grade, or just sign choices of fixed magnitudes. Let \(\mu\) be the squared minimum of the original kernel. The theorem below concerns a representation of the **whole** histogram by an integer numerator \(PC\). The cost of testing one joint target can be different. [Balanced child grades](LIGHT_CYCLIC_TARGETS.md)

## The support bound

Let \(P\) have \(s\ge1\) distinct nonzero terms after reducing exponents modulo \(p\) and combining coefficients. Divide its coefficients by their positive gcd. This changes neither relevant support. Exponents and coefficients may be negative and may depend on the input prime. If \(s=1\), multiplication simply translates the histogram support.

For \(s\ge2\), take the first \(t=s(s-1)+1\) rational primes, let \(L\) be the largest and assume \(L<p\). Define
\[
 D=\sum_{\ell\text{ chosen}}\binom{s+\ell-2}{s-1}.
\]
Then \(L=O(s^2\log(2s))\) and \(D=\exp(O(s\log(2s)))\). For an elementary prime-count estimate, \(4^m/(2m+1)\le\binom{2m}{m}\le(2m)^{\pi(2m)}\). In the upper bound each prime power in the binomial coefficient is at most \(2m\), by the factorial valuation formula.

**Claim.** If \(4L^2e<\mu\), write \(A\) for the child's attained residues. Then \(C=1_A\) and
\[
                |\operatorname{supp}_{\mathbb Z}(PC)|\ \ge\ |A|/D .
\]
Indeed, two different lifts of one residue would have a nonzero native difference of energy at most \(4e\). For each chosen \(\ell\), select a pivot exponent \(u_\ell\) with coefficient nonzero modulo \(\ell\). Such a pivot exists by primitivity. Set \(Q_\ell=X^{-u_\ell}P\) over \(\mathbb F_\ell\), and put \(E_\ell=\operatorname{supp}(Q_\ell^{\ell} C)\) over that field. Index shifts and congruences on score labels are still modulo \(p\). The identity \(Q_\ell^{\ell}C=X^{-\ell u_\ell}P^{\ell-1}(PC)\) implies
\[
 E_\ell\subseteq -\ell u_\ell+\operatorname{supp}_{\mathbb Z}(PC)
                   +(\ell-1)\operatorname{supp}(P),
\]
where the last term is a repeated sumset. Multisets of \(\ell-1\) support terms give at most \(\binom{s+\ell-2}{s-1}\) possible offsets.

Suppose \(a\in A\) is outside all \(E_\ell\). Frobenius sends the coefficient at exponent \(h\) of \(Q_\ell\) to the same coefficient at exponent \(\ell h\) of \(Q_\ell^\ell\). Its pivot contributes a nonzero term at \(a\), so cancellation requires \(a-\ell h\in A\) for a nonzero difference \(h\) of two exponents of \(P\). There are at most \(s(s-1)\) possible differences, even though each prime chose its own pivot. Two primes \(\ell<k\) therefore give the same \(h\).
The three residues \(a,b=a-\ell h,c=a-kh\) are distinct because \(k<p\). For equal-grade lifts, the word
\[
             k y_b-(k-\ell)y_a-\ell y_c
\]
has residue zero. It is nonzero since strict convexity forbids \(y_b\) from being a proper convex combination of two distinct vectors of its own norm. Its length is at most \(2k\sqrt e\), contradicting the hypothesis. Thus \(A\subseteq\bigcup_\ell E_\ell\). Summing the support bounds proves the claim simultaneously for all such denominators and all coefficient heights.

## A child on a true minimum path

Suppose a native minimum has at least \(\delta n\) occupied sites, with fixed \(\delta>0\). On an aligned dyadic partition into \(d\) equal children, at most \(4L^2\) children have grade at least \(\mu/(4L^2)\). Choose \(d\ge 16L^2/\delta\). These heavy children contain at most \(\delta n/4\) sites. Some other child has at least \(3\delta n/(4d)\) occupied sites *of that minimum* and grade \(0<4L^2e<\mu\). Its sign choices alone give \(2^{3\delta n/(4d)}\) distinct labels. The same support lower bound applies to the entire exact-grade child. A single pinned crossing site can be avoided by discarding its one block, at the cost of at most \(n/d\) further sites.

On the dense native interval \(p\asymp2^{n/4}\), one can take \(d=O_\delta(\max(L^2,\log n))\) dyadic for sufficiently large \(n\), while also meeting the decoder radius below. For \(s=\operatorname{polylog}(n)\) the numerator bound is \(2^{\Omega_\delta(n/d)}/D\), which exceeds every quasipolynomial in \(n\). The high-support premise holds for almost all primes in that interval: at energy \(B=O(n)\), support size \(j\le\delta n\) gives at most \(2^j\binom nj\binom{\lfloor\sqrt{jB}\rfloor}{j}\) words, by the coefficient one-norm bound. For small fixed \(\delta\) their total is \(2^{c n}\) with \(c<1/4\) for large \(n\). Each nonzero word has at most \(O(\log n)\) rational prime divisors of its field norm in the interval. This is a first-shell obstruction to whole-child representations that allow both signs. [Native prime count and energy bound](RAMIFIED_BLOCK_TRANSFER.md)

## A constructive test at a decodable block

Fix the original threshold \(B\) and a grade with \(4L^2e\le B\). For a full aligned block of degree \(m=n/d\), the child evaluation kernel has normalized minimum determinant \(p^{1/m}\). If \(p^{1/m}\ge3\sqrt e\), the released bounded-distance decoder prices a named residue and recovers its unique possible lift through \(e\). Divide out the known nonzero site factor when passing to the block ring and check the returned grade and any fixed magnitudes. The lookup cost is the released quasipolynomial bit bound, including amplification. [Named-residue decoder](SPLIT_PRIME_DESCENT.md#the-single-forbidden-root-as-a-sum-of-logarithmically-many-residues)

For a written \(P\) and numerator cap \(K\), enumerate at most \(KD+1\) distinct physical grade-\(e\) words using the elementary suffix energy counts, or enumerate sign choices on a supplied magnitude pattern. Equal residues give an immediate nonzero threshold witness. Keep the certified integer numerator sites in a dictionary. For each, exclude all starting labels covered by its translated multisets in the displayed inclusion, at most \(D\) apiece.

At a fresh starting label \(a\), query the \(O(ts)\) possible neighbors \(a-\ell h\) from the actual pivot at each prime. If every prime gives a lift, use two repeated differences to recover and verify the displayed native word. Otherwise the pivot survives at a prime with no neighbor. Enumerate its multisets and query each possible numerator site \(y\) by evaluating \((PC)(y)\bmod\ell\) with at most \(s\) named child lookups. At least one value is nonzero, giving a new certified integer site. A starting label that discovers a site is covered by that site's exclusions. Hence \(KD+1\) distinct starting labels either give a short word or force \(K+1\) numerator sites. If the grade runs out earlier the complete physical child is explicitly available. In the monomial case one simply takes the translated labels, still checking for a duplicate.

A generous total bound is \((KD+1)(ts+sD)\) named lookups, plus polynomial work in the written data, \(n,B,K,D\) and the physical word count inspected. A union bound assigns failure probability \(\varepsilon/\max(1,(KD+1)(ts+sD))\) to each decoder call. This yields a witness, a list of distinct numerator sites, or a full small child. It does not establish the cost of an arbitrary join at a higher conductor level.
