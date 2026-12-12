# Composite syndromes and sparse sequences of good degrees

The conditional two-sided reduction uses a prime \(p\equiv\pm1\bmod 2n\) with \(p\le n^{\sqrt2-\epsilon}\). Two questions about this requirement have arithmetic answers. A near-linear odd label for a genuine cyclotomic or real-cyclotomic check already contains such a degree-one prime. An unbounded sequence of good degrees, however sparse, suffices for a robustly-often complexity consequence. [Two-sided reduction](TWO_SIDED_BLOCK_FLOOR.md) · [Prime-supply audit](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md)

## The odd part of a small additive label

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(K^+\) its maximal real subfield. If a finite \(O_{K^+}\)-module \(A\) satisfies \(|A|<(n-1)^2\), its odd-primary part is either trivial or is the additive group of a single residue field \(\mathbb F_p\), with \(p\equiv\pm1\bmod 2n\). For \(O_K\)-modules the corresponding congruence is \(p\equiv1\bmod 2n\). This allows arbitrary additive modules and nilpotents in the coefficient quotient.

Indeed, an odd simple composition factor is a residue field \(\mathbb F_{p^f}\). In the real field \(f\) is least positive with \(p^f\equiv\pm1\bmod 2n\): Frobenius preserves \(\zeta+\zeta^{-1}\) exactly when it permutes \(\{\zeta,\zeta^{-1}\}\). For the full field use the positive sign only. The residue degree is a power of two. If \(f>1\), then \(v=p^{f/2}\) satisfies \(v^2\equiv1\bmod 2n\), since an odd square cannot equal \(-1\bmod 8\). The four square roots of one are \(1,-1,n+1,n-1\bmod 2n\). In the real case \(v\) is neither \(1\) nor \(-1\), by minimality; in the full case the additional possibility \(-1\) still gives \(v\ge n-1\). Thus \(p^f\ge(n-1)^2\). Each surviving degree-one odd factor costs at least \(2n-1\). Multiplying the composition-factor sizes shows there can be at most one such factor. The strict cutoff matters, for example \(n=32,\ p=31\) gives a real residue field of size \(31^2\).

In the dyadic-primary part, length is \(\log_2|A_2|\) because the residue field is \(\mathbb F_2\). The ramification index at two is \(n/2\) for the real field and \(n\) for the full field. Consequently \(2A_2=0\) whenever the length is at most that ramification index, in particular for polynomial-size labels at sufficiently large \(n\). An entirely dyadic additive label of this size identifies a coefficient and its negative.

There is a direct scalar version. In an odd integer modulus \(u\), a solution of \(\omega^n=-1\) has order \(2n\) after reduction at **every** \(p\mid u\), since \(n\) is a power of two. For a split scalar root all these primes are \(1\bmod 2n\). For a primitive root in a finite free quadratic algebra over \(\mathbb Z/u\) with scalar \(\omega+\omega^{-1}\), specialize at any maximal ideal over \(p\). Frobenius permutes the two roots of its scalar quadratic, so every \(p\mid u\) is \(\pm1\bmod 2n\). An odd composite modulus in this reciprocal model is therefore at least \((2n-1)^2\), even for mixed split and reciprocal factors. Merely arranging \(u=k\,2n\pm1\) is insufficient. These statements apply when the readings respect the marked scalar or its real trace. They impose no such requirement on an arbitrary nonlinear label.

## What a Fermat-type modulus reveals about a fixed syndrome

Take an integer \(t\ge2\) and an odd \(u>1\) dividing \(t^n+1\). Let \(e_1,\ldots,e_k\) be distinct odd residues modulo \(2n\), with \(k\le n\). For each \(p\mid u\), the values \(t^{e_i}\) are distinct primitive \(2n\)-th roots modulo \(p\). Their pairwise differences are therefore units modulo \(u\). Lagrange interpolation gives a surjection
\[
 R\longrightarrow(\mathbb Z/u)^k,\qquad
 x\longmapsto (x(t^{e_1}),\ldots,x(t^{e_k})).
\]
Its ideal kernel \(I\) has index \(u^k\). If two signed words of squared coefficient energy at most \(d\) have the same prescribed readings, their nonzero difference \(z\) would satisfy
\[
           u^k\le |N_{K/\mathbb Q}(z)|\le q_0(z)^{n/2}\le(4d)^{n/2}.
\]
The lower bound is ideal divisibility and the upper bound follows by Parseval and arithmetic–geometric mean over the embeddings. Hence \(u^{2k/n}>4d\) makes **every** prescribed fiber a singleton or empty, even if the source input determines the readings. This includes \(u\ge t^{cn}\) with fixed \(c>0\), \(k\) a positive constant fraction of growing \(d\), and exponentially large complementary factors.

There is an algorithm on a wider range. The coefficient-metric lattice \(I\) is semistable: its first canonical filtration term is invariant under the irreducible isometry given by multiplication by \(X\), so that term spans \(I\). Its minimum normalized subdeterminant is \(u^{k/n}\). Interpolation or integer linear algebra supplies a particular solution \(v\) to the readings. Apply the quantum shifted list decoder for \(I\) at center \(-v\), add \(v\) back and check the floor and all extra conditions exactly. For any fixed \(\gamma>1\) this lists all words through \(d\) when \(u^{k/n}\ge\gamma\sqrt d\), with the decoder's bounded-error guarantee and cost \(n^{O_\gamma(\log n)}\operatorname{poly}(\text{written bits})\). This is an application to a named affine syndrome. [List decoder, Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

When the first reading is at \(t\), an elementary classical algorithm uses the cofactor \(C=(t^n+1)/u\). If \(x\) has digits in \(\{-1,0,1\}\), the actual integer \(v=x(t)\) has magnitude at most \((t^n-1)/(t-1)\). For one prescribed congruence \(v\bmod u\), enumerate the at most \(1+2C/(t-1)\) integers in this range. For \(t\ge3\), reduction modulo \(t\) identifies the low signed digit uniquely; subtract and divide by \(t\) for \(n\) steps, verifying termination. For \(t=2\) the specific Sidon layout in the block-floor reduction permits no two adjacent occupied sites. Indeed \(c_i=i+4d(i^2\bmod P)\), with \(2d<P<4d\). The squares are distinct for \(0\le i<d\), giving gaps of at least \(3d+1\) within a period, and the chosen block modulus leaves a larger seam gap. A nonadjacent signed binary expansion is unique: an even value forces digit zero; at an odd value the next digit is zero, so the residue modulo four distinguishes \(1\) from \(-1\). This works for negative values too. Check every reconstructed word against the actual digits, length, positions, remaining readings, and graph score. The direct time is \(O(1+C/(t-1))\operatorname{poly}(\text{written bits})\), for the floor at an arbitrary named syndrome. Binary layouts allowing adjacent digits need a different count. [Actual Sidon positions](BLOCK_FLOOR_FIRST_MINIMUM.md) · [Related binomial-ideal CVP algorithm](../../manuscript/src/dyadic-decoding/binomial-charts.tex)
## A robustly-often implication from unbounded good degrees

Fix \(\epsilon>0\) in the range of the two-sided theorem. Call a dyadic degree \(N\) good if some \(p\equiv\pm1\bmod 2N\) satisfies \(p\le N^{\sqrt2-\epsilon}\). If good degrees are unbounded and all target SVP instances admit a bounded-error quantum quasipolynomial solver, then
\[
                   \mathrm{NP}\ \subseteq\ \mathrm{r.o.}\,\mathrm{BQQuasiP}.
\]
For each language this means one bounded-error quantum quasipolynomial-time language agrees with it on a robust set of lengths. For every positive integer \(j\) such a set contains all lengths in an interval \([a,a^j]\), \(a\ge2\). [Fortnow and Santhanam, *Robust Simulations and Significant Separations*](https://arxiv.org/abs/1012.2034)

Choose \(C_0=C_0(\epsilon)\) so that \(N\ge s^{C_0}\) implies all lower degree guards for graphs of size \(s\) at sufficiently large \(s\). For the prime scan one may use a rational exponent strictly between \(\sqrt2-\epsilon\) and \(\sqrt2-\epsilon/2\), then invoke the reduction with margin \(\epsilon/2\). One fixed algorithm scans the dyadic degrees between \(s^{C_0}\) and \(\exp((\log s)^2)\), testing the candidate primes in both progressions. If a pair exists it runs the reduction and the target solver, amplifying to leave total error below \(1/3\); otherwise it rejects. The search and construction through upper degree \(N\) cost \(\operatorname{poly}(N,s)\). The estimates at a supplied pair require \(d=\Theta_\epsilon(s)\to\infty\) and \(N\) above the lower guard. The polynomial upper bound in the original theorem makes its reduction polynomial-time. The present scan gives quasipolynomial time, specifically \(\exp(O_\epsilon((\log s)^4))\) for a target solver taking \(\exp(O((\log N)^2))\). Handle finitely many small source sizes directly.

For each good \(N\), the algorithm finds an admissible pair for every integer graph size between \(\lceil\exp(\sqrt{\log N})\rceil\) and \(\lfloor N^{1/(2C_0)}\rfloor\). Unbounded \(N\) therefore gives arbitrarily large stretches \([a,a^j]\) for each fixed \(j\). For a language in NP, reduce bit-length-\(\ell\) instances to Independent Set and pad every graph to exactly \(\ell^B\) vertices for a fixed sufficiently large \(B\). Add isolated vertices and increase the requested independence number by their count. Taking \(B\)-th roots of the good intervals preserves robustness in the actual input lengths.

More generally scan through \(s^{b(s)}\) for any efficiently evaluable nondecreasing \(b(s)\to\infty\) with \(b(s)\le\log s\). For each fixed \(j\), take \(a\) near \(N^{1/(2C_0j)}\). Eventually \(b(a)>4C_0j\), and every \(s\in[a,a^j]\) sees \(N\). The same literal target time then costs \(\exp(O_\epsilon(b(s)^2(\log s)^2))\). In particular an unrestricted solver together with \(\mathrm{NP}\not\subseteq\mathrm{r.o.}\,\mathrm{BQQuasiP}\) would force only finitely many good degrees at each fixed margin. Both the infinitude and the complexity separation remain hypotheses.

**Advice on covered sizes.** At fixed \(s,N,p\) and a fixed primitive root, the bad even-tag event depends only on the base words, the multiplier and the root. The other bad event is that one of the \(2^s\) assignments has no filler, already bounded by a union over all those bit strings. All sites are functions of \(s,N\). Neither event uses an edge or an independence threshold. Their joint success has positive probability, so one multiplier works for every graph and threshold on \(s\) labeled vertices. The graph-dependent score and compiler are deterministic. The tuple has \(l=O_\epsilon(s)\) base-field coordinates. Thus \(N,p\), a quadratic field representation and root if necessary, and this tuple take \(O_\epsilon(s\log N)\) advice bits. Field arithmetic and root choice can also be implemented by deterministic exhaustive search in time polynomial in \(N\) on the specified prime range. With a polynomially bounded admissible degree for every \(s\), this gives a deterministic polynomial-time reduction with that advice. In an adjacency-matrix input of order \(s^2\) bits the advice is \(O_\epsilon(s\log s)\) bits. For sporadic degrees this conclusion applies only on covered sizes. The advice selects a good multiplier, and by itself gives neither a uniform search algorithm nor a missing prime. [Simultaneous good events and subsequent compilation](TWO_SIDED_BLOCK_FLOOR.md)

## The signed-rotation closure of a raw reading

Let \(J\) be the signed shift on \(\mathbb Z^n\), and define \(E_w(z)=\sum_{i=0}^{n-1}z_iw^i\bmod u\), even if \(w^n\ne-1\bmod u\). Put \(g=\gcd(u,1+w^n)\), \(c=u/g\). The largest \(J\)-stable lattice contained in the raw kernel is
\[
 \bigcap_{j=0}^{n-1}J^{-j}\ker E_w
       =c\,\ker\!\left(E_{w\bmod g}:\mathbb Z^n\longrightarrow\mathbb Z/g\right).
 \tag{1}
\]
Indeed \(E_w(Jz)=wE_w(z)-(1+w^n)z_{n-1}\). Vanishing of every shifted reading gives \(c\mid z_i\) at every coefficient. The last wrap is covered since \(E_w(J^nz)=-E_w(z)=0\). Conversely, for \(z=cz'\) the initial reading vanishes exactly when \(E_{w\bmod g}(z')=0\), and the recurrence then gives every other zero. The index is \(c^ng\) since the constant coefficient maps onto \(\mathbb Z/g\). Modular powering and a gcd compute \(c,g\) in time polynomial in \(\log u+\log n\).

For odd \(u\), an imperfect lift has \(c\ge3\). An affine representative of any marked sublattice retaining this reading fixes every coefficient modulo \(c\). Consequently the entire signed \(0,\pm1\) floor contains at most one word in the coset. Given its affine presentation, integer linear algebra supplies a representative and direct reduction recovers or rejects the word, including for a graph-dependent target. For a unit \(w\) of global order \(2n\), this applies to any CRT factor on which \(w^n=+1\). Keeping only the modulus \(g\) leaves a genuine primitive root at each of its odd prime factors. Over a finite algebra the same recurrence requires every coefficient to be divisible by the additive order of \(1+w^n\). These statements apply to a single physical track, as obtained upon fixing the root tag.

## Pricing every moment at a common odd modulus

Write \(u=\prod_p p^{j_p}\). At each \(p\mid u\), use a primitive \(2n\)-th root lifted to unramified precision \(p^{j_p}\). Impose all \(k\) odd readings of orders \(1,3,\ldots,2k-1<n/2\). Put \(f_p=\operatorname{ord}_{2n}(p)\). When every \(f_p\in\{1,2\}\), the exact image order is
\[
                M=\left(\prod_{p\mid u}p^{j_pf_p}\right)^k.       \tag{2}
\]
For \(f_p=2\), the possible residues of \(p\bmod 2n\) are \(-1,n-1,n+1\). The conjugate of a positive odd \(b<n/2\) has index \(-b,n-b,n+b\), respectively. Distinct listed indices therefore use different irreducible factors in every characteristic. The factors lift through each prime power because \(X^n+1\) is separable at odd \(p\). Evaluation on a lifted factor is onto its degree-\(f_p\) unramified quotient. Polynomial and integer CRT now give (2), even if the chosen field containing the root is larger. Retaining a single field trace under every marked shift likewise costs the whole quadratic field at that place. The equations \(\mathrm{Tr}(z)=\mathrm{Tr}(wz)=0\) force \(z=0\) by the basis \(1,w\) and the perfect unramified trace pairing, also at precision \(p^{j_p}\).

In the block construction \(d\) blocks are occupied, \(s\) specify a given assignment, \(H=2n/Q\) signed sites remain in each filler block, and the required homogeneous squared cutoff is \(h=d+a\). If a uniform target admits that assignment with probability \(\delta\), counting all its completions gives
\[
                              \delta M\le H^{d-s}.                  \tag{3}
\]
For maximum target probability at most \(b/M\), replace \(M\) by \(M/b\) on the left. This uses the actual image of the written readings.

* If every degree is two, \(M=u^{2k}\). Even allowing the established twofold reciprocal Lee gain requires \(4k\ge h\) for that distance proof. Every \(p\) costs at least \(n-1\). Hence a composite \(u\), counting a repeated prime, gives \(M\ge(n-1)^h\). In the two-sided range \(a>d/6,\ Q=\Theta(d^2)\), (3) forces \(\delta\le n^{-\Omega(d)}\). One prime \(p\equiv-1\bmod 2n\) is precisely the established reciprocal construction.
* For mixed degrees put \(F=\sum_p j_p f_p\). With exclusively split sites, the designed distance uses \(2k\ge h\), so two factors already give the same obstruction. With a quadratic site and the allowance \(4k\ge h\), \(F\ge4\) suffices. The remaining composite possibility is the product of a single split and a single quadratic prime. At constant \(\delta\), their smaller characteristic satisfies
  \[
       \min_{p\mid u}p\le (H^{d-s}/\delta)^{1/(3k)}
                          \le n^{4/3+o(1)}.
  \]
  Both primes are already \(1\) or \(-1\bmod n\), giving an original progression at degree \(n/2\). The margin below \(\sqrt2\) persists at that degree for all sufficiently large \(n\).
* For \(f_p\ge4\), either one residue field exhausts the budget or \(f_p=O(d\log n)\). In the degree range used by the reduction, \(n/(d^2\log n)\to\infty\) and \(k=O(d)\). In the latter case these initial odd indices have disjoint Frobenius orbits and \(p^{f_p}\gg n^4\), so \(k\ge h/4\) already exceeds the budget. Wider index sets can have repetitions and need their own image computation. [Higher-degree proof](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md#what-higher-residue-degrees-cost)

A distance certified in one complete split or reciprocal packet likewise forces \(p\le(H^{d-s}/\delta)^{2/h}\) from its uniform marginal, even with auxiliary packets in other characteristics. Distinct partial packets could jointly exclude every cheap **integer** word by a different argument. The example below shows why their separate Lee guarantees cannot be added. A prescribed individual target escapes (3). A large image also has a separate cost in the free-module compilation. With the ordinary dyadic parity factor and odd image of order \(M\), the two-sided proof uses \(n>32(Q+\lceil\log_2 M\rceil)\) to put fractional tags above the cutoff. Polynomial written bit length by itself does not give this growth condition. [Denominator estimate](FREE_CANONICAL_BLOCK_FLOOR.md) · [Two-sided tag budget](TWO_SIDED_BLOCK_FLOOR.md)

### One quadratic place and an exact two-prime example

Suppose \(p\equiv n-1\bmod 2n\), \(4\mid Q\mid n\), and \(w\in\mathbb F_{p^2}\) has order \(2n\). Even sums of the coefficients in each residue class of indices modulo \(Q\), together with a zero reading at \(w\), exclude all nonzero words through squared energy four. Total parity excludes odd grades. A reduced two-unit zero requires antipodal locators, and a doubled axis has nonzero reading. For four distinct signed sites write \(z=\pm w^i\), so \(z^p=(-1)^i/z\). If all four sites have the same parity, zero sum gives zero inverse sum. The monic polynomial of the four roots is even, forcing an antipodal pair. Otherwise two sites are even and two odd. Their pair sums are \(S,-S\) with \(S\ne0\), and their products satisfy \(P_o=-P_e\) by the Frobenius equation \(S/P_e+S/P_o=0\). The two even indices must belong to the same block and likewise the two odd indices. The exponents of \(P_e,P_o\) are thus \(0,2\bmod4\), respectively. A minus sign adds \(n\), divisible by four. This contradiction proves the one-reading bound.

A single degree-two place with a valuation mismatch \(j\) in an otherwise half-turn-invariant odd ideal has a separate pointwise bound in the balanced layout. The two coordinate lanes are the even and odd sites. Their product sublattice has index \(W_2=p^{2j}\) if the place is interchanged with its sibling, and index one if every place is balanced or fixed. Within one product coset, \(m\) distinct projections in a lane of squared radius \(d/2\) have pairwise squared distance at least \(\mu\), the original homogeneous minimum. Summing distances gives \(\binom m2\mu\le m^2d/2\). Thus when \(\mu>d+a\) there are at most \(W_2\lfloor\mu/(\mu-d)\rfloor^2\) floor words in **any** named affine coset, at most \(36p^{2j}\) for \(a>d/6\). This counts words even when solving a lane remains expensive. If only this one quadratic check and periodic block parity are imposed, \(\binom{n/Q}{t}>p^{2j}\) supplies a homogeneous word of squared cost at most \(2t\): two distinct positive \(t\)-subsets of a single block have the same reading, and their difference has even block sums. In particular \(p=n^{O(1)},j=1,Q=n^{o(1)}\) give a constant upper bound. [Lane and index formulas](MIXED_PRIME_LANE_BUDGET.md#a-bound-for-each-fixed-affine-syndrome)

For an exact example take \(n=64,\ Q=4\), and the reciprocal primes \(127,383\). For a base root \(\xi\) write \(t=\xi+\xi^{-1}\), \(C_j(t)=\xi^j+\xi^{-j}\). Use the first moment at base trace \(18\bmod127\) and the third at base trace \(-9\bmod383\). The effective trace of the third power is \(64\bmod383\). The word
\[
                 X+X^{-1}-X^3-X^{-3}+X^{26}+X^{-26}
\]
has energy six, has even block sums and vanishes at both readings. Already the first reciprocal reading excludes even grades at most four by zero sum and inverse sum, as above. The joint squared minimum is exactly **six**. Pooling the two indices as one two-moment reciprocal jet would incorrectly predict a minimum above eight. The following standalone Python arithmetic check includes the physical parity and root orders.

~~~python
from math import isqrt

n = 64
coefficients = [0] * n
for exponent, sign in [(1, 1), (3, -1), (26, 1)]:
    coefficients[exponent] += sign
    coefficients[n - exponent] -= sign
assert sum(x*x for x in coefficients) == 6
assert all(sum(coefficients[j::4]) % 2 == 0 for j in range(4))

def traces(t, p):
    values = [2, t % p]
    for _ in range(2, n + 1):
        values.append((t * values[-1] - values[-2]) % p)
    return values

for p, base_trace, moment in [(127, 18, 1), (383, -9, 3)]:
    assert all(p % j for j in range(2, isqrt(p) + 1))
    assert p % (2*n) == 2*n - 1
    base = traces(base_trace, p)
    assert base[n//2] == 0              # the base root to the nth power is -1
    t = base[moment]
    assert pow((t*t - 4) % p, (p-1)//2, p) == p-1
    used = traces(t, p)
    assert (used[1] - used[3] + used[26]) % p == 0
    sites = []
    a, b = 1, 0
    for _ in range(2*n):
        sites.append((a, b))
        a, b = -b % p, (a + t*b) % p   # multiply by a root of Y² - tY + 1
    assert len(set(sites)) == 2*n and (a, b) == (1, 0)
    pair_sums = {((a+c) % p, (b+d) % p)
                 for i, (a, b) in enumerate(sites) for c, d in sites[i+1:]}
    assert len(pair_sums) == (2*n)*(2*n-1)//2 - n + 1
    print(p, moment, t, sum(x*x for x in coefficients))
~~~

The output is “127 1 18 6” and “383 3 64 6”. The pair-sum count checks that all unordered pairs except the antipodal pairs have different sums, independently excluding four distinct signed sites at either single place. The one-place twisted bound is sharp too. In degree \(128\), take \(p=127\) and a square root of the first base root in \(\mathbb F_{127^2}\). It has order \(256\), and exists since \(256\mid127^2-1\). Substituting \(X^2\) in the displayed word retains both parity and squared cost six.

## Can an elliptic curve supply the locator orbit?

An elliptic curve over \(\mathbb F_q\) can have a rational translation of large dyadic order even when that order divides neither \(q-1\) nor \(q+1\). The obstruction for moment checks is the degree of the functions used to read the orbit. Let \(\iota:E\to\mathbf P^{l-1}\) be given by sections of a degree-\(k\) line bundle without common zeros, and let \(\phi(P)=P+T\). Suppose a row transformation \(A\in\mathrm{PGL}_l(\mathbb F_q)\) implements the shift at more than \(2k\) distinct sites. Projective equality allows a different nonzero scalar at each site. Each coordinate cross-product of \(A\iota\) and \(\iota\phi\) is a section of a degree-\(2k\) bundle. All cross-products vanish identically, so the two morphisms agree everywhere. Pulling back the hyperplane bundle gives \(\phi^*\mathcal O_E(D)\simeq\mathcal O_E(D)\). Translating a degree-\(k\) divisor changes the sum of its points by \(-kT\), hence \(kT=0\). A translation of order \(n\) therefore needs \(n\mid k\). This is the same geometric principle that identifies automorphisms of sufficiently long evaluation codes. [Silverman, *The Arithmetic of Elliptic Curves*, Corollary III.3.5](https://doi.org/10.1007/978-0-387-09494-6) · [Joyner and Ksir, *Automorphism groups of some AG codes*](https://arxiv.org/abs/math/0412459)

There is also a test that assumes only a projective cycle in the finite table. Let \(q\) be odd and \(C/\mathbb F_q\) a geometrically integral projective curve of degree \(\Delta\). If \(A\) cycles \(n\ge8\) distinct projective sites on \(C\), with \(n\) dyadic and \(n>2\Delta^2\), then \(n\mid q-1\) or \(n\mid q+1\). Indeed \(C\) and \(AC\) share more than \(\Delta^2\) points, so Bézout gives \(AC=C\). The action on the normalization has finite order divisible by \(n\) and preserves the pullback of the hyperplane bundle. Take its cyclic subgroup of order \(n\). For normalization genus \(g\ge2\), tame Riemann–Hurwitz gives \(n\le4g\). To see the constant, a quotient of genus at least one has either a branch contribution at least \(n/2\) or, when unramified, quotient genus at least two. For a genus-zero quotient, the intermediate double cover branches at least twice. These are full-inertia points for the original cover since the group is cyclic of dyadic order. Two such points alone would give genus zero, so a third branch contributes at least \(n/2\). Thus \(2g-2\ge n/2-2\). A generic birational plane projection gives \(g\le(\Delta-1)(\Delta-2)/2\), ruling this case out. [Tame Riemann–Hurwitz formula](https://stacks.math.columbia.edu/tag/0C1B) · [Plane degree and genus](https://stacks.math.columbia.edu/tag/0BYA)

In genus one the same branch calculation rules out any ramification for \(n\ge8\). Over the algebraic closure an elliptic automorphism \(P\mapsto\alpha(P)+T\) with \(\alpha\ne1\) has a fixed point since \(1-\alpha\) is an isogeny. The generator is therefore a translation, forcing \(n\mid\Delta\) as above. In genus zero the normalization over the finite field is \(\mathbf P^1\). The eigenvalue ratio of a projectivity of order \(n\) is either in \(\mathbb F_q^\times\) or has norm one in \(\mathbb F_{q^2}\), giving the asserted divisibility. The order here is the number of distinct **projective** columns. Establishing the signed lift of order \(2n\) and a sufficiently small *prime* for the original reduction are additional requirements. High-degree locator embeddings and general nonlinear completions remain open. [Joyner, Ksir and Traves, *Automorphism groups of generalized Reed–Solomon codes*](https://arxiv.org/abs/0801.4007)
