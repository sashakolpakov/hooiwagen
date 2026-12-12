# A positive certificate using separate small moduli

Let \(D(x)=h\cdot x-T\) be an integer on a finite physical trial domain, with a certified bound \(|D(x)|\le H\). The goal is an actual word at \(D=0\). Include the requested energy and digit restrictions in the domain. For an original prime check use centered coefficients and a raw target \(T=jp\), trying all possible wraps. If \(\|x\|_1\le B\), there are \(O(1+B)\) wraps. No input word at the target is supplied.

For a rational feature column \(\phi(x)\), put \(G=\sum_x\phi(x)\phi(x)^\mathsf T\). For \(k\) pairwise coprime moduli \(m_i\ge2\), price \(G_i\) under just \(m_i\mid D(x)\). Let \(t\) be the largest number of the smallest moduli whose product is at most \(H\), capped at \(k\). Handle \(H=0\) directly. A foreign record passes at most \(t\) tests and a true record passes all \(k\).

## Exact selection and the failure bound

Use the integer weight \(w(x)=\#\{i:m_i\mid D(x)\}-t\) and calculate
\[
 C=\sum_i G_i-tG.
\]
A rational direction \(v\) with \(v^\mathsf{T}Cv>0\) gives signed word weights \(w(x)(v^\mathsf{T}\phi(x))^2\). Their sum is positive and every foreign word has nonpositive weight. Partition by the next physical digit and take a child of positive signed sum, keeping \(v\) fixed. At the last digit, verify the actual word. Prefix prices use the same separate moduli. Rational symmetric elimination finds a direction whenever one exists. Numerical proposals can be verified exactly against \(C\).

Writing \(G_*\) for the unknown true-hit Gram and \(\delta=t/k\), we have
\[
 G_*\ \preceq\ \frac1k\sum_iG_i\
 \preceq\ G_*+\delta(G-G_*).
\]
This holds pointwise before summation. If any direction has true mass fraction \(v^\mathsf{T}G_*v/(v^\mathsf{T}Gv)>\delta\), positive inertia is guaranteed. Failure of positive inertia bounds that fraction by \(\delta\) on the entire written span. Existence at lower mass remains undecided. Since \(C\preceq(k-t)G_*\), positive inertia \(r\) guarantees \(r\) independent true feature rows when \(t<k\). After each witness, restrict coefficient directions to the orthogonal complement of the recovered rows. Until \(r\) rows have been obtained, this complement still intersects a positive subspace nontrivially. Signed prefix selection then returns a new independent row.

Take \(k>2\log_2(2+H)/\epsilon\) distinct small primes to obtain \(\delta<\epsilon/2\). The needed primes can be sieved in polynomial time. Indeed \(\binom{2m}{m}\ge 4^m/(2m+1)\), and each prime power dividing this coefficient contributes at most \(2m\) for its prime (each term in the factorial valuation difference is at most one). Hence \((2m)^{\pi(2m)}\ge 4^m/(2m+1)\), which supplies \(k\) primes for \(m=O(k\log(2k))\). A hit fraction at least \(\epsilon\) in any priced direction thus suffices, at polynomial cost in \(\log(2+H)\), \(1/\epsilon\), the feature size and the individual modular moment costs. On additive digit trials a degree-\(d\) physical monomial dictionary needs moments through degree \(2d\) and one small residue counter per transfer. Charge all physical grade and finite-state conditions. The original modulus enters through its bit length in the raw score. There is no general lower bound on the hit fraction.

For a finite target list \(\mathcal T\), price its union of residues modulo each \(m_i\). On a miss every passing modulus divides the nonzero integer \(\prod_{T\in\mathcal T}(h\cdot x-T)\). Use \(|\mathcal T|\log_2(2+H)\) in the prime budget when \(H\) bounds each difference. Multiple bounded integer readings can be packed injectively by mixed radix before comparing a list of tuples. The radix affects coefficient bit length. The number of tuples still enters the cost.

## A wide interval on one child, with the native check still imposed

Let \(s(x)=\sum_i h_i x_i\), with integer coefficients and digits satisfying \(\sum_i|x_i|\le B\). We give a disjoint exact decomposition of \(L\le s(x)\le U\) using only polynomially many named integer readings in \(1+B\) and logarithmically many scales in the input height. This applies to a child label while the other child and the original membership check remain present. Handle \(B=0\) or an empty interval directly.

Write \(y_j=\sum_i\lfloor h_i/2^j+1/2\rfloor x_i\). Then \(y_0=s\) and \(|y_j-2y_{j+1}|\le B\), since the two adjacent rounded coefficients differ by at most one after rescaling. Define the safe integer intervals \(I_0=[L,U]\) and
\[
 I_j=[\lceil L/2^j\rceil+B,\ \lfloor U/2^j\rfloor-B]\qquad(j\ge1).
\]
If \(y_{j+1}\in I_{j+1}\), then \(y_j\in I_j\). In physical units the radius \(B2^j\) needed at the lower scale plus the at most \(B2^j\) center displacement fits inside the radius \(B2^{j+1}\). The special \(I_0\) is wider than the same formula at zero. End at a scale \(J\) with \(2B2^J>U-L\), for which \(I_J\) is empty.

Each passing word has exactly one last safe \(j\), with \(a=y_j\in I_j\), \(b=y_{j+1}\notin I_{j+1}\) and \(|a-2b|\le B\). These conditions are also sufficient. To enumerate the pairs, if \(I_j=[l,u]\) is nonempty, intersect \([\lceil(l-B)/2\rceil,\lfloor(u+B)/2\rfloor]\) with the complement of \(I_{j+1}\) for \(b\), then take \(a\in I_j\cap[2b-B,2b+B]\). The two endpoint strips for \(b\) have total length \(O(1+B)\) by the endpoint formulas, also at \(j=0\). If \(I_{j+1}\) is empty the same formulas bound the entire candidate range by \(O(1+B)\). This gives \(O((1+B)^2)\) pairs per scale, independent of the numerical width of the original interval. Each cell is two exact affine equalities in the physical digits.

For a circular prime-residue window, center the coefficients of its affine multiplier modulo the original prime and lift the arc to a contiguous integer interval. The attainable raw range meets \(O(1+B)\) translated copies, with disjoint residue representatives. Apply the decomposition to each clipped copy. For a fixed number of such windows, take the product of their disjoint lists. Large digit ranges can first be expanded in binary, carrying the exact original acceptance conditions; \(B\) for these extra window rows is then at most the written bit count.

In each cell pack the two readings and the original raw target checks into one bounded integer equality. Thus any exact named-equality price valid on the new rows transfers to an exact **joint** window price by summation. The cost includes every cell and its changed rows. For witness selection one can instead use the separate small-modulus certificates above. If the true joint window has feature mass fraction \(\epsilon\) in a direction, one of the \(C\) cells has fraction at least \(\epsilon/C\) in that same direction. Trying all cells at error less than \(\epsilon/C\) finds a word without a slack register or postselection on the interval width. This implication supplies a positive-price guarantee; it does not give an exact count from the individual approximations.

The disjointness replay tests signed input coefficients and rounding ties. At \(p=18446744069414584321\) it used three raw lifts, 66 scales and 9,713 scale pairs for a wrapping arc of length 4,919,131,751,843,889,153. Of 3,729 signed words in the tested ball, 1,074 passed. Independent evaluation checked that each belonged to exactly one cell. This tests the interval decomposition separately from the native minimum search below. [Dyadic interval replay](../code/experiments/dyadic_interval_cells.py)

## How much can a fixed physical span capture?

There is an arithmetic limit on a uniform mass argument. Take a trial set of nonzero words \(x\in\mathbb Z[X]/(X^n+1)\) at a fixed energy cap \(B\) and a physical feature space of dimension \(d\), both fixed across primes. Write \(\ell(x)=\phi(x)^\mathsf TG^+\phi(x)\) for its leverage, so \(\sum_x\ell(x)=d\). At each split prime \(p\in[2^{n/4},2^{n/4+1})\) one may choose any primitive root of order \(2n\). The greatest hit fraction in the span is at most \(\operatorname{tr}(G^+G_{*,p})=\sum_{x\ {\rm hit}}\ell(x)\).

If \(x\) hits, \(p\) divides the nonzero integer \(|N(x)|\), regardless of the chosen root. The coefficient metric and arithmetic–geometric mean give \(|N(x)|\le B^{n/2}\). Thus at most \(2\log_2 B\) distinct primes of this size can hit a given word. Summing over primes bounds the sum of the optimal hit fractions by \(2d\log_2 B\). At most \(2d\log_2 B/\epsilon\) primes can attain fraction \(\epsilon\). This bounds even the choice of a different feature direction at each prime. A menu of fixed trial spaces adds their dimensions in the bound. It includes \(p\)-dependent coefficients in a common low-degree polynomial span.

In particular the mass guarantee cannot be made uniform on the large split-prime family just by optimizing weights in such a fixed quasipolynomial-dimensional dictionary. A domain selected using actual modular data can change \(G\) and its leverage. Positive inertia can also occur below the sufficient mass fraction, since some foreign records have zero signed weight. These distinctions matter when using the certificate to seek a worst-case algorithm. A neutral-word divisor count now bounds positivity itself across adaptive panels on a common unconditioned span. Rounded, prime-dependent restrictions and integral cuts are analyzed separately. [Native congruence cuts](NATIVE_CONGRUENCE_CUTS.md) [Native prime family](RAMIFIED_BLOCK_TRANSFER.md)

## Native checks

Each example selects a nonnegative word at a fixed energy and raw target zero. A separate exhaustive run on the signed ball certifies the unrestricted minimum.

| Degree, prime and root | Squared minimum | Feature degree | Auxiliary moduli | Constant signed sum | Verified positive sum | Recovered word |
|---|---:|---:|---|---:|---:|---|
| \(8,113,40\) | 5 | 2 | 8, largest 31 | \(-161\) | \(95\) | \(1+X+X^2+X^4+X^6\) |
| \(8,65537,64\) | 17 | 1 | 40, largest 241 | \(-2090\) | \(2677\) | \(4X^4+X^7\) |

The reported sums use the replay's short integer directions. A different eigensolver can propose another exactly verified direction. In the second example the chart contains 1,400 words and five raw-target hits; each individual congruence admits seven to 42 words. The constructor stores 16,611,210 suffix-moment entries and charges 32 prefix queries including the root. The signed-ball audit visits 384,673 words and finds 16 unrestricted minima. The second lattice also has a short analytic minimum certificate. At the conjugate root \(4\) its ideal is \((4-X)\), since \(4^8+1=65537\). For any nonzero integral \(g\), one has \(q((4-X)g)=9q(g)+4q((1-X)g)\ge17\). The latter difference is nonzero with even coefficient sum and squared norm at least two. Equality holds at \(g=1\). The automorphism \(X\mapsto X^3\) permutes signed coefficients, and \(4^3=64\). These finite runs illustrate the modular certificate, and direct enumeration is competitive on them. [Executable replay](../code/experiments/divisor_agreement_guard.py)
