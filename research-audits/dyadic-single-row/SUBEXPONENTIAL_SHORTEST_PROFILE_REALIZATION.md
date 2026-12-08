# Realizing the profiles of short words in typical dyadic ideal classes

Alexander Kolpakov

Let \(n\ge4\) be dyadic, \(K=\mathbf Q(\zeta_{2n})\), \(F=K^+\), \(d=n/2\), and \(R=O_K\). Give a unitary ideal \(I\bar I=R\) its canonical metric \(q(x)=\operatorname{Tr}_{K/\mathbf Q}(x\bar x)/n\). The profile of \(0\ne x\in I\) is the totally positive integer \(h=x\bar x\in O_F\). Its embedding mean is \(q(x)\). Denote the squared minimum by \(\mu(I)\). Count classes uniformly in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\), of order \(H=n^{n/4}(2\pi)^{-n/2}e^{o(n)}\). All logarithms are natural. [Metric, unitary representatives and class count](FLAT_PROFILE_GRADE_AND_SPREAD.md)

**Theorem.** Outside an \(e^{-\Omega(n)}\) fraction of these classes, every profile through squared length \(n\) satisfies
\[
                  \Omega_{\rm odd}((h))\le Cn/\log n.
\]
Here \(\Omega_{\rm odd}\) counts odd prime ideals of \(F\) with multiplicity. The statement holds simultaneously for all words and unitary representatives in each retained class. Given any proposed profile satisfying the measured bound and the ideal \(I\), one can decide realization and enumerate the realizing words in \(2^{O(n/\log n)}\operatorname{poly}(\beta)\) expected time with quantum factoring. The bit size \(\beta\) includes the written ideal and proposed profile.

## Counting the exceptional classes

For an integral ideal \(J\subset O_F\), the number of eligible \(h\in J\) through mean \(n\) is at most \(e^{O(n)}(1+n^{n/4}/N_FJ)\). This follows from the real-ideal box count with dimension \(d\), unit weights and absolute-mean radius \(n\). Each \(h\) represents at most \(e^{O(n)}\) classes. Indeed \(B=(x)I^{-1}\) is integral, \(B\bar B=hR\), and \([B]=[I]^{-1}\). The norm of \((h)\) in \(F\) is at most \(n^d\) by the arithmetic-geometric mean inequality. Each split conjugate pair contributes at most \(e+1\) choices at valuation \(e\), each odd prime ideal upstairs has norm at least \(2n+1\), and every fixed prime contributes at most one choice. [Twisted real-ideal count, equation (2)](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md) · [Exact allocation count](FLAT_PROFILE_GRADE_AND_SPREAD.md#exact-finite-average-and-count)

Take \(k=\lceil A n/\log n\rceil\) for a sufficiently large absolute \(A\). Set \(\delta=1/(16A)\) and \(Y=\exp(\delta\log^2 n)\). At most \(n/(2\delta\log n)\) factors of \((h)\) have norm above \(Y\), counting multiplicity. If there are at least \(k\) odd factors of norm at most \(Y\), choose their product \(J\) using exactly \(k\) factors. Then \(h\in J\) and \(N_FJ\le Y^k\le n^{n/8}\) for sufficiently large \(n\). In summing the constant term of the real-ideal bound, at most \(n^{3n/16}\zeta_F(3/2)\le n^{3n/16}e^{O(n)}\) ideals occur.

For the reciprocal-norm term take \(z=\sqrt n\). Every odd prime ideal norm in \(F\) is \(1\) or \(-1\bmod 2n\), by the residue degree in the real cyclotomic field. Each norm has multiplicity at most \(d\). Summation along these two progressions gives \(\sum_{\mathfrak q\nmid2,\,N\mathfrak q\le Y}1/N\mathfrak q=O(\log(2Y))\). Since \(N\mathfrak q\ge2n-1\), the generating product for multisets gives
\[
 \sum_J\frac1{N_FJ}\le z^{-k}
 \prod_{\substack{\mathfrak q\nmid2\\N\mathfrak q\le Y}}
              (1-z/N\mathfrak q)^{-1}
 \le \exp(-An/2+O(\sqrt n\log(2Y))).
\]
The error is \(o(n)\). Divide the two contributions by \(H\). The first is \(n^{-n/16}e^{O(n)}\). The second is \(\exp(-An/2+O(n)+o(n))\), where the linear losses from the lattice, divisors and \(H\) are independent of \(A\). Choosing \(A\) before \(\delta\) proves the exceptional-fraction claim.

## Decision and reconstruction at a supplied profile

Check integrality, positivity at every real embedding, and the mean cap. Factor \((h)\) by factoring its rational norm and decomposing those primes in the cyclotomic fields. Polynomial-time quantum integer factoring with classical primality and product verification suffices in expected polynomial time. The norm has \(O(n\log n)\) bits under this cap. At a fixed prime of \(K\) the exponent in \(B\) must be half the exponent in \(hR\), and an odd exponent rejects. The dyadic prime has one forced allocation. At a split pair over an odd prime of exponent \(e\) in \(F\), try the \(e+1\) divisions of \(e\) between the two primes.

For each resulting ideal \(B\), the lattice \(IB\) satisfies \((IB)\overline{IB}=hR\). Apply the deterministic prescribed-norm generator algorithm to \(IB,h\). On success the generator lies in \(I\), since \(B\subset R\). Verify membership and \(x\bar x=h\). Every realizing word yields one of these allocations, and the generators for one successful ideal differ by the \(2n\) roots of unity. The bound \(2^{\Omega_{\rm odd}((h))}\) pays for every attempted allocation, including unsuccessful ones. Thus each profile of a word through \(n\) on a good class has at most \(2n\,2^{Cn/\log n}\) realizing words. On an arbitrary input, exceeding the factor budget calls for further search or an undecided result. Rejection from that budget alone requires the good-class promise. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373) · [Prior all-input allocation algorithm](../global-unconditional-audit-2026-12-06/UNARY_PROFILE_ALLOCATION_BOUND.md)

The same search accepts an ordinary marked presentation of a unary integral unimodular source. Use the orbit of a nonzero written vector to identify its rational space with \(K\), pull back the lattice to a fractional ideal \(I'\), and recover the totally positive \(\alpha\) in the metric \(\operatorname{Tr}(\alpha x\bar x)/n\) by trace pairing. Coefficient trace duality and unimodularity give \(\alpha I'\overline{I'}=R\). Use \(I'B,h/\alpha\) in the generator test and transport the result back. The physical profile \(\alpha x\bar x\) is invariant under the marked isometry to a unitary ideal. [Canonical transport on unary unimodular inputs](DETERMINISTIC_HALF_FIELD_FACTORS.md)

There is also an input-checkable quasipolynomial reconstruction test for a supplied \(h\). In Smith coordinates for the prime-pair class equation, eliminate its pivot bits modulo an odd prime and linearize the remaining Boolean equations. If their leading terms span the degree-\(k\) monomials for \(k=O(\log n)\), multiplication matrices recover all feasible allocations in the target time. This includes checking the original class equation and generator for each surviving assignment. A cyclic group can force linearly growing degree for this test, even for a unique assignment. [Boolean reductions, their arithmetic preparation, and the exact rank obstruction](BOOLEAN_REDUCTION_OF_PROFILE_ALLOCATIONS.md)

## A typical minimum bound and common split sites

For each fixed \(0<c<1/(2\pi e)\), the fraction of classes with \(\mu(I)\le cn\) is \(e^{-\Omega_c(n)}\). Indeed the positive-simplex count gives at most \((ec\sqrt n)^d e^{o(n)}\) totally positive \(h\) through mean \(cn\). Among the good classes, each profile occurring there has at most \(2^{Cn/\log n}=e^{o(n)}\) allocations, and one allocation determines one ordinary class. Division by \(H\) gives at most \((2\pi ec)^d e^{o(n)}\), in addition to the exceptional classes counted above. [Embedding cell and positive-simplex estimate](FLAT_PROFILE_GRADE_AND_SPREAD.md#primitive-hermitian-profiles-on-the-first-shell)

Choose a prime \(p\equiv1\bmod 2n\) with \(p\le n^{O(1)}\) by Linnik's theorem. For a sufficiently small fixed \(a>0\), select one prime above each of \(t=\lfloor a n/\log p\rfloor\) different conjugate pairs and let \(D\subset R\) be their product. The same choice works for all \(I\). The covolume of \(DI\) is \(p^t\le e^{an}\). Every nonzero \(x\in DI\) has \(D\mid(x)I^{-1}\), so \(x\bar x\) has positive valuation at all \(t\) contracted sites. [Least-prime bound in an arithmetic progression](https://arxiv.org/abs/2108.10878)

The order \(n/\log n\) is attained by an affordable profile on every class. Use the same choice with \(t=\lfloor a n/\log p\rfloor\), where \(0<a<\tfrac12\log(\pi e/2)\). A radius-\(\sqrt n\) ball has volume greater than \(2^n\det(DI)\) for large \(n\). Minkowski supplies \(0\ne x\in DI\) through squared length \(n\). Its profile has at least \(t\) distinct split sites and at least \(2^t\) formal allocations before the class and generator tests.

## Exponentially many profiles pass the Voronoi relevance test below twice the minimum

On all but an \(e^{-\Omega(n)}\) fraction of these classes, exponentially many distinct realized profiles occur through **\(B=7\mu(I)/4\)**. Every nonzero word through this cap is Voronoi relevant for \(I\). The count still permits prescribing \(\Omega(n/\log n)\) common split sites.

For \(\Lambda=DI\) write \(N_B=\#\{x\in\Lambda:q(x)\le B\}\), including zero. On the \(2^n\) vertices of \(\Lambda/2\Lambda\), join distinct residues when their difference has a representative of squared length at most \(B\). The maximum degree plus one is at most \(N_B\). Greedy deletion gives an independent set of size at least \(2^n/N_B\). Lift it periodically to \(\Lambda\). Two centers in different residue classes are separated by more than \(\sqrt B\). Centers in one class differ by a vector of length at least \(2\sqrt{\mu(I)}>\sqrt B\). Balls of radius \(\sqrt B/2\) around the centers form a packing. Comparing with the supremum \(\Delta_n\) of ordinary sphere-packing densities gives
\[
             N_B\ge\frac{\operatorname{vol}(B_n(\sqrt B/2))}
                               {\Delta_n\,\det\Lambda}.
\]
The Kabatiansky–Levenshtein bound gives \(\Delta_n\le2^{-0.598n}\) for all sufficiently large \(n\). The typical minimum bound gives \(\mu(I)\ge0.999n/(2\pi e)\) with exponentially small exceptions. By Stirling's formula the lower exponent per dimension before paying \(\det\Lambda\) is
\[
       0.598\log 2+\tfrac12\log(0.999\cdot7/16)+o(1)>0.0006+o(1).
\]
Choose the common split sites as before with \(a=0.0001\), so that \(\det\Lambda\le e^{0.0001n}\). Since \(\det I=1\), the elementary Minkowski ball bound gives \(\mu(I)\le(2/(\pi e)+o(1))n\), hence \(B<n\) for large \(n\). Dividing by \(2n\,2^{Cn/\log n}\) still leaves exponentially many profiles, and some one of the \(O(n)\) grades through \(B\) contains exponentially many. [Cohn–Zhao, equation (1.1), for the packing exponent](https://arxiv.org/pdf/1212.5966#page=2)

If \(x,y\in I\) in one parity class both have squared length at most \(B\) and \(y\ne\pm x\), then \((x+y)/2\) and \((x-y)/2\) are nonzero words. Their squared lengths sum to \((q(x)+q(y))/2\le B<2\mu(I)\), a contradiction. Every nonzero word counted and its negative are therefore the unique closest words to zero in their parity class. All sites other than \(0,x\) are strictly farther from \(x/2\) than these two. Their perpendicular bisector contains a neighborhood of \(x/2\) in their common Voronoi facet. Thus even the list of profiles passing the exact relevance test through \(7\mu(I)/4\) has exponential output. The argument leaves the count at the minimum alone open.

## What the exact first grade and parity determine

Choose one actual shortest word on one canonical unitary representative of each good class. Its grade is an integer in \([1,n]\). There is a common native parity space of size \(2^n\): at the unique prime above two, \(I\bar I=R\) forces \(v(I)=0\), so \(I/2I\) is canonically identified with \(R/2R\) by localization. Some one pair consisting of the true grade and the true parity occurs on at least \((1-e^{-\Omega(n)})H/(n2^n)\) classes. Any one of their represented profiles occurs on at most \(2^{Cn/\log n}\) classes by the allocation bound. Hence at this one grade and parity at least \(n^{n/4}e^{-O(n)}\) distinct profiles are genuine winners **across those inputs**. A class-independent table of all possible profiles at that pair would have to contain them. Choosing a word using its own Gram remains possible. In fact a winning parity class contains a unique antipodal minimizing pair: for two nonantipodal shortest words in that class the nonzero half-sum and half-difference would have total squared length \(\mu(I)\) by the parallelogram identity.

For all sufficiently large dyadic \(n\), a separate canonical family has \(2^{\Theta(n)}\) locally possible assignments at a single prime for **each exact first-shell profile**. A Fourier support argument identifies the unique assignment that occurs, and a scan of polynomially many reference ideals followed by a prescribed isometry test recovers a shortest word even in an arbitrary marked presentation. Thus the typical factor bound cannot be extended to every exact minimum. These examples give an instance where one can select the matching assignment using the full marked input. [Construction, complete first shell and recognition algorithm](CANONICAL_SHORTEST_PROFILE_WITH_MANY_ALLOCATIONS.md)

## What an obtuse-superbase search pays on a single shortest orbit

One selection rule uses a lattice \(E\supseteq I\) of index \(M=[E:I]\) and an upper quadratic form \(Q\ge q\) with an obtuse superbase on \(E\). If it prices one shortest word \(w\) at \(Q(w)\le\gamma\mu(I)\), the known enumeration algorithm charges \((nM+2)^{O(\gamma)}\) times polynomial bit cost. A majorant touching any supplied primitive word can be constructed from the Gram. [Midpoint facet search, equations (3), (5) and (6)](../../MIDPOINT_FACET_SEARCH.md)

First consider any full sublattice \(L\subset E\) in dimension \(n\). Set \(g_Q(L)=(\det\operatorname{Gram}_Q(L))^{1/n}\), \(M=[E:L]\), and \(m=\min_{0\ne x\in L}Q(x)\). Then
\[
                     m\le C g_Q(L)\log(2+nM).
\]
In a Euclidean orthonormal chart, a ball of radius \(\sqrt{ng_Q(L)}\) contains a cube of side \(2\sqrt{g_Q(L)}\). Some translate contains at least \(2^n\) points of \(L\) by averaging volume. Subtract one point to get \(N_{L,Q}(4ng_Q(L))\ge2^n\), where \(N\) includes zero. At \(T=m/2\), \(N_{E,Q}(T)\le2nM\) by the nonpositive inner product bound in each residue modulo \(L\). The ball growth inequality (3) gives \(2^n\le[(n+2)2nM]^{O(ng_Q(L)/m)}\). Its radius ratio is at least one since the larger ball contains a nonzero word. Taking logarithms proves the claim.

For a typical class every affordable \(w\) has \(|N_Kw|^{2/n}\ge cn\). In the basis of \(I\) its \(n\) rotations span a subgroup of index \(|N_Kw|\), since \(N_K I=1\). Hadamard's determinant inequality gives
\[
  \left(\prod_{j=0}^{n-1}Q(J^j w)\right)^{1/n}
    \ge |N_Kw|^{2/n}g_Q(I)
    \ge \frac{c'n\,\mu(I)}{\log(2+nM)} .
\]
The last inequality uses the index bound and \(Q\ge q\). This holds simultaneously for every shortest word and every choice of overgroup, basis and majorant. [Geometric mean and field norm of affordable profiles, equation (4)](TYPICAL_PROFILE_SPREAD.md#unclipped-geometric-mean-and-field-norm)

An orbit whose mean \(Q\)-energy is at most \(\gamma\mu(I)\) therefore requires \(\gamma\log(2+nM)=\Omega(n)\). **If \(Q\) preserves the mark, covering a single winner already forces this bound.** More generally, let \(\bar Q=n^{-1}\sum_{j=0}^{n-1}(J^j)^TQJ^j\) and let \(\kappa\) be the least scalar with \(\bar Q\le\kappa Q\). A chart covering one winner satisfies \(\kappa\gamma\log(2+nM)=\Omega(n)\), since \(Q(w)\le\gamma\mu(I)\) bounds its orbit mean by \(\kappa\gamma\mu(I)\). Comparison against a proposed rational \(\kappa\) is an exact matrix positivity test. Taking \(Q=q\) forces exponential index for every obtuse-superbase overgroup on these inputs. The bound concerns the parameter in the enumeration guarantee. A strongly asymmetric majorant may still select one cheap rotation. Constructing such a majorant for an unknown winner remains open.

There is also a direct **output** bound. Put \(A=(\prod_j Q(J^jw))^{1/n}\). Hadamard and the field norm give \(A\ge c n g_Q(I)\), independently of the index and of any inequality \(Q\ge q\). The cube argument yields \(N_{E,Q}(C A)\ge N_{I,Q}(C A)\ge2^n\) for an absolute \(C\ge4/c\). Apply the obtuse-superbase growth inequality (3) at \(T=A/4\), with constant ratio \(4C\). It gives \(N_{E,Q}(A/4)\ge \exp(\Omega(n))\). One of the \(M\) classes modulo \(I\) contains at least \(N_{E,Q}(A/4)/M\) of those words. Subtracting one of them produces that many distinct source words of \(Q\)-energy at most \(A\). Thus for \(\log M=o(n)\) there are exponentially many even after imposing source membership. For \(J\)-invariant \(Q\), \(A=Q(w)\): explicit ambient ball listing through one winner has exponential output at any index, and source ball listing has exponential output at subexponential index. A joint optimization that filters by the original metric before materializing the ball is outside this count.
