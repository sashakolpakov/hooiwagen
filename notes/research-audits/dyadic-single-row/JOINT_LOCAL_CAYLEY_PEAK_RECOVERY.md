# Recovering a coefficient word from local Cayley peak lists

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta]\), \(K=\mathbb Q(\zeta)\), where \(\zeta\) has order \(2n\) and \(n\ge2\) is dyadic. The input is a full submodule \(L\subset R^r\) with its coefficient metric and a positive integer cap \(B\). Put \(D=rn\). The cyclic cube pencil gives a finite cyclic quotient with a named generator. Here one can prescribe small prime quotients of \(n\) specializations of the same pencil, calculate their actual Cayley peaks, and recover **every** source word through \(B\) whose readings attain sufficiently many of those peaks. The method also accepts explicitly computed near-peak lists. One integer LLL calculation handles mutually inconsistent choices of local phases. At fixed \(r\) and inverse-polynomial prescribed agreement the cost is deterministic polynomial in the written source size. There is no assumption that an original minimum achieves the agreement, and a word returned by the decoder has its original grade checked. [Same-rank pencil](SAME_RANK_CYCLIC_CUBE.md) · [Full-modulus spectral transfer](CYCLIC_CAYLEY_SPECTRAL_GAP.md)

## Programming a common reading into the pencils

Use the positive odd radix \(H=2\lfloor\sqrt B\rfloor+1\), row \(\ell=(1,H,\ldots,H^{r-1})\), and \(e=(1,\ldots,1)^{\mathsf T}\). For \(w\in L\) through \(B\), each coefficient of each track lies between \(-\lfloor\sqrt B\rfloor\) and \(\lfloor\sqrt B\rfloor\). Hence the \(n\) integer coefficients of \(a=\ell w\) recover all \(r\) tracks by balanced division. For every embedding one has \(|\sigma a|\le r H^{r-1}\sqrt{nB}\). Use the integral bound
\[
 z=a^{2n},\qquad |\sigma z|\le A=
       (r H^{r-1}n\lceil\sqrt B\rceil)^{2n}.
\]
Taking the \(2n\)-th power removes the unknown signed rotation independently at each residue site. No power of the pencil coefficients enters \(A\).

Write \(d=[R^r:L]\). Choose distinct primes \(p\equiv1\bmod 2n\), \(p>4D+rn^2\), avoiding \(d\ell(e)\), and write \(M\) for their product. To obtain \(\log M\ge T\) for any prescribed polynomial numerical \(T\), one may simply collect \(\lceil T\rceil+1\) good primes (natural logarithms, all primes \(>3\)). These have polynomial numerical size uniformly in \(n,T,\log(2d\ell(e))\). Indeed the number of excluded primes is at most \(E=4D+rn^2+\lceil\log_2(2d\ell(e))\rceil+2\). For a desired count \(s\), Bertrand's postulate gives an auxiliary odd prime \(2(s+E)<b<4(s+E)\). In each distinct nonzero class modulo \(b\) combined with \(1\bmod 2n\), Linnik's theorem gives a prime of size \((2nb)^{O(1)}\). Discard the exceptions. Scanning and sieving integers until enough primes have been found is deterministic polynomial time. The \(n\) roots of \(X^n+1\bmod p\) can be found by scanning \(\mathbb F_p\). [Small split-prime supply used in the amplification theorem](GRADED_PRIME_AMPLIFICATION.md)

We modify the choice of \(W\) in the pencil \(F_t=dtI+W\). At each selected \(p\), choose a constant matrix \(P\in\mathrm{GL}_r(\mathbb F_p)\) with first row of \(P^{-1}\) equal to \(\ell\), every entry of \(P e_1\) nonzero, and every entry of \(P^{-1}e\) nonzero. For \(r=1\) take \(P=1\). For \(r>1\), choose \(v\) in the hyperplane \(\ell v=1\), off the coordinate hyperplanes and the line \(\mathbb F_p e\). Each coordinate hyperplane discards at most \(p^{r-2}\) choices (a zero coefficient of \(\ell\) causes no difficulty), and the line discards at most one. Take \(v\) as the first column and a basis of \(\ker\ell\) as the others. In that basis make the nonzero vector \(e-\ell(e)v\) have all coordinates one. Direct finite search of \(p^{O(r^2)}\) choices also suffices.

Prescribe, in \(\operatorname{Mat}_r(R/pR)\),
\[
           W=P\,\operatorname{diag}(\zeta+b_1,\ldots,\zeta+b_r)P^{-1},
           \qquad b_1=0 .
\]
Pick the \(b_j\in\mathbb F_p\) greedily so that the sets \(b_j+\{\omega:\omega^n=-1\}\) are pairwise disjoint. Each previous track forbids at most \(n^2\) values. The resulting ordinary matrix has \(D\) distinct eigenvalues modulo \(p\) and \(e\) has nonzero component at each. In particular every selected \(p\) is prime to the Krylov determinant. The original prescriptions at \(E_0=d(2D)!\) remain intact by adding \(E_0d\) times an integral matrix to \(W_0\) using ordinary CRT on its coefficients. Its columns still lie in \(L\). A single selected prime already guarantees a nonzero rational Krylov determinant.

At each prime order its \(n\) roots in any fixed way. Use \(n\) specializations indexed by position in these lists. For position \(j\), impose \(dt_j=-\omega_{p,j}\bmod p\) simultaneously at every selected prime, and keep the exceptional-prime progression of the original construction. These conditions are coprime. Increase each specialization to meet the original cap and ensure positive ordinary determinant. All constructed integers have polynomial binary height, including \(W\), the exceptional modulus and the \(t_j\).

At \((p,\omega)\), the ordinary matrix \(F_t\bmod p\) has one-dimensional kernel and left kernel. Its left null functional is \(w\mapsto(\ell w)(\omega)\). Thus the full cyclic label \(k\) of \(w\) at that specialization, reduced modulo \(p\), is
\[
              k=(\ell w)(\omega)/(d\ell(e))\pmod p.
\]
This uses the specified generator \(de\). The physical step vector modulo \(p\) is \(u=QF_t^{-1}de=\operatorname{adj}(F_t)e\bmod p\), including when \(p^2\mid Q\). It is a nonzero multiple of the first right eigentrack \(P e_1\) supported on the residue idempotent of \(\omega\). That idempotent has power-basis coefficients \(\omega^{-j}/n\), \(0\le j<n\), so all step coordinates are nonzero. Computing this actual \(p\)-vertex quotient walk requires no factorization of the other part of \(Q\).

## Exact peak tables and the noisy reconstruction test

At each site compute the nontrivial frequencies of maximal normalized adjacency eigenvalue of the \(p\)-vertex quotient walk with steps \(\pm u_i\bmod p\). This costs polynomial time in the numerical \(p\), including exact comparisons by real algebraic arithmetic in \(\mathbb Q(\zeta_p)^+\). Its peak list is one coset of the multiplicative stabilizer of the step multiset. For clarity, any equality of two such cosine sums gives an integral polynomial of degree less than \(p\) that vanishes at \(\zeta_p\) and has coefficient sum zero. Divisibility by \(1+T+\cdots+T^{p-1}\) forces this polynomial to vanish identically. The stabilizer has size at most \(2D\) by its action on a nonzero step, and contains the group of \(2n\)-th roots through signed rotations. Consequently the list
\[
       Y_{p,\omega}=\{(d\ell(e)k)^{2n}\bmod p:k\text{ is a local peak}\}
\]
has size at most \(r\). For alternative frequency tables, form the same powers and use their measured maximum list size \(l\ge1\). A proposed word's rotation-invariant agreement with a site is the condition \(z(\omega)\in Y_{p,\omega}\). The tables of all peaks are already rotation-invariant; for arbitrary tables the test measures agreement up to an independent local rotation. One may additionally check the original unpowered labels on every decoded word.

At each site form a monic degree-\(l\) polynomial with the listed roots by multiplying their distinct linear factors and padding by powers of \(T\). Interpolate all \(n\) local coefficient arrays in \(R/pR\) and CRT across primes. This gives one monic \(f(T)\in R[T]\) of degree \(l\), coefficients taken in centered residues modulo \(M\). Empty lists and extra zero roots from padding create no difficulty since the genuine site tables are checked at the end. For any integer \(k\ge l\), form an ordinary rank \(N=n(k+1)\) polynomial lattice with \(R\)-basis
\[
       MT^j\ (0\le j<l),\qquad f(T)T^j\ (0\le j\le k-l).
\]
Scale each power-basis coefficient block of degree \(j\) by the positive integer \(A^j\). Monicity and block triangularity give determinant root \(A^{k/2}M^{l/(k+1)}\). Ordinary LLL on this integer basis returns nonzero \(P(T)=\sum c_jT^j\) with weighted length at most \(2^{(N-1)/4} A^{k/2}M^{l/(k+1)}\). For every candidate \(z\) within the archimedean bound, normalized Parseval and Cauchy–Schwarz give
\[
 |N_{K/\mathbb Q}P(z)|^{1/n}\ \le\ \|P(z)\|_{\rm coeff}
 \ \le\ \sqrt{k+1}\Big(\sum_j A^{2j}\|c_j\|_{\rm coeff}^2\Big)^{1/2}.
\]
At every matching site \(P(z)\) lies in the degree-one prime ideal \((p,\zeta-\omega)\). All these sites are distinct, even those above a common rational prime. Therefore \(P(z)=0\) whenever the actual weight satisfies
\[
 \frac1n\sum_{(p,\omega)\ {\rm matching}}\log p\
 >\frac l{k+1}\log M+\frac k2\log A+
     \frac{n(k+1)-1}{4}\log2+\tfrac12\log(k+1).                 \tag{1}
\]
The strict test can equally be made by raising the two sides after exponentiation to a common integral power at most \(4n(k+1)\). There is no numerical logarithm assumption.

Factor \(P\) over \(K\) and retain its integral roots. For each, factor \(X^{2n}-z\) over \(K\), take the integral roots \(a\), and decode their balanced base-\(H\) coefficients. Re-encode exactly, test membership in \(L\), exclude zero, check the original cap and read the actual site agreements. Deterministic polynomial-time number-field polynomial factorization suffices. All LLL dimensions, bit sizes, input primes, false trials and verification steps are included. There are at most \(k\) proposed values of \(z\) and \(2nk\) proposed values of \(a\). The enumeration is complete for (1); it may also return verified words below that threshold, which can be discarded when deciding the prescribed agreement.

For full agreement one can take \(k=2l-1\), \(\log M>\log(2l)+nl\log 2+2l\log A\). For a coverage guarantee at agreement at least a fraction \(\delta\) of the total weight \(\log M\), take \(k+1\ge2l/\delta\) and choose \(M\) large enough that the last three terms on the right of (1) sum to less than \(\delta\log M/2\). Thus polynomial \(l\) and \(1/\delta\) cost polynomial time, with \(\log M=O((n+\log(2A))l/\delta^2)\) sufficient for the indicated choice of \(k\). Each output can report its exact agreement as the product of the matched rational primes, counting each embedding separately. An independently supplied integer product threshold then needs only an integer comparison. For full agreement and exact rank-one peak lists, one can instead reconstruct \(z\) directly: each site specifies its unique residue; if \(M>2A\), the centered CRT coefficients equal the true coefficients by Parseval, whenever there is a solution.

## What a local optimum tells us

Already \(L=\mathbb Z[i]\), \(W=i\), and \(t=8\bmod13\) can reject every global minimum on one prime quotient. Every source root has label \(k=\pm1,\pm5\) at \(\omega=5\bmod13\); the local walk has steps \(8,-1\) and their negatives. For those roots the cosine sum is \(\cos(2\pi/13)+\cos(10\pi/13)<1/2\), whereas \(k=2\) gives \(\cos(4\pi/13)+\cos(6\pi/13)>1/2\). One can take \(t\) arbitrarily large on the valid pencil progression with this residue. The full-modulus spectral transfer still holds. The example tests the local-to-global implication; the reconstruction algorithm always decides the stated joint agreement problem.

Previous CRT discrepancy windows test independently observed congruences on a named physical pair. The folded-word decoder obtains a physical word from a polynomial on its conjugates. Here the local readings come from actual Cayley quotient peaks, an adjustable left eigentrack makes them evaluations of one bounded packed scalar, and an integer polynomial recovers all source words with sufficient weighted agreement, even when the individual local phase choices disagree. This does not supply uniform agreement for an original shortest word. [CRT comparison windows](../../CRT_PACKET_PREDICTION.md) · [Folded physical word recovery](FOLDED_PHYSICAL_WORD_DECODING.md)
