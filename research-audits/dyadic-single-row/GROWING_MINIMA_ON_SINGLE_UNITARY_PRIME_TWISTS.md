# Growing first minima on a single split-prime twist

For every sufficiently large power of two \(n\), there is a deterministic \(2^{O(\log^2 n)}\)-time construction of a completely split prime \(p\), a prime ideal \(P\) over \(p\) in \(R=\mathbb Z[\zeta_{2n}]\), and a shortest vector of
\[
                         A=P/\bar P.
\]
In the ordinary coefficient metric \(q(x)=\sum_{j=0}^{n-1}x_j^2\), the squared minimum is \(\Theta(\log n)\). Every shortest word is integral. The ideal satisfies \(A\bar A=R\), so its coefficient lattice is integral unimodular and its squared determinant scale is one. The ordinary ideal class of \(A\) has trivial Galois stabilizer. In particular it cannot be extended, even up to a scalar, from any proper subfield.

The construction also separates two algorithmic issues. An arbitrary written split-prime twist has a deterministic exact solver polynomial in the **numerical** \(p\). The prime constructed below has \(\log p=O(\log^2 n)\). The numerical bound is essential to this runtime guarantee.

## Choosing one prime for all the short integer words

Take \(L=\lfloor c\log n\rfloor\) for a sufficiently small absolute positive \(c\). For \(0<q(y)\le L\) in \(R\), the coefficient one-norm is at most \(L\). Enumerate these words using \(L\) signed power-basis choices, allowing zero and deleting repeats. There are at most \((2n+1)^L\) words. Parseval and the arithmetic-geometric mean give \(1\le |N(y)|\le L^{n/2}\). At most
\[
                   S=(2n+1)^L\,n\lceil\log_2(2L)\rceil
\]
rational primes divide any of these norms.

Let \(m\) be the least power of two larger than \(S\). The \(m\) classes \(1+2nj\) modulo \(2nm\), \(0\le j<m\), are distinct and primitive. Linnik's theorem supplies a prime of size \((2nm)^{O(1)}\) in each. Thus some \(p\equiv1\bmod 2n\) divides none of the enumerated norms, with \(\log p\le C(L+1)\log n\) for an absolute \(C\). To construct \(p\), scan the progression, test primality and check the stored norms modulo each prime. This charges every rejected prime and needs no factorization of the norms. Exact multiplication determinants have polynomially many bits. Find \(a\) satisfying \(a^n=-1\bmod p\) by scanning residues. Since \(n\) is dyadic, \(a\) has order \(2n\). Set \(P=(p,\zeta_{2n}-a)\). [Xylouris, *On Linnik's constant*](https://arxiv.org/abs/0906.2749)

For \(n\ge 2\) the two primes \(P,\bar P\) are distinct. The integral part \(A\cap R\) is exactly \(P\). Membership of an integral \(y\ne0\) in \(P\) forces \(p\mid N(y)\), hence its grade exceeds \(L\).

## Fractional words and the additive basis bound

The existing denominator-energy theorem gives the shortest proof for these particular primes. A nonintegral \(x\in A\) has reduced denominator exactly \(\bar P\); hence \(q(x)\log_2 p\ge n/4\) once \(\log_2 p\le n\). This already exceeds any fixed multiple of \(\log n\) at the primes selected above, and allows any fixed positive \(c\) for this proof. In particular the denominator exclusion and the collision-based upper bound on the search radius were available for arbitrary coprime numerator and denominator ideals. The new use of prime selection is the matching lower bound on all integral competitors for a **single** numerator prime. The following independent estimate is stronger when \(p\le n^{O(1)}\), where it gives an \(\Omega(n)\) fractional grade. [Sharp denominator-energy bound and its minimum reduction](../../SHARP_DENOMINATOR_ENERGY_GAP.md#exact-consequences-for-numerator-and-denominator-ideals) · [Earlier consecutive-check integral ideals](../../SMALL_INDEX_IDEAL_SVP.md#a-full-conductor-family-with-growing-minimum)

For \(x\in A\setminus R\), the vector \(y=px\in R\) is supported modulo \(pR\) at the sole CRT component \(\bar P\), and that component is nonzero. Indeed \(pA\) has exponent zero there, two at \(P\), and one at each remaining prime over \(p\). Inverting the evaluation matrix at the roots of \(X^n+1\) shows that \(y_j=b a^j\bmod p\) for some \(b\ne0\). Equivalently \(\sum_{j<n} a^j X^j\) vanishes at all roots other than \(a^{-1}\) and evaluates there to \(n\).

Write \(\|t/p\|\) for distance to the nearest integer and \(H=\langle a\rangle\). With
\[
             E(b)=\frac1{|H|}\sum_{h\in H}\|bh/p\|^2,
\]
the \(n\) coefficient residues represent a half-orbit, with the other half their negatives. Consequently \(q(x)\ge nE(b)\). Choose \(\delta=1/(2C(L+1))\), enlarging \(C\) if necessary. Then \(|H|>p^\delta\). Glibichuk and Konyagin give \(kH=\mathbb F_p\) for \(k\le C_0\,4^{1/\delta}\), with an absolute \(C_0\). This explicit dependence allows \(L\) to grow. [Glibichuk–Konyagin, Corollary 1.3](https://arxiv.org/pdf/math/0702729#page=2)

For every \(t=\sum_{i=1}^k h_i\) in \(\mathbb F_p\), the triangle inequality on the circle followed by the triangle inequality in \(L^2(H)\) gives \(\sqrt{E(bt)}\le k\sqrt{E(b)}\). Here multiplying by any \(h_i\) permutes \(H\). Averaging over \(t\) gives
\[
            k^2 E(b)\ \ge\ \frac{p^2-1}{12p^2}\ \ge\ \frac1{13}
                  \qquad(p\ge5).
\]
Choose \(c\) so that \(k^2\le\sqrt n\) for all sufficiently large \(n\). Every fractional word then has grade at least \(\sqrt n/13\).

## Finding the original winner

Take the least \(s\) with \(\binom ns>p\), on the increasing side of the binomial sequence. For the primes above, \(s=O(L+1)\) since \(\binom ns\ge(n/s)^s\). Two different \(s\)-subsets of \(1,\zeta,\ldots,\zeta^{n-1}\) agree on evaluation at \(a\bmod p\). Their difference is a nonzero member of \(P\) with grade at most \(2s\). For sufficiently large \(n\) this is below \(\sqrt n/13\). Enumerate all integral words of grade at most \(2s\), test the evaluation and minimize the original squared norm over the surviving nonzero words. The enumeration returns every tie if requested. Its cost, including the prior prime construction, is \(2^{O(\log^2 n)}\). The same collision gives an \(O(\log n)\) upper bound on the minimum of **every** such twist with \(p\le \exp(C'\log^2 n)\) for fixed \(C'\).

There is also a uniform solver on all written canonical twists, covering small degrees and primes for which the fractional lower bound is insufficient. For each \(b\in\mathbb F_p\) put \(r_j=[b a^j]_p\) in centered residues. Lift \(a\) to a root \(a_2\bmod p^2\) by Hensel. Membership of \(y=px\) in \(pA\) is exactly \(y_j=r_j+p t_j\) together with \(y(a_2)=0\bmod p^2\). Since \(r(a)=0\bmod p\), the remaining constraint is a single reading
\[
             \sum_{j<n} t_j a^j=-r(a_2)/p\pmod p.
\]
Minimize \(\sum_j (r_j+p t_j)^2\) by dynamic programming on the coefficient position, the partial reading in \(\mathbb F_p\), and a bit recording whether a coordinate is nonzero. For each residue of \(t_j\bmod p\), minimize that one coordinate over its arithmetic progression. If zero is available, keep both zero and a nearest nonzero value. Backtracking and dividing by \(p\) gives a shortest vector in \(A\); the objective must be divided by \(p^2\) for its physical grade. There are \(O(np^3)\) transitions across all \(b\). Given the ideal in coefficient coordinates without \(p,a\), its reduced denominator ideal is \(\bar P\); its norm gives \(p\) and its conjugate quotient gives the residue of \(\zeta\). These are exact ideal and integer normal-form operations. A mark without the written coefficient isometry requires separate recognition.

## Ordinary class stabilizer

For \(\sigma\ne1\), \(J=A/\sigma A\) is nontrivial as an ideal. The divisor of \(A\) has a unique positive position at \(P\), and the Galois action on the primes above \(p\) is regular. We have \(J\bar J=R\); the reduced denominator \(D\) of \(J\) has norm at most \(p^2\), including multiplicities. If \(J\) were principal, a generator could be normalized to \(\theta\bar\theta=1\): its absolute square is a totally positive real unit, which in this dyadic real field is a square of a real unit. [Dyadic Witt–Picard class states, unit normalization](../../DYADIC_WITTPIC_CLASS_STATES.md)

Let \(\sigma_3(\zeta)=\zeta^3\). At the primes over 3 one has \(\theta^3=\sigma_3(\theta)\) in the residue fields, since \(\theta\) is integral there and 3 is unramified. If equality held in \(K\), iteration would give \(\theta^{3^{\operatorname{ord}(\sigma_3)}-1}=1\), contradicting \(J\ne R\). Hence the nonzero integral ideal \((\theta^3-\sigma_3\theta)D^3\sigma_3 D\) is contained in \(3R\). All conjugates of \(\theta\) have absolute value one, so
\[
                           3^n\le 2^n (ND)^4\le 2^n p^8 .
\]
The constructed \(p\) has \(\log p=O(\log^2 n)\), which contradicts this inequality for sufficiently large \(n\). Thus every \(\sigma\ne1\) moves the ordinary class. Any ideal extended from a proper subfield would have a class fixed by its nontrivial relative Galois group.

This gives a family of exact original-word computations outside every proper subfield class. The unrestricted problem includes binary-large split primes. There the additive-basis estimate degrades with \(\log p/\log n\), and a full table of \(p\) possible readings can have exponentially many entries in the written input length. [Split primes representing unitary classes](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md)
