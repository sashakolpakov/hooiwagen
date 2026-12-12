# Exact SVP for half the consecutive odd syndromes

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), and \(q(x)=\operatorname{Tr}(x\bar x)/n\), the squared coefficient norm. Let \(p\equiv1\bmod2n\) be prime and \(\omega\in\mathbb F_p\) have order \(2n\). For \(0\le k\le n\) write
\[
 I_k=\{x\in R:x(\omega^{2j-1})=0\bmod p,\ 1\le j\le k\},\qquad m=n/2.
\]
Write \(I^\#=\bar I^{-1}\) for the dual ideal in the coefficient pairing, and \(\sigma(\zeta)=-\zeta\). The indices are \([R:I_k]=p^k\).

**Theorem.** There is an element \(a\) with \(a\bar a=p\) such that for all \(0\le s\le m\)
\[
             I_{m+s}=a\,\sigma(I_s),\qquad
             I_{m-s}=a\,\sigma(I_s^\#).
\]
Consequently the exact squared minimum at \(k=m\) is \(p\); its complete shell is \(\{\zeta^j a:0\le j<2n\}\). Above and below \(m\) the full shells are obtained by applying \(a\sigma\) to those of \(I_s\) and \(I_s^\#\), respectively, and their energies are multiplied by \(p\). Both the ring degree and normalized determinant ratio are preserved by this similarity.

## The generator at half the checks

Lift the multiplicative character \(t\mapsto t^{(p-1)/(2n)}\) to \(\langle\zeta\rangle\) using \(\omega\mapsto\zeta\). Extend the lifted \(\chi\) by zero at zero and take the Jacobi sum
\[
                    a=\sum_{t\in\mathbb F_p}\chi(t)\chi(1-t).
\]
Because \(\chi\) and \(\chi^2\) are nontrivial, the classical Jacobi sum identity gives \(|a|=\sqrt p\). This also holds for each embedding, which replaces \(\chi\) by an odd power. In particular \(a\bar a=p\). [Conrad, *Gauss and Jacobi sums on finite fields*, Corollary 2.5](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf)

At the prime \(P_j=(p,\zeta-\omega^j)\), for odd \(1\le j<2n\), reduction gives
\[
              a\bmod P_j=\sum_{t\in\mathbb F_p}t^e(1-t)^e,
                     \qquad e=j(p-1)/(2n).
\]
If \(j<n\), every power in the expansion has exponent between \(1\) and \(p-2\), so the sum vanishes. If \(j>n\), exactly one power has exponent divisible by \(p-1\). Its coefficient is \((-1)^{p-1-e}\binom{e}{p-1-e}\ne0\bmod p\), and its power sum is \(-1\bmod p\). Thus \(a\in I_m\), and the norms \(|N(a)|=p^m=[R:I_m]\) prove \((a)=I_m\). The factorization here is an instance of the classical Stickelberger description of Jacobi sums. The binomial calculation identifies exactly the needed half in the chosen root convention. [Jacobi sums and their ideal factorization](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/800A4343A2955C7D446B69063EB07BFC/S0008439500005786a.pdf)

Multiplying \(I_m\) by \(\sigma(I_s)\) adds the disjoint prime labels \(n+1,n+3,\ldots,n+2s-1\), proving the upper formula. More generally \(I_{n-k}=pI_k^\#\) because its labels are exactly the complement of the negatives of the first \(k\) labels. Dualizing the upper formula now gives the lower one, using \(p/\bar a=a\).

The squared minimum at half needs no character computation. To recover a generator in polynomial bit time, construct \(I_m\) from the checks and use the prescribed-generator algorithm on \(I_m,p\). Its hypothesis \(I_m\bar I_m=(p)\) holds, and the Jacobi sum proves success. Any returned generator differs from \(a\) by a root of unity. This works even when the numerical \(p\)-term sum is too large to evaluate. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

## A two-sided quasipolynomial range and its boundary

If \(p^s\le\exp(C\log^2 n)\) for fixed \(C\), there is a deterministic \(n^{O_C(\log n)}\operatorname{poly}(\ell)\) algorithm for the exact minimum and all minimizers in both windows. On the upper side use the small-index coefficient-ideal algorithm for \(I_s\). On the lower side enumerate the \(p^s\) cosets of \(R\) in \(I_s^\#\), by Smith form. The nearest point to zero in each nonzero coset is obtained by centering each rational coefficient. Since \(pR\subseteq I_s\), its denominators divide the odd prime \(p\), so there are no coordinate ties. In the zero coset the shortest nonzero words are the signed monomials. Compare the energies and apply the similarity.

The same conclusion holds for promised hidden-basis inputs \((G,J)\). On the upper side \(G/p\) is the integral Gram of a lattice isometric to an index-\(p^s\) coefficient ideal. On the lower side the scaled dual Gram \(pG^{-1}\) has that property, with action \(J^{-\mathsf T}\). Recover its ambient orthonormal coefficient basis by the small-index recognition theorem and dualize to obtain the superlattice needed for centering. The transformations are rational changes of basis with the indicated metric scalings. When the split prime is omitted but \(k>0\), recover \(p\) and \(k\) by testing \(\det G=p^{2k}\) for \(1\le k\le n\) with integer roots and primality tests. [Recovering a hidden coefficient chart](SMALL_INDEX_IDEAL_SVP.md)

For every sufficiently large dyadic \(n\), Linnik's theorem allows \(p\le n^A\) for some absolute \(A\). Taking \(s=\lfloor\log_2 n\rfloor\) gives \(k=n/2+s\) with raw index \(p^{n/2+s}\), exact deterministic quasipolynomial search, squared minimum \(\Theta(p\log n)\), and normalized determinant ratio \(\Theta(\log n)\). These minimum bounds follow from the small-index collision upper bound and the \(2s+1\) Lee lower bound on \(I_s\). [Small-index upper and lower bounds](SMALL_INDEX_IDEAL_SVP.md#a-full-conductor-family-with-growing-minimum)

**A closed form below half.** If \(p^s<((2+\sqrt5)/2)^{n/4}\), the complete shortest shell of \(I_{m-s}\) is exactly the \(2n\) rotations of \(a\), and the squared minimum is \(p\). Indeed \(I_s^\#\) is an overideal of \(R\) of odd index \(p^s\), so the denominator theorem rules out every other word through squared length one. This gives deterministic polynomial-time search from the supplied checks, including the interval \(p\asymp 2^{n/4}\) for \(s=1\) and large \(n\). [Denominator theorem, sharp even case and odd refinement](SMALL_DENOMINATOR_SVP.md)

The same closed form holds after deleting any \(s\) of the half-set's checks. Dividing the resulting ideal by \(a\) gives a coefficient overideal of odd index \(p^s\). Its complete shortest shell is the coefficient units in the stated range. For the consecutive family in degree 64 with \(p=65537\), the squared minima at 31, 32 and 33 checks are \(65537,65537,196611\). [Exact example](../code/experiments/small_denominator_svp.py)

**An exponential range below half.** The lower window satisfies \(R\subset I_s^\#\), so its squared minimum is at most one, its determinant scale is \(p^{-2s/n}\), and its Hermitian value ideal contains the rational cap one. The shifted-value theorem therefore gives bounded-error quantum \(n^{O(\log n)}\operatorname{poly}(\ell)\) recovery of the complete shortest shell whenever \(p^s\le1.7342^{n/2}\), including equality. Clear Gram denominators by scaling both the metric and the cap, apply the theorem, and transport by the Jacobi similarity. The same argument applies to arbitrary deleted checks. For \(s=1\) and \(p\) within constant factors of \(2^{n/4}\), the ratio is bounded by \(\sqrt2+o(1)\). This solves the half-minus-one family at those prime sizes. The half-plus-one family below retains the single-check problem. [Shifted-value theorem](SHIFTED_TRACE_BOUND_EXACT_SVP.md)

At arbitrary prime bit length even \(k=n/2+1\) contains the entire single-check numerical problem: for every supplied \(p,\omega\),
\[
                  \mu(I_{n/2+1})=p\,\mu(I_1).
\]
The conversion of inputs requires only the additional root checks, and recovery of a vector uses the polynomial-bit generator above. For the known distribution of primes of size about \(2^{n/4}\) on which the single-check minimum is \(\Theta(n)\) and its determinant scale is bounded, the half-plus-one family therefore has \(\mu=\Theta(np)\) and the same \(\Theta(n)\) determinant ratio. Thus a linear number of visible consecutive checks can coexist with the unresolved single-check problem at the original normalized difficulty. [Single-check family](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## What an equality locator determines

For \(h=2k+1\le n\), equality in the Lee lower bound at Euclidean energy \(h\) forces \(h\) distinct signed unit entries, since integer squared norm dominates Lee weight with equality only at \(0,\pm1\). Encode the signed entries as locators \(a=\pm\omega^i\) and put \(P(Z)=\prod_a(Z-a)\). The first \(k\) odd power sums vanish. Newton's identities then make the first \(k\) odd elementary coefficients vanish: at an odd index the even power sums multiply earlier odd elementary coefficients, and the odd power sums are zero. Hence
\[
                     P(Z)=ZQ(Z^2)+c,\qquad c\ne0 .
\]
The support alone fixes its squared-locator polynomial \(F(T)=\prod_i(1-T/\omega^{2i})\). Necessarily \(F(T)=1-T(Q(T)/c)^2\), by \(P(Z)P(-Z)/c^2\). Conversely, if \((1-F(T))/T=H(T)^2\) over \(\mathbb F_p\), the root on each support position with square \(u=\omega^{2i}\) is \(a=-1/H(u)\), up to simultaneously changing all signs. The resulting \(1+ZH(Z^2)\) has precisely the specified roots and the required odd power sums by Newton's identities. This gives a polynomial sign reconstruction test for a supplied support.

Enumerating a tiny omitted support would make that test cheap, but such equality is arithmetically impossible here. For any zero-syndrome word of energy \(h\), \(p^k\) divides its nonzero field norm and AM–GM gives \(|N(x)|\le h^{n/2}\). Since \(p\ge2n+1\) and \(h\le n\), necessarily
\[
                      n-h\ \ge\ \frac{n\log 2}{\log(2n)}-1 .
\]
In particular omitting \(O(\log n)\) positions cannot produce equality for large \(n\). The Jacobi formula instead recovers an actual optimizer throughout the half-check range stated above.

## Exact finite replay

At \(n=8,p=17\), independent exact enumeration for \(k=3,4,5\) gives squared minima \(12,17,51\) and shell sizes \(16,16,32\). The replay computes the Jacobi sum, tests its similarity Gram, and checks equality of the three ideal bases, including the dual. At \(n=64,p=257,k=35\), the small \(s=3\) word of squared norm seven meets the Lee lower bound. Its transported word attains the exact high-redundancy minimum \(1799\) with ratio \(7/257^{3/32}=4.1607038975\ldots\). [PARI/GP replay](../code/experiments/jacobi_half_syndrome.gp)
