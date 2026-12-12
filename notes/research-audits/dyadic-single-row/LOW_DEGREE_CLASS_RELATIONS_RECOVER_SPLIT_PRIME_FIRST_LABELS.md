# Low-degree class relations recover shortest-word labels at a split prime

Let \(n\ge4\) be a power of two, \(K=\mathbb Q(X)\) for \(X=\zeta_{2n}\), and \(R=\mathbb Z[X]\). The input is an odd prime \(p\), a root \(a\bmod p\) of order \(2n\), and a squared integer cap \(B\ge1\). Put \(P=(p,X-a)\), \(U=P/\bar P\), and \(q_0(x)=\operatorname{Tr}(x\bar x)/n\). The algorithm below tests a condition on the written ideal and a positive integer degree bound \(d\). When the test passes, it returns the entire nonzero physical ball through \(B\), including its labels in \(U/P\). For fixed \(B,d\) it takes deterministic \(2^{O_{B,d}(\log^2 n)}\operatorname{poly}(\beta)\) time, where \(\beta\) is the original bit length. One successful row that is nonzero on the whole conjugation-minus representation improves the bound to polynomial time. The test and the computation allow primes of arbitrarily large binary height.

The class-relation test below supplies the multiplicative equations and their target lists. The inversion of written equations, the search using pure powers, and the recovery from a supplied prime label have earlier proofs. [Classical inversion of group-ring character systems](../global-unconditional-audit-2026-12-06/CLASSICAL_DYADIC_INVERSION_OF_GROUP_RING_MATRIX_CHARACTERS.md) · [Fourier recovery from powers](../../FOURIER_SQUARE_RECOVERY.md) · [Decoding one residue at a binary-large prime](DECODING_ONE_RESIDUE_ON_A_BINARY_LARGE_PRIME_TWIST.md)

## Computing the rows from the ideal

Write \(\Gamma=\operatorname{Gal}(K/\mathbb Q)\) and \(j\) for complex conjugation. For every \(M=\sum_{\gamma\in\Gamma}m_\gamma\gamma\) with nonnegative integer coefficients and \(1\le |M|=\sum m_\gamma\le d\), form the fractional ideal \(J_M=\prod_\gamma(\gamma U)^{m_\gamma}\). Since \(U\bar U=R\), one has \(J_M\bar J_M=R\). Test for and compute a generator \(s_M\) satisfying \(J_M=s_M R\) and \(s_M\bar s_M=1\). Retain \(M\) exactly on success. This is the deterministic prescribed-norm generator algorithm with the written target \(1\). In particular the computed scalar has absolute value one at every archimedean embedding. There are at most \((n+1)^d\) trials. Their ideal and field arithmetic has polynomial cost in \(n,d,\beta\), with an absolute bit-height exponent. [Lenstra and Silverberg, Theorem 1.3](https://www.math.uci.edu/~asilverb/bibliography/CMorders.pdf#page=2)

The test passes when the retained multipliers together act injectively on \(\mathbb Q[\Gamma]^-\), the summand where \(j\) acts by \(-1\). Write \(\Gamma=\langle5\rangle\times\langle j\rangle\). Sending \(j\) to \(-1\) identifies this summand with \(\mathbb Q[T]/(T^{n/2}-1)\), where \(T\) acts by \(X\mapsto X^5\). Its rational field factors correspond to the divisors of the dyadic integer \(n/2\), so their number is \(\log_2 n\). Reduce each row polynomial modulo the corresponding cyclotomic factors. Every factor must have a nonzero value in some row. Selecting one such row for each uncovered factor gives \(s\le\log_2 n\) retained rows \(M_1,\ldots,M_s\). One can minimize \(s\) by storing the fewest rows needed for every covered subset and updating by union with the next row. There are only \(2^{\log_2 n}=n\) subsets, so this also finds any successful single row. On the plus summand \(1+j\) acts by two. Hence the stacked rational regular matrix with these \(s+1\) rows has column rank \(n\). Failure of the rank test leaves this method undecided.

## Computing the integer targets and the physical words

For \(v=\sum v_iX^i\in R\), let \(A(v)=n^{-1}\sum_\tau|\tau v|\). The recursive Fourier list at rational budget \(D\) contains every \(v\) with \(A(v)\le D\). Every retained \(v\) satisfies \(A(v)\le D+1/4\) and \(\sum|v_i|\le L(D+1/4)/2\), where \(L(t)\) is a finite uniform bound from Sanders's theorem at fixed \(t\). Its running time is at most \((2n+1)^{O(1+L(D+1/4))}\operatorname{poly}(\beta)\). It enumerates even and odd coefficient subsequences recursively and checks an absolute-width interval at each parent. Thus the algorithm needs neither the value of \(L(D+1/4)\) nor an asymptotic cutoff. [Recursive Fourier list and its half-turn estimate](TWO_GALOIS_DETERMINANTS_RECOVER_A_SHORTEST_GRAPH_WORD.md#a-polynomial-search-at-fixed-fourier-bounds) · [Sanders, Bounds in Cohen's Idempotent Theorem](https://doi.org/10.1007/s00041-020-09732-y)

A wanted word \(x\) has \(h=x\bar x\in R\), totally positive with \(A(h)=q_0(x)\le B\). Compute the list at \(B\) and let \(H=\max(1,\max_v\sum_i|v_i|)\) on that actual list. Then \(|\tau x|\le\sqrt H\) for every embedding. For each retained row write \(x^{M_i}=\prod_\gamma\gamma(x)^{m_\gamma}\). Its normalized target \(w_i=x^{M_i}/s_{M_i}\) belongs to \(R\). At degree \(m=|M_i|\ge2\), Cauchy–Schwarz bounds the mean absolute product of any two of its unscaled conjugate factors by \(q_0(x)\). The other \(m-2\) factors give
\[
            A(w_i)\le B H^{(m-2)/2}.
\]
For \(m=1\), the bound is \(\sqrt B\). Thus every \(w_i\) occurs in the recursive list at the ceiling of the appropriate bound, computable by integer square comparisons. These lists use just \(B,H\) and the tested degree.

Loop over the Hermitian targets \(h\) and all tuples of nonzero \(w_i\) in those lists. Reject \(h\) unless it is totally positive and \(A(h)=\operatorname{Tr}(h)/n\le B\), testing its reality first. On each tuple use the earlier deterministic capped inversion with the actual fractional lattice \(U\), the coefficient metric, and the absolute equations
\[
              x^{1+j}=h,\qquad x^{M_i}=s_{M_i}w_i \quad(1\le i\le s).
\]
The row rank was checked before the loop. The reader returns every solution in \(U\) of the stated grade, including the finitely many possible root phases, after exact verification of membership, equations and cost. For this application \(pU\subset R\) and the ordinary coordinates of any \(p x\) have absolute value at most \(p\sqrt B\), so the required dyadic precision has polynomial size in the original input. The reader has fixed-polynomial bit complexity times \(2n\) per tuple, including on all false tuples. Since the forward degrees here are bounded by \(d\), even direct exact verification of the monomials has polynomial cost in \(d\) and the written input. [Capped inversion with the original lattice and Gram](../global-unconditional-audit-2026-12-06/CLASSICAL_DYADIC_INVERSION_OF_GROUP_RING_MATRIX_CHARACTERS.md)

Deduplicate by physical coordinates and take their actual minimum when the list is nonempty. To compute prime labels, use HNF or Smith form for \(P\subset U\), of index \(p\). It gives \(U/P\simeq\mathbb F_p\) and the coordinate of every returned word in that gauge. Each genuine point supplies a tuple in the search. Every reported point has been checked directly. At a known cap containing a first, this yields the shortest words and their labels. In particular on a family of bounded actual minimum one can double the cap from one and stop at the first nonempty complete answer. There is no loop over the \(p\) residue classes.

For fixed \(B,d\), \(H\) is bounded by a constant depending only on \(B\), including contributions from all false Hermitian candidates. Every list therefore has size \(n^{O_{B,d}(1)}\), independently of \(p\). At \(s\) selected rows their Cartesian product with the Hermitian list has size \(n^{O_{B,d}(s+1)}\). Each list is computed once. The polynomial in the original bit length is charged per tuple, rather than raised to the number of rows. This gives the asserted bounds at \(s\le\log_2 n\) and at \(s=1\). Passing the test alone gives no uniform small Fourier budget at a growing minimum.

## A cubic relation on the order-seventeen class

In degree 32 let \(a=94,\ p=193,\ X=\zeta_{64}\), \(P_s=(193,X-s)\), and \(I=P_{94}/P_{154}\). This canonical ideal has ordinary class order 17 and minimum three. The degree-32 computation and the preservation of its class order and first grade in every upper dyadic field are documented separately. [Original order and minimum certificate](../../WITTPIC_ALLOCATION.md) · [Orthogonal extension to unbounded degree](../../RAMIFIED_SHELL.md#an-unbounded-degree-genuinely-nonfree-family)

Set \(\sigma(X)=X^9\) and \(z=1+X+X^2+X^{21}+X^{27}\). Its absolute norm is \(7\,189\,057=193^3\). The lift \(r=13797\equiv94\bmod193\) satisfies \(r^{32}+1\equiv z(r)\equiv0\bmod193^2\). Also \(119^9\equiv94\bmod193\), \(119^{32}\equiv-1\bmod193\), and \(z(119)\equiv0\bmod193\). The second prime is \(\sigma P_{94}\). The distinct prime powers give \(zR\subset P_{94}^2\sigma P_{94}\) and equality follows by the matching norms. Consequently
\[
          I^2\sigma I=(z/\bar z)R,\qquad (z/\bar z)\overline{(z/\bar z)}=1 .
\]
The row \(2+\sigma\) is rationally invertible because the eigenvalues of \(\sigma\) are roots of unity. The following exact integer checks include the field norm, by passing from \(a(Y)+X b(Y)\) to \(a(Y)^2-Yb(Y)^2\) at each quadratic step, \(Y=X^2\).

~~~python
def field_norm(coefficients):
    while len(coefficients) > 1:
        d = len(coefficients) // 2
        lower = [0] * d
        for parity in (0, 1):
            part = coefficients[parity::2]
            for i, a in enumerate(part):
                for j, b in enumerate(part):
                    k = i + j + parity
                    lower[k % d] += (-1)**(parity + k // d) * a * b
        coefficients = lower
    return coefficients[0]

support = (0, 1, 2, 21, 27)
p, r, s = 193, 13797, 119
assert field_norm([int(i in support) for i in range(32)]) == p**3
assert r % p == 94 and pow(r, 32, p*p) == p*p-1
assert sum(pow(r, i, p*p) for i in support) % (p*p) == 0
assert pow(s, 9, p) == 94 and pow(s, 32, p) == p-1
assert sum(pow(s, i, p) for i in support) % p == 0
~~~

In degree \(n=32e\) with \(e\) dyadic, extend \(I\) and take \(\sigma\) sending \(\zeta_{2n}\) to its ninth power. The cubic ideal identity extends verbatim and the lower packet decomposition preserves minimum three. Any split-prime presentation \(U=v I R\) in this upper field with \(v\bar v=1\) has the same minimum, and its cubic ideal still has a unitary generator. The class-prescribed prime construction supplies such presentations at arbitrarily large binary heights. The algorithm tests the cubic condition on the *new* \(U\) and recovers all its physical firsts without knowing \(v\), a transported residue or the degree-32 model. The model also has independent algorithms when its lower presentation is available. [Class-prescribed split-prime transport](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md)

On a nontrivial odd-order ordinary class \(c=[U]\), degree three is the first degree at which this particular rank test can pass. A successful degree-one row implies \(c=0\). A successful row \(\sigma+\tau\) in additive notation for classes forces \(\sigma^{-1}\tau\) to act as \(-1\) on the cyclic subgroup generated by \(c\). Conjugation acts there by \(-1\) as well. On the subgroup these elements generate, their actions define a consistent sign character since \(c\ne-c\). Extend it to a complex character of the finite abelian \(\Gamma\), for example by choosing a root when adjoining each generator. The extended character is odd and kills every passed degree-two row. It exhibits the failed rational rank after scalar extension to \(\mathbb C\). The explicit cubic example attains the boundary.
