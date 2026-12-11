# Finding a unitary reference ideal in bounded integral words

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge4\), write \(K=\operatorname{Frac}R\), and use the coefficient norm \(q(x)=\operatorname{Tr}(x\bar x)/n\). The input is a unitary fractional ideal \(U\bar U=R\), a positive integer squared cap \(B\), and a support budget \(s\). In particular one may give just a split prime \(p\) and a root \(a\) of order \(2n\), defining \(U=P/\bar P\) with \(P=(p,\zeta_{2n}-a)\). A scalar \(t\) with \(t\bar t=1\) is an isometry in this metric.

Suppose the ball contains a nonzero word and there exists a unitary chart
\[
           tU=V=A/\bar A,\quad (A,\bar A)=R,\quad
           \omega(A)\le s,\quad (NA)^{4B}<2^n.                 \tag{1}
\]
Here \(A\) is integral and \(\omega\) counts its distinct prime ideals, including all residue degrees. The algorithm acquires a chart from the input and returns the entire physical ball through \(B\). Its expected quantum bit cost is
\[
          n^{O(1+B+s)}\operatorname{poly}(\beta)
          \qquad(1\le B\le n).
\]
Only integer factoring uses quantum computation. A deterministic version searches over rational primes up to a numerical cutoff \(D\), with an additional \(\operatorname{poly}(D)\) factor and the corresponding restriction on its coverage. The size of \(NA\) can exceed every quasipolynomial in \(n\) in both versions. The algorithm uses the written \(U,B,s\).

## Acquisition and certificate

Enumerate the nonzero integer coefficient words \(w\in R\) with \(q(w)\le B\). There are at most \((2n+1)^B\), since the sum of absolute integer coefficients is at most \(B\). Each \(w\) has \(1\le |Nw|\le B^{n/2}\). Factor its norm, decompose the primes in the written cyclotomic ring, and obtain the exponents in \((w)\) by exact ideal arithmetic. Verify primality and multiplication of the factors and retry incomplete factorizations. At odd primes, finite-field polynomial factorization with verification and random retries suffices. The prime above two is known. The deterministic variant uses trial division through \(D\) and deterministic finite-field factorization polynomial in the numerical characteristic. It discovers every qualifying chart whose numerator is supported over rational primes up to \(D\). [Shor's factoring algorithm](https://arxiv.org/abs/quant-ph/9508027)

Enumerate every divisor \(A\mid(w)\) supported on at most \(s\) of the available prime ideals, including \(A=R\). The sum of all exponents is at most \(\log_2|Nw|\), so the cost per word is \(n^{O(1+s)}\operatorname{poly}(\beta)\) for \(B\le n\). Test coprimality and the integer inequality in (1). On any passing divisor, ask the prescribed-generator algorithm for \(tR=(A/\bar A)U^{-1}\), \(t\bar t=1\). The ideal times its conjugate is \(R\) as required. Stop this search on the first successful generator. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

Every \(y\in V\) has denominator ideal dividing \(\bar A\). A nonintegral word with \(q(y)\le B\) would have denominator norm at least \(2^{n/(4B)}\), contradicting (1). Consequently the cap on \(V\) is precisely the integer coefficient ball intersected with \(A=V\cap R\). On any recovered chart, enumerate that intersection and return \(t^{-1}w\) for each member, with the origin if requested. An attained chart certifies the answer even when the ball contains only the origin. If (1) holds and \(x\in U\) is nonzero through \(B\), the enumeration has visited \(w=tx\in A\), so the required \(A\mid(w)\) occurs. Failure to find a chart leaves the unrestricted problem undecided. At a split-prime input each returned word has its original label by integer normal form for \(P\subset U\), of index \(p\). [Denominator bound and integral intersection](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

One may run successive caps and keep the first nonempty result certified by a passing chart. A success lists the *whole* ball at its own cap, so earlier undecided trials cannot hide a cheaper word. For \(B,s=O(\log n)\) the cost is \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\). The bit-length exponent is fixed even when \(p\) is binary large. The earlier trellis chart search enumerates all denominator ideals up to its numerical norm budget. The divisor search here instead bounds the number of choices inside already enumerated integral words. [Power-basis trellis and numerical-height search](POWER_BASIS_TRELLIS_WIDTH_AND_PRIME_LABEL_SEARCH.md)

## Several Galois products

Take \(B,d\) fixed. For each nonnegative group-ring element \(M\) of degree \(1\le m\le d\), write \(J_M=U^M\), with the superscript denoting a product of Galois conjugates. Compute the bounded Fourier list for the integral Hermitian value \(h=x\bar x\), as in the low-degree class-relation algorithm. Its maximum coefficient absolute sum, increased to at least one, gives an input-computed \(H=O_B(1)\) with \(||h||_{\rm house}\le H\) for every cap word. The unitary image of \(x^M\) then has squared coefficient norm at most \(Q_M=B H^{m-1}\). Indeed one conjugate of \(h\) has mean \(q(x)\le B\), and each other factor has maximum \(H\). [Fourier list, full-rank criterion and original-coordinate inversion](LOW_DEGREE_CLASS_RELATIONS_RECOVER_SPLIT_PRIME_FIRST_LABELS.md)

On each row run the divisor search at \(Q_M\) on \(J_M\). Retain one successful transport \(t_M J_M=A_M/\bar A_M\). It certifies that **every** original cap word has \(w_M=t_M x^M\in A_M\cap R\), with \(q(w_M)\le Q_M\). Consequently any passing transport works for that row irrespective of which trial word led to it. Before multiplying target lists, select at most \(\log_2 n\) rows that jointly cover the rational conjugation-minus factors, if possible. Loop over their integer target lists and the Hermitian list. Invert the equations \(x^M=w_M/t_M\) and \(x\bar x=h\) in the original lattice by the cited classical matrix-character algorithm, and verify the outputs. A passing rank test certifies the complete ball. If it is nonempty, every row admitting (1) at its stated \(Q_M\) is discovered. The rank test therefore succeeds whenever those rows cover the minus factors.

For \(s=O(\log n)\), the divisors cost \(n^{O_{B,d}(1+s)}\operatorname{poly}(\beta)\) per row. Once the transports have been fixed, each selected row contributes only \(n^{O_{B,d}(1)}\) target values. The number of divisor choices is never raised to the number of selected rows. The total expected quantum cost is \(2^{O_{B,d}(\log^2 n)}\operatorname{poly}(\beta)\). The deterministic small-characteristic version applies with the same change to its discovery guarantee.

## A family outside both small-norm charts and bounded-degree principal relations

Let \(f\) tend to infinity through powers of two, \(n=f^2\), and \(R_f=\mathbb Z[\zeta_{2f}]\subset R\). Choose the least primes \(p_0\equiv1+2f\pmod{4f}\) and \(p_1\equiv1\pmod{2n}\). The progressions are distinct at these primes, and Linnik's bound makes both numerical primes polynomial in \(f,n\) respectively. Take any degree-one prime \(Q\mid p_0\) of \(R_f\) and any degree-one prime \(T\mid p_1\) of \(R\). The order of \(p_0\) modulo \(2n\) is \(n/f=f\), by the valuation of successive dyadic squarings. Thus \(Q R\) is prime of norm \(p_0^f\). Set \(A=(QR)T\) and \(V=A/\bar A\). Its numerator is reduced, has two prime factors, and satisfies \(\log NA=\Theta(\sqrt n\log n)\). [Least primes in arithmetic progressions](https://arxiv.org/abs/0906.2749)

Fix an integer \(k\) larger than the exponents in the two prime bounds. For large \(f\), more than \(p_0\) sums of \(k\) distinct power-basis elements are available in \(R_f\), and more than \(p_1\) in \(R\). A difference of two colliding sums at each prime gives nonzero \(v_0\in Q,v_1\in T\) of squared coefficient norms at most \(2k\). Moreover \(v_0\) has house at most \(2k\). Hence \(v_0v_1\in A\) has \(q(v_0v_1)\le (2k)^3=B\), a fixed integer. The inequality \((NA)^{4B}<2^n\) holds for all sufficiently large \(f\). Every split-prime presentation of this class is isometric by unitary scalar transport and the deterministic version recovers its entire ball. At fixed \(B,s=2\) this takes polynomial time, including on arbitrarily tall input primes. No lower-field model or class coordinates are supplied. [Actual transport to one split prime](HIDDEN_UNIMODULAR_REDUCTION_TO_ONE_SPLIT_PRIME.md)

To compare the acquisition guarantees, use the earlier bound \(\log N\operatorname{den}(u)\ge cn\) for any norm-one field element of infinite order, where \(c=\log(7/2)/8\). A unitary quotient of two ideals in the same ordinary ideal class has a norm-one generator by the real-unit signature theorem. If \(A'/\bar A'\) were in this class with \(\log NA'+\log NA<cn\), that generator would have denominator norm at most \(NA'\,NA\). It would be a root of unity, so the two fractional ideals are equal and their reduced positive numerators coincide. In particular no reference of norm \(\exp(O(\log^2 n))\) lies in this class for large \(n\). The class has trivial Galois stabilizer: a stabilizer would similarly have to fix \(V\) literally since \(2\log NA<cn\), and the unique positive valuation over the completely split \(p_1\) fixes the automorphism. Thus the class cannot be extended from any proper subfield. [Height of a nontrivial unitary phase](../../CLASS_COFACTOR_HEIGHT.md)

Finally, for every fixed \(d\), a positive row \(M\) of degree at most \(d\) making \(V^M\) principal would give a norm-one generator of denominator norm at most \((NA)^d<e^{cn}\). It follows that \(V^M=R\). At the orbit over \(p_1\) the exponents are exactly the coefficients of \(M(1-j)\), with \(j\) complex conjugation. They all vanish. Thus all such principal rows act as zero on the rational minus summand, a failure of the whole principal-row test. The two-prime divisor chart passes already in degree one.

### Growing minimum in the same construction

Keep \(n=f^2\), \(p_1\) and \(T\). Put \(k=\log_2 f\) and change the choice of \(p_0\). All nonzero integral words \(v\in R_f\) of grade at most \(k\) have \(1\le |Nv|\le k^{f/2}\). The number of rational primes dividing at least one such norm is at most
\[
          H_*=(2f+1)^k\bigl(1+f\lceil\log_2(k+1)\rceil\bigr).
\]
Choose the least power of two \(Q_*>16f(H_*+1)\). Its upper half contains more than \(H_*\) distinct odd residues congruent to \(1+2f\bmod 4f\). Linnik's bound supplies a distinct prime at most \(Q_*^{O(1)}\) in every one of those residue classes modulo \(Q_*\). Each prime is at least \(Q_*/2\). Choose one avoiding all the listed norms. This gives \(\log p_0=\Theta(\log^2 f)\) and retains the required residue degree \(f\) upstairs. These choices can themselves be made at deterministic quasipolynomial cost by enumerating the words, computing their nonzero norms, and testing numerical primes and divisibility. The same short-word avoidance idea at a split place has been used for logarithmic integral minima. [Prime avoidance for integral words](STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md)

Every nonzero word of \(Q\) now has grade greater than \(k\). For \(u=\lceil Ck\rceil\) with sufficiently large fixed \(C\), \(\binom f u>p_0\), so a subset collision gives \(v_0\in Q\) of grade at most \(2u\). In the upper field every word of \(QR\) has disjoint power-basis packets in \(Q\), and its grade is the sum of their grades. Thus any nonzero integral word in \(A\subset QR\) costs more than \(k\). At the second prime take a subset collision \(v_1\in T\) with house at most \(2k_1\) for a fixed \(k_1\) independent of \(f\). The product \(v_0v_1\in A\) has grade at most \(B=2u(2k_1)^2\). Here \(\log NA=\Theta(\sqrt n\log^2 n)\), and \(4B\log_2 NA=O(\sqrt n\log^3 n)<n\) eventually. Therefore the whole cap in \(V\) is integral and
\[
           \mu(V)=\Theta(\log n).
\]
Both rational support primes are at most \(D=\exp(O(\log^2 n))\). The deterministic algorithm from the original split-prime input consequently recovers every first in \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) using the fixed family bounds. The preceding class comparisons all persist, since \(\log NA=o(n)\) and the split marker is unchanged. The older recognition algorithm based on the product of *underlying rational primes with multiplicity* also solves both explicit families: that product for \(V\) is \((p_0p_1)^2\). These examples separate the divisor method from the absolute-norm chart search and the bounded-degree principal-row test. The general divisor algorithm also allows binary-large rational prime factors of a trial word and unbounded valuations within its norm, charged through the support count. [Earlier signed-prime-product solver and hidden recognition](../../DYADIC_PRIME_IDEAL_CVP.md)

There is a separate restriction on every degree-one certificate of the form (1). Write \(g=\mu(V)\le B\). If \(k=\lfloor(g-1)/2\rfloor\ge1\), then all weight-\(k\) subset sums are distinct modulo \(A\), since a collision would give a nonzero word in \(A\subset V\) of grade at most \(2k<g\). Hence \(4g\log_2\binom nk<n\). For growing \(g\), using \(\binom nk\ge(n/k)^k\) first gives \(g=O(\sqrt n)\) (as \(g\le n\)), then \(g=O(\sqrt{n/\log n})\). This obstruction concerns the chart inequality even with unbounded divisor-search time. The algorithm proved above has its own integer-ball enumeration cost. At an unrestricted first grade neither the few-prime transport nor the multirow test has a proved covering guarantee.

## Exact 451-bit split-prime example

Take \(n=128\), \(a=12\), \(q_*=257\), \(p=(12^{128}+1)/257\), and \(X=\zeta_{256}\). PARI/GP's \(\mathtt{isprime}\) verified \(p\), and \(\mathtt{znorder}\) returned 256 for 12 at both primes. Set \(P=(p,X-12)\), \(Q=(257,X-12)\). The resultant and the two evaluations give \((12-X)=PQ\). Consequently \(U=P/\bar P=u(\bar Q/Q)\) for \(u=(12-X)/(12-X^{-1})\). This gives an independently checkable scalar to verify the output of the chart search. The original input needs only \(p,12\).

At cap three, \(257^{12}<2^{128}\). The complete nonzero cap of \(\bar Q/Q\) consists of integral signed triples in \(\bar Q\), since the distinct signed powers of 12 modulo 257 exclude weight one and two. One integral word in the unconditioned search is \(1-X+X^{61}\). Its absolute norm is \(642524442145318913=257^2\cdot14081\cdot690859777\), and its evaluation at \(12^{-1}\bmod257\) vanishes. Factoring this norm and testing its prime ideal divisors presents \(A=\bar Q\) to the search.

For each signed triple \(w\), take the original label convention \(t=(puw)(12^{-1})\bmod p\). The geometric series for \(p/(12-X^{-1})\) gives the common multiplier \((12-12^{-1})128\cdot12^{127}/257\bmod p\) on \(w(12^{-1})\). Enumerating every triple with positive constant coefficient found 126. Each signed rotation orbit gives exactly three such representatives and contains 256 physical words. Thus the original minimum is three and there are \(10\,752\) shortest words in 42 orbits. The label computation returned \(10\,752\) distinct nonzero residues, with least ordinary residue \(91442970896680832\) in this gauge.

~~~python
from itertools import combinations, product

n, a, q = 128, 12, 257
p = (a**n + 1) // q
small = [pow(pow(a, -1, q), j, q) for j in range(n)]
root = pow(a, -1, p)
large = [pow(root, j, p) for j in range(n)]
multiplier = (a-root)*n*pow(a, n-1, p)*pow(q, -1, p) % p

anchored = []
for i, j in combinations(range(1, n), 2):
    for s, t in product((1, -1), repeat=2):
        if (1 + s*small[i] + t*small[j]) % q == 0:
            anchored.append(multiplier * (1 + s*large[i] + t*large[j]) % p)
rotations = [pow(root, e, p) for e in range(2*n)]
labels = {b*r % p for b in anchored for r in rotations}
assert len(anchored) == 126 and len(labels) == 10752
assert min(labels) == 91442970896680832
~~~
