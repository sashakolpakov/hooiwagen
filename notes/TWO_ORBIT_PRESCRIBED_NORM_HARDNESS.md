# Prescribed norm on two split prime orbits

Let \(n\ge4\) be a power of two, \(K=K_n=\mathbb Q(\zeta_{2n})\), and \(R=O_K\). A bar denotes complex conjugation. The input is a written fractional ideal \(I\) and the question is whether \(I\) contains \(x\) with \(x\bar x=1\).

**Theorem.** This decision problem is NP-hard under deterministic polynomial-time many-one reductions with polynomial classical advice, even when \(D=(I\bar I)^{-1}\) is squarefree and every prime in it lies over one of two odd rational primes \(p,q\) completely split in \(K\). For each part size of the source matching problem, \(n,p,q\), the two marked primes above them, and the class presentation can be fixed before the instance arrives. Both \(D\) and the allowed exponents use subsets of the two full prime orbits. The problem with Galois-invariant support or with only one rational prime remains open here.

Every perfect matching gives precisely one principal allocation and \(2n\) words. The reduction works with the factorization of \(D\) and the lattice of all relations between its charges supplied. Clearing a common rational integer denominator \(s\) gives the same decision on an integral ideal at the prescribed rational square \(s^2\). A bounded-error quantum quasipolynomial-time solver, even one which only has to return one word on representable instances, would put NP in bounded-error quantum quasipolynomial time with polynomial classical advice. For the search version, time out at the promised time and verify membership and the norm equation.

The earlier construction assigns separate rational primes to the slots of a constraint system. The proof here uses the conjugates of **one** prime to implement multiplication by one polynomial of shifts on **one other** prime orbit. The cofactor bound at the end separates these prescribed norms from shortest values. [Earlier prescribed-norm reduction](PRESCRIBED_NORM_HARDNESS.md) · [Prescribed-prime class presentations](DYADIC_WITTPIC_CLASS_STATES.md) · [Single-fiber positive result](SPLIT_FIBER_CLASS_DECODING.md)

## Matching by an identity of integer polynomials

Use three-dimensional matching on three parts of size \(d\). A mask selects the allowed triples among the \(d^3\) triples of \(\{0,\ldots,d-1\}^3\). We may use this full bit mask as the source encoding. Deleting unused elements or rejecting immediately if a part is missed also gives polynomial size when starting from an edge list. [Karp, *Reducibility among Combinatorial Problems*](https://doi.org/10.1007/978-1-4684-2001-2_9)

Put \(c_0=2d+1\), \(\lambda=(1,c_0,c_0^2)\), \(\alpha(j)=\sum_i\lambda_i j_i\), and \(F=(d-1)\sum_i\lambda_i\). Use three intervals of length \(2F+1\) starting at \(t_i=(i-1)(2F+1)\), \(1\le i\le3\). Define
\[
 H(Z)=\sum_{i=1}^3 Z^{t_i}\prod_{l\ne i}\left(\sum_{a=0}^{d-1} Z^{\lambda_l a}\right),
 \qquad L=3(2F+1),\qquad T(Z)=\sum_{k=0}^{L-1}Z^k .
\]
The polynomial \(H\) has \(3d^2\) coefficients equal to one. Each variable of \(Y(Z)\) is a bit at \(\alpha(j)\) for an allowed triple. All other coefficients are zero. The \(3d\) marked positions are
\[
 b_{i,a}=t_i+\lambda_i a+(d-1)\sum_{l\ne i}\lambda_l,\qquad 0\le a<d.
\]
At each unmarked \(0\le k<L\) give \(S(Z)\) one free bit. Its marked coefficients and its coefficients outside the interval are zero. Then
\[
                        H Y+S=T                                             \tag{1}
\]
is equivalent to choosing a perfect matching. Indeed, the coefficient of \(HY\) at \(b_{i,a}\) counts selected triples with \(j_i=a\): base-\(c_0\) digits do not carry, since all digit sums are at most \(2d-2\). All three product bands lie in their specified intervals, as \(\deg Y\le F\) and each single-band multiplier has degree at most \(F\). The marked equations force every part element to occur exactly once. Conversely, in band \(i\) **every** output position of a matching has coefficient at most one. Its \(i\)-th digit fixes the \(i\)-th element of the contributing selected triple, which fixes that triple; the other two multiplier digits are then forced. Thus \(T-HY\) is exactly the allowed binary slack. This is the carry-free part of the existing three-band construction. [Matching construction and independently tested masks](../manuscripts/power-gadget/two-strings.tex) · [Finite matching replay](../code/experiments/digit_matching.py)

## An injective range in one prime orbit

Set \(c=\log(7/2)/8\). For a split \(p\), choose \(P\mid p\), let \(\sigma(\zeta)=\zeta^5\), and put
\[
 P_i=\sigma^iP,\quad g_i=[P_i/\bar P_i],\quad 0\le i<n/2 .
\]
The \(P_i\) give one representative of each conjugate pair, since
\(\operatorname{Gal}(K/\mathbb Q)=\langle\sigma\rangle\times\langle\mathrm{bar}\rangle\).
Any nonzero relation \(\sum z_i g_i=0\) satisfies \(\|z\|_1\log p\ge cn\). More generally, for distinct conjugate pairs of degree one over possibly different primes the left side is \(\sum |z_i|\log p_i\).

For completeness, the corresponding principal unitary ideal has a generator \(u\) with \(u\bar u=1\) because every totally positive unit of \(K^+\) is a square. The ideal is nontrivial, so \(u\) is nontorsion. Its denominator ideal \(E\) has \(\log N E=\sum |z_i|\log p_i\). If \(\varphi_7(\zeta)=\zeta^7\), then \(u^7-\varphi_7u\ne0\) by iteration. Clearing by \(E^7\varphi_7(E)\) gives an integral ideal contained in \(7R\): at primes above 7 this follows from Frobenius for integral \(u\), and a pole of order \(a>0\) contributes a zero of order \(a\) after clearing. At each complex place the difference has modulus at most two. Hence \(7^n\le 2^n (NE)^8\). [Height proof and dyadic unit signatures](CLASS_COFACTOR_HEIGHT.md) · [Unit signatures, Dummit, Dummit and Kisilevsky](https://msp.org/pjm/2019/298-2/pjm-v298-n2-p03-p.pdf)

Choose dyadic \(n\) and a prime \(p\equiv1+2n\bmod 4n\) such that
\[
 n/2>L,\quad (3d^5+2L+1)\log p<cn,\quad (3d^2+1)\log p<cn/2.              \tag{2}
\]
This costs polynomial degree: Linnik's theorem gives such a residue prime \(p\le (4n)^{O(1)}\), and \(L=O(d^3)\). For example one can take \(n=\Theta((d+2)^8)\) after fixing a sufficiently large absolute constant. Small part sizes can use one fixed larger constant. Fix a residue root for \(P=(p,\zeta-r_p)\). For every candidate pair \(Y,S\) the coefficients of \(HY+S-T\) have total absolute sum at most \(3d^5+2L\). By (2),
\[
                (HY+S-T)(\sigma)\,g_0=0\quad\Longleftrightarrow\quad (1).
\]
All exponents occurring here lie in \([0,L)\); none wrap around the cyclic indexing of the \(g_i\). [Least prime in an arithmetic progression](https://academic.oup.com/plms/article-abstract/s3-64/2/265/1528322)

## The second prime and the actual ideal

Fix a second prime ideal \(Q\) of degree one in the ordinary ideal class of \(H(\sigma)P=\prod_{H_i=1}P_i\), writing the Galois group ring multiplicatively on ideals. It can be chosen over a prime \(q\equiv1+2n\bmod 4n\) with \(\log q=O(n\log n)\). Indeed, take the compositum of the Hilbert class field of \(K\) with \(K_{2n}\). The fields meet in \(K\), since the quadratic second extension is totally ramified above 2. Prescribe the designated ideal class in the first factor and the nonidentity element in the second. Thorner and Zaman's unconditional least-prime bound gives a prime of \(K\) of rational-prime norm in this Frobenius class. Here \(|D_K|=n^n\); the norm of the relative discriminant of \(K_{2n}/K\) is \(4^n\), hence so is the conductor norm of its nontrivial quadratic character. The Hilbert class characters are unramified, so Theorem 1.1 gives the claimed bit bound. As \(K/\mathbb Q\) is Galois the underlying odd prime splits completely. Its tower Frobenius gives the specified congruence modulo \(4n\). If \(q=p\) then \(H(\sigma)g_0=\pm g_i\) for some \(i\), a nonzero relation of weight at most \(3d^2+1\), contradicting (2). [Thorner and Zaman, (1-3) and Theorem 1.1](https://msp.org/ant/2017/11-5/ant-v11-n5-p04-s.pdf#page=3)

For \(Q_j=\sigma^jQ\) write \(\gamma_j=[Q_j/\bar Q_j]=\sigma^jH(\sigma)g_0\). Here \(j\) is a coefficient position, so the selection of a triple \(a\) uses \(j=\alpha(a)\). Let \(U\) be the unmarked slack sites, \(A\) the positions of the allowed triples, and set
\[
 C=\prod_{k=0}^{L-1}(P_k/\bar P_k)^{-1},\qquad
 I=C\prod_{k\in U}\bar P_k^{-1}\prod_{j\in A}\bar Q_j^{-1}.
\]
Direct multiplication shows \(D=\prod_{k\in U}P_k\bar P_k\prod_{j\in A}Q_j\bar Q_j\). An \(x\in I\) of absolute square one has principal ideal
\[
 (x)=C\prod_{k\in U}(P_k/\bar P_k)^{s_k}
       \prod_{j\in A}(Q_j/\bar Q_j)^{y_j},\qquad s_k,y_j\in\{0,1\}.
\]
To see necessity, divide the ideal by \(C\). At each named pair its two valuations are opposite, with the first at least zero and the second at least \(-1\). At every other prime both lower bounds are zero. Conversely every displayed allocation lies in \(I\) and has ideal product with its conjugate equal to \(R\). If it is principal, the real-unit square property gives a generator of absolute square one. Its possible generators of that norm differ exactly by the \(2n\) scalar roots of unity. The ordinary ideal class of the allocation is \((HY+S-T)(\sigma)g_0\). Thus the principal allocations are in bijection with perfect matchings.

**Size and uniformity.** Advise \(p,q\) and their two primitive residue roots at each \(d\); all other primes used in the reduction are their computed Galois translates. The mask enters only through \(A\). The ideals have polynomial-bit power-basis presentations. For example a common denominator \(s=pq\) clears \(I\): its lowest \(p\)-valuations are \(-1\), as are its lowest \(q\)-valuations. Every intermediate product can also be kept as a factored ideal, or formed by HNF with polynomially many input bits and arithmetic operations. To supply all relations, advise coordinates of the \(n/2\) charges of each orbit in invariant factors of the subgroup they generate. That subgroup has order at most the ordinary class number, whose logarithm is polynomial in \(n\) by Minkowski's bound and elementary ideal counting. Taking a Smith kernel produces the exact relation lattice for the selected subset. For advice indexed by input length, store the tables for all relevant \(d\) up to that length. The proof establishes the existence of this polynomial advice; it gives no polynomial-time procedure for finding \(q\) in its specified class. The search implication uses verification with rational coefficients. In fact \(sx\) is integral with coefficient length squared \(s^2\), giving polynomial-size certificates.

**A finite arithmetic check.** In degree 32 take \((p,r_p)=(193,94)\). For \(d=1\) the multiplier is \(1+Z+Z^2\). Append one unmarked tail site to both \(T\) and the slack interval so that the second prime orbit and the slack orbit both occur. A search finds \((q,r_q)=(449,24)\). In units of the independently certified order-17 class of \(P/\bar P\), the four successive charges are \(1,14,9,7\). The replay verifies generators for those equalities and for \(Q/(P_0P_1P_2)\) by exact ideal arithmetic. The class matrix, with triple bit indexing rows and slack bit indexing columns, is \(\left(\begin{smallmatrix}3&10\\10&0\end{smallmatrix}\right)\) modulo 17. The absent triple gives no norm-one word; the present triple gives one allocation with exactly 64 words. A separate run of the three-band matching replay at \(d=2\) found 175 YES and 81 NO masks among all 256 masks. The first calculation tests the ideal construction; the second tests the matching construction alone. [PARI/GP replay](../code/experiments/two_orbit_norm_packing.gp) · [Order-17 certificate](WITTPIC_ALLOCATION.md) · [Three-band replay](../code/experiments/digit_matching.py)

## Conductor extension, spurious words, and the shortest cap

For the two chosen primes, extension to **any** standard dyadic \(K_N/K_n\), of degree \(t=N/n\), preserves the answer and preserves the complete set of words up to scalar roots. Indeed \(v_2(p-1)=v_2(q-1)=\log_2(2n)\), so their orders modulo \(2N\) are exactly \(t\). Every named prime stays inert and unramified and has a single prime above it. Consequently each admissible allocation upstairs is the extension of exactly one base allocation. Extension on \(\mathrm{Cl}(K_n)\) is injective, since composing with the ideal norm multiplies by \(t\) and the dyadic class number is odd. A principal allocation therefore has a base norm-one generator \(x_0\). Each upstairs generator of the required norm is \(\xi x_0\), with \(\xi\) a scalar root of unity of \(K_N\), by the unit quotient and Kronecker's theorem. This argument uses only the ramification and splitting on the support; primes outside it have forced zero valuations after dividing by \(C R_N\). [Dyadic class number and unit arguments](PRESCRIBED_NORM_HARDNESS.md#encoding-the-clauses-in-the-actual-class-group)

Splitting can change a NO instance into a YES instance even for one binary pair. In \(K=\mathbb Q(\zeta_{64})\), take a unitary ideal \(C\) whose class \(c\) has order 17, for instance a quotient of a prime used in the cited certificate by its conjugate. In \(K'=\mathbb Q(\zeta_{128})\) choose, by the same degree-one prime theorem, a prime \(Q'\) of odd rational-prime norm in class \(\operatorname{ext}(c/2)\). Here \(c/2=9c\) and \(\bar c=-c\). Such primes may be chosen away from the finitely many primes of \(C\). Put \(P=Q'\cap K\). The rational prime splits completely in \(K'\), and taking relative norms gives \([P/\bar P]=2c\). On \(I=C^{-1}\bar P^{-1}\) the two base allocations have classes \(-c\) and \(c\). Upstairs \((C R')^{-1}Q'/\bar Q'\) has class zero and a norm-one generator in \(IR'\). The base feasibility failure thus persists under extension only with an additional condition such as inertness. [Certified degree-32 class of order 17](WITTPIC_ALLOCATION.md)

Finally put \(X=[I:xR]=1/N_K I\) for any norm-one solution, or use \(\sqrt{N_KD}\) independently of existence. Exactly
\[
                    \log X=|U|\log p+|A|\log q .
\]
The tile identity \([Q/\bar Q]=H(\sigma)g_0\) is itself a nonzero relation supported on two **distinct** rational primes. The height bound gives
\[
               \log q+3d^2\log p\ \ge\ cn,\qquad \log q>cn/2.
\]
Every YES mask has at least \(d\) allowed triples, so \(\log X\ge cnd/2\). This is intrinsic to this construction, irrespective of which advised representatives satisfy its conditions. In any extension the cofactor is \(X_N=X^t\), so \(\log X_N\ge cNd/2\). A polynomial-size extension has \(\log N=O(\log d)\) and cannot bring these instances into the shortest-vector range \(2\log X_N\le N\log N\). That necessary inequality follows by AM–GM on the embeddings of a word and Minkowski's cube bound for its lattice minimum, for **every** positive invariant metric. Scaling \(I\) to an integral ideal and the target to \(s^2\) leaves the index unchanged. Conversely, if one wants hardness only under \(\log X=O(n^{1+\varepsilon})\), any fixed \(\varepsilon>0\) is attainable by taking a large enough polynomial base degree in \(d\), since \(\log X=O(d^3 n\log n)\). The gap between these two cofactor regimes is still open. [Metric-independent shortest cofactor bound](CLASS_COFACTOR_HEIGHT.md)
