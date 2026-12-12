# Hecke arithmetic of odd rotation-orbit counts on unimodular lattices

Alexander Kolpakov

Let \(L\) be a positive integral unimodular lattice of ordinary dimension \(D=rn\), with an isometric scalar \(J\) having minimal polynomial \(X^n+1\), \(n\ge2\) dyadic. At odd \(g>0\), write \(b_g=\#\{x\in L:q(x)=g\}/(2n)\bmod2\). **All these bits are determined by the odd bits at grades at most \(d=\max(1,\lfloor D/12\rfloor)\).** The odd bits of a lattice of minimum greater than \(d\) vanish at every grade. Certain factorizations of \(g\) force \(b_g=0\) on *every* such lattice, without any information about its first shell. A separate signed-coordinate criterion below computes all the bits directly, even on large-index glues. These statements concern the individual grade. A cumulative query at a binary-large cap requires a summation algorithm of its own.

## A short initial segment, using the shadow

Normalize the theta variable so that the exponents are squared lengths. Put \(\theta_3=1+2Z,\ Z=\sum_{a\ge1}q^{a^2}\), and \(\Delta_8=\theta_2^4\theta_4^4/16\). An even lattice has zero odd series, so suppose \(L\) is odd. The usual theta-group and shadow expansions, with \(m=\lfloor D/8\rfloor\), are
\[
 \Theta_L=\sum_{j=0}^m A_j\theta_3^{D-8j}\Delta_8^j,\qquad
 \Theta_{\rm sh}=\sum_{j=0}^m(-1)^j16^{-j} A_j
           \theta_2^{D-8j}\theta_4(q^2)^{8j}.
\]
The first expansion is triangular with diagonal one since \(\Delta_8=q+\cdots\), and \(A_0=1\). Here the shadow is \(L_{\rm even}^{\#}\setminus L\). [Gaborit, equations (3)–(4)](https://link.springer.com/content/pdf/10.1007/s00013-006-1164-5.pdf#page=2)

Nonzero vectors in \(L\) have free rotation orbits. The binomial theorem gives \(\theta_3^D\equiv1\bmod 2n\), so triangular elimination of \(\Theta_L-\theta_3^D\) gives \(A_j\in2n\mathbb Z\) for \(j>0\). The shadow is also \(J\)-stable and excludes zero, hence **all** its shell sizes are multiples of \(2n\). Its \(j\)-th term has leading factor
\[
   (-1)^j\,2^{D-12j} A_j\, q^{D/4-2j}
\]
times an integral series with constant one, using \(\theta_2=2q^{1/4}\sum_{a\ge0}q^{a(a+1)}\). The leading exponents strictly increase as \(j\) decreases. Subtract in that order to obtain \(2^{D-12j}A_j\in2n\mathbb Z\) for each \(j\). In particular \(A_j/(2n)\) is even if \(12j>D\).

Write \(\delta=\sum_{a>0,\ a\ {\rm odd}}q^{a^2}\) in \(\mathbb F_2[[q]]\). Frobenius gives \(\Delta_8\bmod2=\delta\), and \(\delta\) is also the mod-two reduction of the classical level-one discriminant series in the formal variable \(q\). For \(k\ge3\), \(2^k\binom Dk\) is divisible by \(4n\), by \(v_2\binom Dk\ge v_2(D)-v_2(k)\). Thus \((\theta_3^D-1)/(2n)\bmod2=(r\bmod2)(Z+Z^2)\); its odd part is \((r\bmod2)\delta\). Every exponent of \(\delta^j\) has parity \(j\). Consequently
\[
 F_L(q):=\sum_{g>0,\ g\ {\rm odd}} b_gq^g
  =(r\bmod2)\delta+
  \sum_{\substack{1\le j\le D/12\\ j\ {\rm odd}}}
       \left(\frac{A_j}{2n}\bmod2\right)\delta^j .                    \tag{1}
\]
Since \(\delta^j=q^j+\cdots\), its polynomial coefficients follow successively from the odd \(b_g\) through \(d\). When \(D<12\), (1) already fixes the polynomial from the rank. The initial segment generally carries class information. For instance in degree 256 the canonical ideal with exactly one orbit of grade three has \(b_1=0,b_3=1\); the cubic ideal of the same degree has \(b_1=1,b_3=0\). [Explicit class and exact first orbit](CANONICAL_SHORTER_ARMS_IN_THE_CORRECT_BINARY_CLASS.md)

If a lower bound \(\nu\) on the first odd grade is certified, every seed at \(g<\nu\) is known to be zero. Thus only the odd \(g\in[\nu,d]\) may require measurement. A lower bound \(s\) on the squared shadow minimum further forces \(A_j=0\) when \(D/4-2j<s\) by the same leading-term argument. Use \(d=\max(1,\min(\lfloor D/12\rfloor,\lfloor(D-4s)/8\rfloor))\) in this case. In particular a lattice meeting the usual extremal minimum \(2\lfloor D/24\rfloor+2\) has every odd orbit bit zero, since this minimum exceeds \(\max(1,\lfloor D/12\rfloor)\). A near-extremal lower bound can leave a few undetermined bits. An ordinary witness gives an upper bound on its grade; the use of \(\nu,s\) here requires lower bounds.

Conversely, an integral unimodular target whose **first nonzero odd orbit bit** is at \(g>1\) must have ordinary dimension at least \(12g\). This holds even if smaller odd grades contain a positive even number of orbits. A compiler preserving that empty parity prefix and the same numerical grade must pay this dimension on binary-large \(g\).

## An unconditional zero test from the prime exponents

For odd \(j=\sum_i\beta_i 2^i\) define \(h(j)=\sum_{i\ge0}2^i(\beta_{2i+1}+\beta_{2i+2})\). Let \(H_d=\max_{j\le d,\ j\ {\rm odd}}h(j)=O(\sqrt d)\). Nicolas and Serre prove that any product of \(1+H_d\) odd-prime Hecke operators kills every odd polynomial in \(\delta\) of degree at most \(d\). If its nonzero powers are already known, one can instead use the maximum of their individual \(h(j)\). [Nicolas and Serre, §4.1 and Theorem 5.1](https://www.numdam.org/articles/10.1016/j.crma.2012.03.013/)

For \(g=\prod p^{a_p}\) odd, put
\[
       w(g)=\sum_{p\mid g} \big(2^{v_2(a_p+1)}-1\big).
\]
Then **\(w(g)>H_d\) implies \(b_g=0\)**. Indeed, modulo two \(T_{p^a}=P_a(T_p)\) with \(P_0=1,P_1=X,P_{a+1}=XP_a+P_{a-1}\). The Laurent identity \(P_a(Y+Y^{-1})=(Y^{a+1}+Y^{-a-1})/(Y+Y^{-1})\) gives \(P_{2u+1}=XP_u^2\); every \(P_{2u}\) has constant one. Hence the exact power of \(X\) dividing \(P_a\) is \(2^{v_2(a+1)}-1\). Coprime multiplicativity expresses every monomial of \(T_g\) as a product of at least \(w(g)\) odd-prime operators. Finally \([q]T_gF_L=[q^g]F_L\). Partial factorization with verified prime exponents suffices when the partial sum already passes the test. Full factorization can be supplied, or charged separately (polynomial quantum time with error amplification). For example \(g=p^{2^a-1}\) passes as soon as \(2^a-1>H_d\). This uses the binary input length, without a loop through the grade.

## Computing nonzero bits from a class-specific initial segment

For each numerical small odd \(p\mid g\), compute the mod-two matrix of \(T_p\) on the odd powers \(\delta^j,\ j\le d\). To recover its column, expand that power to \(pd\); at each odd \(i\le d\) read its coefficients at \(pi\) and at \(i/p\) if \(p\mid i\), then use triangular elimination. Stability and degree decrease are part of the Nicolas–Serre theorem. Compute \(P_{a_p}(T_p)\) by binary powering of the two-step recurrence. Together with the recovered polynomial (1), this gives deterministic work polynomial in \(D,\max_{p\mid g}p,\log(2g)\) on factored \(g\), including all matrix and truncated-series construction. In particular it handles arbitrarily large powers of polynomial-numerical primes.

For every factored binary \(g\) there is an alternative **conditional on the Riemann hypothesis for the indicated number-field zeta functions**, with expected work polynomial in \(D\) and \(\log(2g)\). Write the polynomial determined by the seed as \(\sum c_j\delta^j\), \(c_j\in\{0,1\}\). Lift it to the single weight \(12d\) in level one by \(\sum c_j\Delta_{\rm cl}^j E_4^{3(d-j)}\); \(E_4\equiv1\bmod2\). Its first \(d\) coefficients have polynomial bit length and can be formed by truncated series multiplication. Bruin's full Hecke-operator computation builds the cusp algebra separately in §5.3, uniformly in numerical weight and log of the factored index. Use this cusp component of \(T_g\). The \(d\) cusp forms \(\Delta_{\rm cl}^j E_4^{3(d-j)},\ 1\le j\le d\), form a triangular basis of the level-one weight-\(12d\) cusp space, so the first \(d\) coefficient functionals determine the lift. Pair its functional \(T_i\mapsto[q^i]f\) with \(T_g\) to obtain \([q^g]f\), then reduce modulo two. The small Hecke operators can be computed in the same modular-symbol basis used for \(T_g\); computing any additional polynomial-length initial segment also has polynomial cost. This step uses the full operator and does not assume that a mod-two combination is an eigenform. The zero test and small-prime algorithm above are unconditional. [Bruin, Theorem 5.1, §5.4 and Remark 5.2](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=13)

A concrete initial-segment supplier is a written canonical split-prime neighbor \(I=P/\bar P\), \(P=(p,X-a)\), in the coefficient metric, when \(p\) is polynomial in \(n\). The Hensel lift at \(a\) modulo \(p^2\) gives \(p\) affine coefficient fibers and one residue check per fiber. A dynamic program through numerator squared grade \(p^2d\) with one \(p\)-valued syndrome computes the required small physical coefficients. Its running time is polynomial in \(n,p,d\), including the zero fiber, and it can retain counts modulo \(4n\). A written chart suffices; an unrecognized presentation or a binary-large prime does not get this price. At \(n=32,p=193,a=94\) the verified neighbor has no word of grade one and 1,024 words of grade three. Here \(d=2\), so the single zero grade-one bit proves that every odd-shell orbit count is even, including at arbitrarily large indices. [Exact neighbor dynamic program and independent numerical counts](../global-unconditional-audit-2026-12-06/EXACT_UNITARY_NEIGHBOR_THETA_AUDIT.md)

There is an unconditional binary-index reader when each required odd exponent \(j\) of the polynomial (1) has at most two binary ones. It also suffices to check the powers \(j\equiv g\bmod8\) since every odd square is one modulo eight. The case \(j=1\) is an integer square test. For \(j=1+2^a,\ a\ge1\), the answer is the parity of positive odd \(u,v\) with \(g=u^2+2^a v^2\). Let \(a=2h+\epsilon\), \(\epsilon=0,1\), and work in the norm-Euclidean ring \(\mathbb Z[\sqrt{-2^\epsilon}]\). Count elements of norm \(g\) whose real coordinate is odd and whose second coordinate is \(2^h\bmod 2^{h+1}\). Each positive pair supplies four signs, so compute the count modulo eight and divide by four. The conditions exclude zero coordinates.

Given the prime factorization of odd \(g\), an inert factor to an odd exponent gives count zero; otherwise insert its rational power with half the exponent. At a split \(p^b\Vert g\), obtain a generator \(\lambda\) of norm \(p\) by modular square root and Euclidean gcd, and count \(\lambda^i\bar\lambda^{b-i}\) for \(0\le i\le b\). These factors and the two or four units give all elements exactly once by unique factorization. Track only the residues of the products modulo \(2^{h+1}\), with multiplicities modulo eight. The table has \(2^{2h+2}\le4d\) states. Each split update is a geometric sum of powers of the unit residue \(\lambda/\bar\lambda\); repeated squaring computes it using \(O(\log(b+1))\) table multiplications. This gives expected polynomial time in \(D,\log(2g)\) with the supplied factors, including randomized modular square roots. It enumerates neither the divisors of \(g\) nor the field elements of prime norm. The same reader may follow any small-prime Hecke updates that yield this two-digit support in the remaining polynomial.

## A split-prime class whose entire initial segment comes from two square tests

Let \(n\ge16\) be dyadic and suppose \(p=2n+1\) is prime. Write \(R=\mathbb Z[X]/(X^n+1)\), let \(a\) have order \(2n\) modulo \(p\), and give \(I=P/\bar P\), \(P=(p,X-a)\), the ordinary coefficient metric. For every positive odd \(g\le\lfloor n/12\rfloor\),
\[
             b_g(I)=\boldsymbol 1_{g\text{ a square}}
                     +\boldsymbol 1_{24g+1\text{ a square}}\pmod 2.
\]
Thus two integer square tests per grade supply the complete input to (1), for every such \(n,p\). The argument needs primality at the specified degree. It makes no assumption on the number of Fermat primes.

The fractions modulo \(R\) in \(\bar P^{-1}\) have coefficient numerators \(t n^{-1}a^j\bmod p\) over the denominator \(p\), for \(0\le j<n,\ t\in\mathbb F_p\). Indeed, modulo \(p\) this numerator polynomial vanishes at every root of \(X^n+1\) except \(a^{-1}\), by the geometric sum. The image is one-dimensional. For \(t\ne0\), the absolute centered numerators are exactly \(1,\ldots,n\), once each, since \(\{\pm a^j:0\le j<n\}=\mathbb F_p^\times\). Hence every nonintegral word has grade at least
\[
             p^{-2}\sum_{j=1}^n j^2=\frac{n(p+1)}{12p}>\frac n{12}.
\]
The integral part of \(I\) is \(P\), by its prime valuations. The two ideals therefore have identical theta coefficients through the required cutoff.

Write \(\theta_3=\sum_{z\in\mathbb Z}q^{z^2}\). Insert the additive-character projector onto \(\sum_j a^j z_j=0\bmod p\) into \(\theta_3^n\). At every nontrivial character, the coordinate factors of the Jacobi triple product involve each nonidentity \(p\)-th root exactly once when both signs are included. Using \(\prod_{h=1}^{p-1}(1+\zeta_p^h u)=(1+u^p)/(1+u)\) gives the exact identity
\[
 p\Theta_P=\theta_3^n+(p-1)\prod_{m\ge1}
       (1-q^{2m})^n\frac{1+q^{p(2m-1)}}{1+q^{2m-1}} .
\]
At positive grade divide the coefficient by \(2n=p-1\) before reducing modulo two. The odd part from \(\theta_3^n\) is \(\delta\) by the binomial argument above. In the product, the numerator contributes only its constant through the cutoff by Frobenius. In \(\mathbb F_2[[q]]\), \(\prod_{j\ {\rm odd}}(1+q^j)^{-1}=\prod_{m\ge1}(1-q^m)\), since the square of the latter product is its even-index subproduct. Its exponents of odd multiplicity are the generalized pentagonal numbers \(u(3u-1)/2,\ u\in\mathbb Z\), detected by \(24g+1\) being a square. This proves the formula. At larger grades the recovered polynomial (1) gives the odd bits. The two-square test itself has only been used through the cutoff. [Jacobi triple product, DLMF 20.5.3](https://dlmf.nist.gov/20.5.E3) and [Euler pentagonal number theorem, DLMF 27.14.4–5](https://dlmf.nist.gov/27.14#E4)

Here are exact integer checks. The columns give the counts at odd physical grades in increasing order starting at one, their parities after division by \(2n\), and the resulting polynomial for **all** odd grades. In each row the ordinary minimum is three. For degree 64 the integer evaluation kernel was counted by a coefficient-and-residue dynamic program, then the centered nonintegral fibers were added. For \(p=641\), those fibers contribute 384 words of grade five. For the Fermat row direct expansion of the displayed product through grade ten gives the listed counts. [Exact split-prime fiber algorithm](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-theta/solver.py)

| \((n,p,a)\) | Odd counts through \(\lfloor n/12\rfloor\) | Initial bits | \(F_I\) |
|---|---|---|---|
| \((64,257,9)\) | \(0,1280,951040\) | \(0,0,0\) | \(0\) |
| \((64,641,243)\) | \(0,512,381056\) | \(0,0,1\) | \(\delta^5\) |
| \((128,257,3)\) | \(0,10752,32934656,47081960192,37985150991616\) | \(0,0,1,1,1\) | \(\delta^5+\delta^7+\delta^9\) |

For all three rows, every **factored** binary odd index can be evaluated unconditionally in expected time polynomial in its bit length. The two-digit norm algorithm above handles \(\delta^5,\delta^9\). For \(\delta^7\) the whole Hecke matrix on \((\delta,\delta^3,\delta^5,\delta^7)\) follows from the odd prime \(\ell\bmod16\). Its last column is \(\delta^5\) for \(\ell\equiv3\bmod8\), \(\delta^3\) for \(\ell\equiv5\bmod8\), \(\delta\) for \(\ell\equiv7\bmod16\), and zero otherwise. The first column is zero. Columns two and three give \(\delta\) just for \(\ell\equiv3,5\bmod8\), respectively, and zero otherwise. Apply the prime-power recurrence above to these four-dimensional matrices. This last bit-complexity conclusion uses the particular three polynomials in the table. [Nicolas and Serre, §2.3, examples (i)–(iv)](https://www.numdam.org/item/10.1016/j.crma.2012.03.013.pdf#page=2)

## A source test with no initial-shell or Hecke data

Suppose a rational chart has \(r\) tracks of \(n\) coordinate sites, the mark acts as the signed negacyclic permutation on each, and every individual coordinate sign flip is a lattice isometry. The lattice may have general determinant. Verify the chart, the Gram symmetries, and lattice preservation by rational and integer linear algebra. In particular no finite quotient of the coordinate lattice need be enumerated. This test uses a supplied coordinate chart; arbitrary coordinate-reflection group acquisition is a different problem.

For a nonzero pattern of coordinate absolute values with support size \(s\), let \(d_0\mid n\) be its orbit size under unsigned rotation, and put \(2^j=n/d_0\). All \(d_0\,2^s\) resulting words are in the lattice at the same grade. The contribution in full signed-root orbits is \(2^{s-j-1}\). The stabilizer acts freely on sites, so \(2^j\mid s\). The contribution is odd only at \((j,s)=(0,1)\) or \((1,2)\). The latter pattern has two equal nonzero magnitudes in opposite sites of one track, including \(n=2\). For each track \(a\) take the primitive positive lattice point on each of the rational rays \(e_{a,0}\) and \(e_{a,0}+e_{a,n/2}\), obtained by an integer kernel. Denote their squared grades by \(u_a,v_a\). The **entire** nonconstant normalized series is
\[
       \frac{\Theta_L-1}{2n}
       \equiv\sum_{a=1}^r\sum_{k\ge1}\left(q^{u_a k^2}+q^{v_a k^2}\right)
       \pmod2.
\]
This is an exact deterministic polynomial-bit algorithm for both a named grade and a cumulative odd cutoff. The former needs integer square tests, and the latter counts positive odd integers through \(\lfloor\sqrt{B/u}\rfloor\) for each odd ray grade \(u\).

For example, let a \(J\)-invariant binary self-dual code \(C\) give Construction A, namely \(\{y\in\mathbb Z^D:y\bmod2\in C\}\) with grade \(\|y\|^2/2\). It is integral unimodular and all coordinate sign flips act. Each axis has primitive grade 2 because a self-dual binary code has no weight-one word. The opposite-site ray has grade 1 when the corresponding weight-two word belongs to the code and grade 4 otherwise. Thus its odd series is the parity of the number of tracks passing this binary membership test, times \(\delta\). In a passing track rotations give all disjoint antipodal pairs; orthogonality forces every codeword to have equal bits on each pair, so the track's repetition code splits off. The algorithm covers exponentially large binary glue indices and arbitrarily large cutoffs.

Two exact finite checks were performed. For \(n=8,r=2\), use the graph code of multiplication by \(1+X+X^3+X^5+X^7\) in \(\mathbb F_2[X]/(X^8+1)\). The multiplier is self-reciprocal and squares to one, giving a self-dual graph code. Enumerating the 256 inputs gives the weight enumerator \(1+12y^4+64y^6+102y^8+64y^{10}+12y^{12}+y^{16}\). Substitution of the two integer one-coordinate sums \(\sum_{v\equiv i(2)}z^{v^2}\) and extraction at \(z^{2g}\) gives 4,096 words at the first odd grade \(g=3\). All 33 odd coefficients through 65 are divisible by \(4n=32\); here neither opposite pair belongs to the code. Independently, explicit Frobenius multiplication of the odd-square series for the 16 odd powers \(1\le j\le31\) through grade 8,191 verified all 12,774 pairs \((j,g)\) where the factor-exponent certificate predicted zero, among 65,536 odd-index tests.
