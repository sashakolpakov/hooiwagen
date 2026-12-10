# Pricing optimal one-arm grades on orthogonal packets

On a unary marked lattice with orthogonal packet rank \(b\), a prescribed compressed binary address has a computable optimal nonzero decoder value, a word attaining it, and a least physical arm grade attaining it. The deterministic time per address is \(2^{O(b)}\operatorname{poly}(N,\beta)\), where \(N\) is the degree and \(\beta\) is the original bit length. For the characteristic address the same bound gives **every physical grade** attaining the optimum, even for binary-height rational metrics. For every address of an integral unimodular input it gives this whole grade set as well. The degree-256 canonical example has 66 such grades, even though its extensions admit exponentially many individually cheaper arms in the same class. [One-arm address and inverse](ONE_ARM_DIFFERENCES_AT_A_SHORT_BINARY_ADDRESS.md) · [Canonical example and cheaper arms](CANONICAL_SHORTER_ARMS_IN_THE_CORRECT_BINARY_CLASS.md)

Let \(J\) be the primitive order-\(2N\) mark, \(q\) its invariant squared norm, and write the actual orthogonal direct sum as \(L=\bigoplus_{k=0}^{e-1}J^k A\). The return map \(\tau=J^e\) on \(A\) is a primitive order-\(2b\) mark with \(b=N/e\). Denote by \(q_A\) the restricted metric. For unary inputs the deterministic cyclotomic orthogonal decomposition computes such a chart with \(A\) indecomposable, in original coordinates and polynomial original bit time. A supplied coarser chart can instead be checked by lattice equality, orthogonality and the written mark. [Orthogonal decomposition algorithm](ORTHOGONAL_DECOMPOSITION_AT_ARBITRARY_CYCLOTOMIC_CONDUCTOR.md)

Choose dyadic \(d\mid N\) with \(m=N/d\ge2\), set \(\eta=J^d\), and put \(S_j=2/(1-\eta^j)\) for odd \(j\bmod 2m\). A raw address \(c\) in the image of \(S_1\) modulo \(2L\) has unique preimage \(t\bmod(1-\eta)L\), obtained by integer normal forms. Invalid addresses are rejected. For a nonzero arm \(y\in c+2L\), its decoder grade is \(\min_j q((1-\eta^j)y/2)\). Each inverse maps this coset bijectively onto \(t+(1-\eta)L\). Thus the optimal nonzero decoder grade \(D(t)\) is the least grade of a nonzero source word in that class. Its complete set of **physical arm grades** is
\[
 \mathcal G(t)=\{q(S_jx): x\in t+(1-\eta)L,\ x\ne0,\ q(x)=D(t),\ j\ \mathrm{odd}\}.
\]
Indeed equality of the decoder grade requires at least one inverse to reach \(D(t)\), and all of its other inverses stay in the same class. Intersecting this set with any physical cap preserves the exact set of optimal grades admitted by that cap. The scalar trace identity gives \(\min\mathcal G(t)\le mD(t)\). For \(d=1\) the unique nonzero address is fixed by all roots, has valuation \(N-1\), and its grade set also holds in the prescribed normalized slice. On a canonical unitary ideal this is the characteristic class, since locally at two the coefficient metric reduces to the usual dot product and the all-ones class represents its diagonal parity functional. For general \(d\) the statement uses the raw specified class; root normalization can rotate it. [Affine normalization](ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT.md)

## Computing the grade set

Suppose first that \(d\mid e\) and write \(\ell=e/d\), so \(m=\ell b\). The packets in each group \(k=a+dh\), with \(0\le a<d\), form one length-\(\ell\) cycle under \(\eta\). The final step acts by \(\tau\) at the wrap. Passing to the quotient by \(1-\eta\) identifies successive packet copies, then imposes \(1-\tau\) on the last. Thus \(L/(1-\eta)L\cong (A/(1-\tau)A)^d=\mathbb F_2^d\). In these coordinates \(t_a\) is the **sum** of the lower residues in group \(a\), since \(\tau\) acts trivially on the quotient. Write \(\nu\) for the minimum in the nonzero lower coset and \(Z\) for the set of its nearest words.

If \(t\ne0\) has Hamming weight \(s\), then \(D(t)=s\nu\). Every active group needs at least one nonzero lower residue. Equality requires precisely one member of \(Z\) in each active group and zero in every other packet. For \(\tau\) put \(S^{\rm low}_j=\sum_{u=0}^{b-1}\tau^{ju}=2/(1-\tau^j)\) and \(W_j=\{q_A(S^{\rm low}_j z):z\in Z\}\). Factor the upper geometric series as
\[
             S_j=\left(\sum_{v=0}^{\ell-1}J^{jdv}\right)
                   \left(\sum_{u=0}^{b-1}(J^e)^{ju}\right).
\]
For a singleton \(J^kz\), the first factor visits each packet of its group once, as \(j\) is odd. On reducing \(k+jdv\) modulo \(e\) the corresponding coefficient is multiplied by \(\tau^{\lfloor(k+jdv)/e\rfloor}\), an isometry. Its grade is always \(q_A(S^{\rm low}_jz)\). Distinct active groups have disjoint supports. Consequently, with the same phase in every group,
\[
       \mathcal G(t)=
       \bigcup_{\substack{j\bmod 2b\\j\ {\rm odd}}}
         \ell\,\underbrace{(W_j+\cdots+W_j)}_{s\ {\rm independent\ choices}}.
\]
Each lower phase lifts upstairs. In particular \(\min\mathcal G(t)=\ell s\min_j\min W_j\). For \(d=1,t\ne0\), this is a union of individually computed lower lists scaled by \(e\). Predecessors in the lists give both a decoded source word and the arm at the requested attainable grade.

For \(t=0\), put \(D_0=\mu((1-\tau)A)\). A minimum is either one nonzero lower word in the zero coset, or two nonzero-residue words in the same group. Hence \(D(0)=\min(D_0,2\nu)\) when \(\ell\ge2\), and \(D(0)=D_0\) when \(\ell=1\). The first alternative uses a singleton from the first shell of \((1-\tau)A\), the second a pair from \(Z\) in different positions of one group. Keep both alternatives at equality. Evaluating \(S_j\) on these explicit patterns for all phases gives the exact grade set, including the cross term when the two arms overlap. The number of choices is \(N^{O(1)}2^{O(b)}\).

For the other dyadic ordering \(e\mid d\), put \(v=d/e\). Now \(\eta=\tau^v\) acts inside every packet. Write \(t=(t_0,\ldots,t_{e-1})\) in \((A/(1-\tau^v)A)^e\). If \(t\ne0\), take all nearest words \(Z_i\) in each indicated lower coset, with \(Z_i=\{0\}\) in a zero coordinate. Then \(D(t)\) is the sum of their individual minima and
\[
           \mathcal G(t)=\bigcup_{j\ {\rm odd}}\ \sum_{i<e}
            \big\{q_A\big(2z/(1-\tau^{vj})\big):z\in Z_i\big\}.
\]
For \(t=0\) only singleton firsts of \((1-\tau^v)A\) occur. These formulas also give the least useful arm by minimizing separately in each packet at a common phase. The two descriptions agree at \(d=e\).

## Exact work at the original input height

In a lower affine class with direction lattice \(K\), computing one exact closest word in every subcoset modulo \(2K\) lists all nearest words after repricing. Two nearest words in one subcoset would have a strictly closer midpoint in the original class. A nonzero homogeneous first shell is recovered using classes modulo \(3K\), since two first words cannot differ by a nonzero vector of length at least three times their own length. Lower costs, including unsuccessful trials, are \(2^{O(b)}\operatorname{poly}(N,\beta)\) by exact ordinary CVP and SVP. There are at most \(N\) lower classes per specified address. Mark powers, coset representatives, heights of candidate words and physical grade comparisons cost polynomially many original bits by the packet chart construction and the rational positive Gram bounds. Trying every valid address adds the factor \(2^d\). If \(b\) exceeds the chosen budget the chart supplies its measured rank before those calls. [Deterministic exact CVP and SVP](https://epubs.siam.org/doi/10.1137/100811970)

For arbitrary rational metric this work gives the least useful grade and a witness, and the complete spectrum for \(d=1\) or \(t=0\). For other addresses the displayed sumsets are compact descriptions. To decide or list grades through \(V\) on an integer grid of denominator \(D\), keep reachable integers from zero through \(\lfloor DV\rfloor\) for each fixed phase and store predecessors. Positivity allows truncation at each addition. Time is \(2^{O(b)}\operatorname{poly}(N,\beta)(1+\lfloor DV\rfloor)\) per address. Binary last digits of rational grades can make this numerical factor large.

On any integral unimodular input the full grade set has a polynomial numerical bound. The direction \((1-\eta)L\) contains \(2L\), whose covering radius is at most \(N\) by Euclidean transference and \(\lambda_1(L^\#)\ge1\). Every nonzero class therefore has \(D(t)\le N^2\); on the zero class \(2L\) gives \(D(0)\le4\mu(L)\le4N\) by Minkowski. The operator norm of \(S_j\) is at most \(m\). All optimal physical arm grades are integers through \(m^2\max(N^2,4N)\), so the dynamic program prices them all without listing the Cartesian product of tied lower choices. In particular \(b,d=O(\log^2 N)\) gives deterministic \(2^{O(\log^2 N)}\operatorname{poly}(\beta)\) for all addresses together. The cost still depends exponentially on an indecomposable lower rank \(b\). [Covering-radius transference bound](https://arxiv.org/pdf/1907.09020#page=2)

## Degree 256

For the canonical ideal at \(b=256,p=67073\), the sole lower primitive minimum has value three and one signed rotation orbit, represented by \(w=1+\tau^{71}+\tau^{175}\). The characteristic address in every \(e\)-fold orthogonal extension has optimal decoded value three. Its useful physical grades are exactly \(e\) times 66 lower grades. The smallest is \(256e\) and the largest is \(2112e\), and 34 of the 128 phases modulo sign give the minimum. The following exact integer replay evaluates these phases on one representative. [Independent certification of the original shell and the grade-\(80e\) arms](CANONICAL_SHORTER_ARMS_IN_THE_CORRECT_BINARY_CLASS.md)

~~~python
from collections import Counter

b = 256
counts = Counter()
for j in range(1, b, 2):
    coefficients = [0] * b
    for i in range(b):
        for k in (0, 71, 175):
            t = (i*j+k) % (2*b)
            coefficients[t % b] += 1 if t < b else -1
    counts[sum(a*a for a in coefficients)] += 1
assert (len(counts), min(counts), max(counts), counts[256]) == (66, 256, 2112, 34)
~~~

## Canonical ideals with no descent to a proper subfield

The grade calculation needs the packet description only through the **source** class optima. There are canonical unary examples with trivial ordinary class stabilizer and \(\mu\) growing faster than \(\sqrt N\) on which it prices every optimal arm grade for every compressed address with any dyadic \(d\le D_*\). One input works simultaneously up to the chosen maximum \(D_*=O(\log^2(2N))\). For \(d=1\) this includes the characteristic class when the unconditioned first shell has even grade.

Use the reciprocal split-window construction with its longer consecutive runs. Let \(C_0\) be the absolute exponent for finding a prime \(1\bmod 2N\) in \([X,2X]\) once \(X\ge(2N)^{C_0}\) at sufficiently large \(N\). Fix an absolute dyadic \(b>8(C_0+1)\) first. Write \(e=N/b,\ h=b/2,\ \xi=(h+2)/(2h+2)=1/2+1/(b+2)\). For the characteristic class alone set \(T=b^2\). For simultaneous coverage take \(T=2b^2D_*\) with \(D_*\ge1\). Set
\[
 c=(1024b^2T^2)^{-1},\quad X=(c e^\xi)^{b/4},\quad
 v=p^{4/b},\quad A=(p,\tau-\omega^e)(p,\tau-\omega^{-e}),\quad E=\mu(A,q_0),
\]
where \(p\) is the first such prime in the interval, \(\omega\) a specified residue of order \(2N\), \(\tau=\zeta^e\), and \(q_0\) the ordinary squared coefficient norm. Since \(\log T=O(\log\log(2N))\), \(\log X/\log(2N)\to b\xi/4>C_0\). Prime and root scans cost \(N^{O_b(1)}\) with rational powers compared by integer powers. The lower bounds and construction give \(c e^\xi\le v\le 2c e^\xi\) and \(v\le E\le4bv\). [Effective split-prime interval and lower ideal bounds](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#choosing-the-prime-at-fixed-lower-degree)

Put \(\vartheta=\omega^{2b}\). Let \(P\) be the product of the upper primes with sites \(\omega\vartheta^l\) for \(1\le l\le TE+1\) and \(\omega^{-1}\vartheta^l\) for \(1\le l\le TE\), and set \(I=P/\bar P\). These supports are disjoint from their reciprocals for sufficiently large \(N\), since \(TE=O_b(e^\xi/T)=o(e)\). The published fixed-radius proof gives \(AR\subseteq I\subseteq A^{-1}R\) and the following exact sufficient test for equality of the two closed balls of \(I\) and \(AR\) through squared grade \(TE\):
\[
     2\big(2b(TE+1)+1\big)\big(1+4\sqrt{2TEv/e}\big)^h<e.
\]
Its counting argument applies at each specified integer \(T\). The inverse Fourier polynomial at the possible poles has degree at most \(2b(TE+1)+1\); at least \(e/2\) lower packets have grade at most \(2TE/e\). Packing their real traces gives the second factor. Once integrality is forced, the \(TE\) consecutive checks on each positive run put every occupied packet in \(A\). For the growing \(T\) used here, \(v/\sqrt e\to\infty\) and the left side is at most
\[
 40b^2T(32Tb)^h v^{h+1}e^{-h/2}
       \ \le\ 80b^2Tc(64Tbc)^h e\ <e.
\]
Here \(\xi(h+1)-h/2=1\). These estimates use no enumeration of the \(TE\)-ball. They also give \(\mu(I)=E=\Theta_b(e^\xi/T^2)\) and \(g(I)=1\). For the simultaneous choice \(D_*=O(\log^2(2N))\), this is \(\Omega_b(N^\xi/\log^4(2N))\) with the fixed bound on \(D_*/\log^2(2N)\) understood. The \(2TE+1\) positive sites have odd cardinality, and no nonidentity Galois element preserves them in the free action on split sites. A principal unitary quotient with a Galois conjugate would have a norm-one generator with nontrivial denominator of log norm \(O(TE\log p)=o(N)\), excluded by the denominator bound \(N/4\) in base two. Thus the class has trivial stabilizer and cannot be extended from any proper subfield up to a scalar. [Closed-ball criterion and class proof](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#both-original-minima-above-the-square-root-scale) · [Sharp denominator bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

The inclusion \(AR\subset I\) has odd index \(p^{2e}\), as \(N(A)=p^2\) and \(N(I)=1\). It induces an isomorphism on quotients by \(1-J^d\) because this scalar divides 2 and is invertible on the odd finite quotient \(I/AR\). Integer normal forms compute this isomorphism in both directions. In particular the characteristic functional and every named raw address are tested in the actual source lattice. For each dyadic \(d\le D_*\), eventually \(d\mid e\); the quotient on the packet side is exactly the \(d\)-group sum used above.

The nonzero-residue lower minimum satisfies \(\nu\le b^2E\): the \(b\) rotations of any lower first word are independent and have length \(\sqrt E\). The sublattice they generate after doubling has a fundamental parallelepiped of covering radius at most \(b\sqrt E\) by rounding every coordinate. This sublattice lies in \((1-\tau)A\). Therefore a candidate for a nonzero address of weight \(s\) costs \(s\nu\le db^2E\). For the nonzero-word problem in the zero address, twice any lower first gives cost \(4E\). Both candidates are within \(TE\) for the relevant \(d\). The closed-ball identity and the quotient isomorphism now show that **all** source minimizers in each address are precisely the packet patterns already priced above. If the original firsts are even, the odd class still attains its own value \(\nu\). Every useful arm, including one of grade beyond \(TE\), is exactly \(S_j\) applied to one of those proven minimizing source words.

With the public prime and root ordering, reconstruct the model and its guards from \(N,D_*\). Given a marked presentation, extract its fractional ideal and weight and test the prescribed generator carrying the reference into that presentation. A successful marked isometry transports the address and the resulting actual words. A failed model test terminates this family algorithm. The prime products have \(O(TE\log p)\) norm bits and \(p\) clears the reference denominator. Guard tests, all prime trials and deterministic isometry checking have polynomial original bit cost with fixed \(b\). For a known bound \(D_*=O(\log^2 N)\), pricing every \(d\le D_*\) and all its addresses thus costs \(2^{O(D_*)}\operatorname{poly}(N,\beta)\) on this family, including failed address tests and grade queries. The exponent of \(\beta\) is independent of \(T\). Trying each dyadic maximum in a stated such range also preserves this cost. [Acquisition in the original marked basis](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#ordinary-class-and-acquisition-from-the-input)

**Polynomial price per longer address.** Put \(\delta=1/(b+2)\), \(\epsilon=\delta/8\), take \(D_*=\lfloor N^\epsilon\rfloor\), and retain \(T=2b^2D_*\) in a single model. Now \(\log X/\log(2N)\to b(\xi-2\epsilon)/4>b/8>C_0\). One has \(v=\Theta_b(N^{1/2+3\delta/4})\), \(v/\sqrt e\to\infty\) and \(TE=O_b(N^{\xi-\epsilon})=o(N/\log N)\). These are precisely the estimates used by the closed-ball, disjointness and class-stabilizer proofs. All dyadic \(d\le D_*\) divide \(e\) eventually. For each specified \(d\) and each input address the guard again captures the entire source-optimal shell in that class. The formula computes its optimal decoder value, all physically attainable grades at that value, and a representative at a requested attainable grade in deterministic \(\operatorname{poly}(N,\beta)\) time. It reports an unattainable requested grade within the same bound. The integer-grade grid still has polynomial length; each of the \(s\le d\) additions is a finite sumset operation on that grid. The number of possible addresses can be \(2^{\Theta(N^\epsilon)}\), while a single query uses only its given bits. This family has \(\mu/g=\Theta_b(N^{1/2+3\delta/4})\) and trivial class stabilizer.

At any chosen calibration the algorithm can also accept addresses by their **measured packet cost**, for every dyadic \(d\le N/2\). Map the requested class into \(AR\) by the odd-index isomorphism and compute its least nonzero source grade from the appropriate packet formula. If this is at most \(TE\), all original optimizers and their full physical grade set are accounted for. A larger measured value certifies emptiness of that original class through \(TE\). For \(d\mid e\), Hamming weight at most \(T/b^2\) suffices. For \(e\mid d\), it suffices that at most \(T/b^2\) of the lower packet residues are nonzero: each direction \((1-\tau^{d/e})A\) contains \(2A\), so its covering radius squared is again at most \(b^2E\). The zero address has its separate \(4E\) witness. These per-query certificates also cover sparse addresses of length much greater than \(D_*\).
