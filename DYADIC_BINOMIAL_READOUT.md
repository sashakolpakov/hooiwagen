# Recover a native line from one dyadic quadratic ratio

Let \(n\ge8\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb Q(\zeta_{2n})\) and \(q(f)=\sum_i f_i^2\) in the signed coefficient basis. The native lattice is \(P=(p,\zeta_{2n}-\omega)\) for an odd split prime. This readout starts with a single projective quadratic measurement of a nonzero \(f\in P\) through \(q(f)\le B\). It turns the measurement into a short list of Gaussian lines and checks them in the original lattice.

Write \(\sigma(\zeta)=\zeta^5\) and \(\tau(\zeta)=\zeta^{-3}\). The ratio is
\[
h=\frac{f^2}{\sigma(f)\tau(f)}.
\]
It is invariant under signed rotations and Gaussian scaling. At the totally ramified 2-place it is a unit, including when \(f\) is divisible by \(1+\zeta\), since all three factors have the same valuation. Only the residue class of \(h\bmod 2^A R_2\) is needed, where \(R_2=R\otimes\mathbb Z_2\). The readout is classical polynomial time for \(A=O(n+\log(B+1))\), or quasipolynomial time using fixed module rank at \(A=O(\log(n(B+1)))\).

## Price the pair or its ratio

On a written word \(x\) form \((x^2,\sigma(x)\tau(x))\). Both coordinates transform by multiplication by \(\zeta^2\) under a signed shift. The pair is a linear image of the anti-square \(A(x)\) used in the two-band readout. On each independently priced path graph it suffices to transfer the span of the quadratic rows and apply this projection. Rotate by \(\zeta^2\) to generate the appropriate subspace over \(\mathbb Q(\zeta^2)\).

Intersect the resulting pair spaces for windows covering one common signed orbit. If the intersection is contained in a single projective \(K\)-line and has a nonzero second coordinate, the ratio of its coordinates gives the readout. The rank test can use the pair projections alone. A bound on the full common anti-square span is unnecessary. [Two-band readout](ANTI_QUADRATIC_ORBIT_READOUT.md)

A finite precision variant uses modules over \(R_2/2^A R_2\). Patch the separate windows by intersecting their ordinary coefficient modules first. One may then enlarge their common module to an \(R_2/2^A R_2\)-module \(V\). After any necessary common uniformizer division, suppose \(V\) contains a pair \((a_0,b_0)\) with \(b_0\) a unit. Normalize this pair to \((h_0,1)\). Subtract multiples of it from the remaining generators. The ideal of first coordinates obtained is \(I=\{a:(a,0)\in V\}\), and the entire ratio set for unit second coordinates is exactly \(h_0+I\). A division by \((1+\zeta)^j\) is performed by intersecting the known coefficient module with that ideal in both coordinates and taking enough precision before division. If the relevant order is unknown, there are \(n\) possible orders of the products \(2v_{1+\zeta}(f)<n\) at a genuine first shell. This bound follows from the half-turn minimum argument. The ratio set can therefore be paid by its remaining bits. This criterion does not need a rational-rank defect. [Native valuation bound](MODULAR_FOURTH_TENSOR_LIFT.md)

There is also an inexpensive rejection. If \(p>B\) and the only attained ratio is congruent to a signed power of \(\zeta\) modulo \(2^a>2B\), the window contains no nonzero native word through \(B\). In fact for \(h\equiv\xi\) this implies \(f^2=\xi\sigma(f)\tau(f)\) exactly. The difference is divisible by \(2^a\), and every one of its coefficients has magnitude at most \(2B\) by Cauchy–Schwarz. At a largest embedding magnitude on the relative Galois orbit, equality forces the neighboring \(\sigma\)-embedding to have that same magnitude. The \(\sigma\)-cycle then makes every magnitude equal. Complex conjugation covers the other half. Consequently \(f\bar f=q(f)\) is a positive integer of size at most \(B\) and \(p\mid N(f)=q(f)^{n/2}\), a contradiction.

## Compact inversion with logarithmic loss

Let \(m=n/2=\operatorname{ord}(\sigma)\), and let \(\tau=\sigma^b\) with \(0\le b<m\). Reducing the exponent identity modulo 16 gives \(b\equiv3\bmod4\). For a cyclic polynomial \(Q(Z)=\sum_j q_j Z^j\), write \(Q[f]=\prod_j\sigma^j(f)^{q_j}\). The measurement is \(h=Q[f]\) for \(Q=2-Z-Z^b=(1-Z)S\) with \(S=2+Z+\cdots+Z^{b-1}\).

Find \(C\in\mathbb Z[Z]\) and \(L>0\) by rational polynomial arithmetic so that
\[
C Q \equiv L(Z-1)\pmod{Z^m-1}.
\]
One can take \(L\) to be a divisor of the determinant of multiplication by \(S\) on \(\mathbb Z[Z]/(1+Z+\cdots+Z^{m-1})\). At \(Z=-1\), \(S(-1)=2\). At each primitive \(2^k\)-th root \(\eta\), \(k\ge2\), \(S(\eta)\) has uniformizer order exactly one. In the expansion about \(1\) its constant \(b+1\) is divisible by four, the coefficient \(\binom b2\) is odd, and higher terms have order at least two. Thus the determinant has dyadic order exactly \(\log_2 m\). In particular \(v=v_2(L)\le\log_2 m\), even when the odd part of \(L\) is large.

Put \(y=\sigma(f)/f\). The identity yields \(y^L=C[h]\). Compute the right hand side by binary modular powers with signed exponents. The unit group modulo \(2^A R_2\) is a 2-group with exponent dividing \(2^A n\). Indeed \(u^n\equiv1\bmod2\), by Frobenius on the truncated ring, and further squaring gives the bound. Remove the odd part of \(L\) by raising to its inverse modulo \(2^A n\).

What remains is \(y^{2^v}\) at the same precision. Each successive square root loses one coefficient bit and branches at most twice. Set \(\pi=1+\zeta\). The ramification order of 2 is \(n\) and the unit residue field is \(\mathbb F_2\). Start a root with digit 1 at order zero. For a unit trial root \(r\), adding the next digit \(\pi^j\) changes its square by a term of order \(2j\) if \(j<n\), and \(n+j\) if \(j>n\). At \(j=n\) the two terms have equal order and their leading bits cancel, so try both digits there. Everywhere else the next bit is forced by the target square, since all higher corrections have greater order. At precision \(\pi^s\), \(s>2n+1\), stop at order \(s-n\) and verify the squared value. The computation tracks at most \(2^v\le m\) branches, including the true \(y\bmod2^{A-v}R_2\). All work is polynomial in the bit height and the degree.

For explicit arithmetic write an element in the \(\pi\)-basis using \(X=\pi-1\). If its coefficients are \(a_0,\dots,a_{n-1}\), the uniformizer order is the minimum of \(n v_2(a_j)+j\). The finite orders have distinct residues modulo \(n\), so there is no cancellation. This implements the bit tests and the final checks using integer operations.

## From one modular quotient to an original Gaussian line

Write \(M=2^{A-v}\) and let \(u\bmod MR_2\) be one of the candidates for \(y\).

For the polynomial-time version, apply HNF and exact LLL to the lattice of \(x\in R\) with \(\sigma(x)-ux=0\bmod M R\). On the true branch the first vector \(x\ne0\) has \(q(x)\le2^{n-1}B\) because this lattice contains \(f\). The element \(f\sigma(x)-x\sigma(f)\) lies in \(MR\) and has Euclidean norm at most \(2\sqrt{nq(x)B}\). Thus \(M>2^{(n+1)/2}\sqrt n B\) forces this element to be zero. The received \(x\) then generates \(f\mathbb Q(i)\). Intersect \(\operatorname{span}_{\mathbb Q}(x,ix)\) with the original \(P\) and use exact binary quadratic reduction. Check every candidate on original membership and energy.

For smaller precision use Theorem B(b) on the \(R\)-invariant rank-two module of pairs \((a,b)\in R^2\) with \(a+ub=0\bmod MR\). Its covolume is \(M^n\), so the theorem gives a pair of length at most \(32n\sqrt M\) with the stated bounded-error guarantee. In the true branch \(af+b\sigma(f)\) belongs to \(MR\) and has Euclidean norm at most \(32n\sqrt{2n B M}\), by the product bound and Cauchy–Schwarz. If \(M>2048n^3 B\), this element vanishes. The rational kernel of the skew map \(z\mapsto az+b\sigma(z)\) is the genuine Gaussian line, of dimension two, since the ratio of two nonzero solutions is fixed by \(\sigma\). Discard wrong branches with zero kernel and check all returned words in the original problem. This gives the logarithmic precision claim, with the quasipolynomial fixed-rank call charged on each branch. [Fixed-rank short vector bound](BINARY_FORM_DESCENT.md)

## Replays

Run the following with python-flint.

    python3 experiments/dyadic_binomial_readout.py

The modular root routine checks all 64 assignments of the first six nonconstant uniformizer digits in degree four. In degrees eight, sixteen and thirty-two the supplied-reading controls independently find an original minimum, pass only its finite modular ratio to the decoder, and verify recovered original energies 6, 4 and 4. The initial precision is 11, 16 and 26 coefficient bits respectively. There are four, eight and sixteen candidate roots. These runs use the polynomial-time readout.

A separate input-native projection replay uses \(n=8,p=353,\omega=36\). Its LLL cap is six. Two auxiliary moduli \(233,251\) were chosen during exploration of this fixture. At grade six and raw carry zero, each tape retains six physical records. Each projected pair span has dimension eight, and their intersection has dimension four and yields a single ratio. The tapes run separately with 6,288 quadratic row updates. The decoder takes the ratio modulo \(2^{11}\) and recovers an original minimum of energy six, independently checked by a half-ball join. No true word is used to build these two tapes. A separate grade-two relaxation on this input, at auxiliary modulus 41 and raw target zero, leaves one foreign word. Its projected ratio is 1 modulo 8 after 64 quadratic row updates, so the flat-ratio test excludes the entire chart.

The cover condition remains an input acquisition problem. The cost of finding a useful projected ratio or a new excluding equation on unrestricted native inputs is open.
