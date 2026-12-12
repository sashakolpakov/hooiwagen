# From a hidden unimodular cyclotomic lattice to one split prime

Alexander Kolpakov

Let the input be a positive definite integral unimodular Gram matrix \(G\) of dyadic dimension \(n\) and an integral isometry \(J\) satisfying \(J^n=-1\). There is an unconditional classical Las Vegas reduction to one prime instance. It returns a rational prime \(p\), an order-\(2n\) residue \(r\bmod p\), and an exact marked isometry from
\[
  (P/\bar P,q_0),\qquad
  P=(p,\zeta_{2n}-r),\qquad
  q_0(z)=n^{-1}\operatorname{Tr}(z\bar z)
\]
onto the given lattice. The expected cost is polynomial in \(n\) and the written input length \(\beta\). The output \(p\) has \(\operatorname{poly}(n)\) bits, independently of the height of the supplied basis. The isometry transports a single shortest word or the complete first shell. At \(n=1\) the original metric is the ordinary integral line, and any odd \(p\) gives the same line with \(P/\bar P=\mathbf Z\).

The deterministic conversion to a canonical unitary ideal and the relative class-number exponent are available in the earlier half-field factorization. Combining that construction with the prescribed-class sampler supplies the single prime and the actual change of coordinates. [Deterministic half-field factors](DETERMINISTIC_HALF_FIELD_FACTORS.md#recovering-the-actual-transport) · [One prime in a prescribed class](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md)

## Extracting the ideal and its metric

Write \(K=\mathbf Q(\zeta_{2n})\), \(R=\mathbf Z[\zeta_{2n}]\), and \(F=K^+\). For \(n\ge2\), \(X^n+1\) is irreducible. For any nonzero rational basis vector \(v\), the map \(\Phi(z)=z(J)v\) carries the power basis of \(K\) to a rational basis of the physical space. Its inverse sends the input lattice to a fractional \(R\)-ideal \(I\). All matrices are rational with polynomial written height by multiplication and determinant bounds.

Pull back the physical bilinear form. Invariance under \(J\) gives
\[
 B(x,y)=B(x\bar y,1)=n^{-1}\operatorname{Tr}(\alpha x\bar y).
\]
The first equality follows first on powers of the mark and then by linearity. The second determines \(\alpha\) by an invertible rational trace-pairing system. Symmetry gives \(\alpha\in F\), and positivity on \(K\otimes\mathbf R\) gives total positivity. The power basis is orthonormal in \(q_0\), so the dual of \(I\) in the pulled-back metric is \(\alpha^{-1}\bar I^{-1}\). Unimodularity gives the exact ideal identity \(\alpha I\bar I=R\). These relations can all be checked in the input coordinates.

## A reduced ordinary class representative

Let \(C=[I]\), \(\iota: \mathrm{Cl}(F)\to\mathrm{Cl}(K)\) be extension and \(N\) the ideal class norm. The dyadic class numbers are odd, and \(N\iota\) is squaring, so \(\iota\) is injective and \(N\) is onto. Since \(C\bar C=1\), the identity \(\iota N(C)=C\bar C\) puts \(C\) in the kernel of order \(h^-=h(K)/h(F)\). [Weber parity and the norm argument](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

The needed odd exponent is computed in binary. Put \(Q=2n, d=n/2\), let \(a_j\) be the least positive residue of \(5^j\bmod Q\), and set \(B(T)=\sum_{j=0}^{d-1}(Q-2a_j)T^j\). The dyadic relative class number formula gives
\[
     h^-=Q\,|\operatorname{Res}(T^d-1,B(T))|/(2Q)^d.
\]
The Sylvester matrix has dimension at most \(2d\) and entries of \(O(\log n)\) bits. Fraction-free determinant calculation and exact division therefore take deterministic polynomial bit time. In particular \(e=(h^-+1)/2\) has \(O(n\log(2n))\) bits. [Relative class-number formula and reduced powering](DETERMINISTIC_HALF_FIELD_FACTORS.md#an-explicit-exponent)

Compute an integral \(A\) in class \(C^e\) by repeated squaring and multiplication with reduction after every operation, including the initial reduction of \(I\). For each nonzero fractional intermediate \(L\), take an ordinary LLL vector \(s\ne0\) in \(L^{-1}\) with coefficient length at most \(2^{(n-1)/4}(NL)^{-1/n}\). The covolume of \(R\) in coefficient coordinates is one. By AM–GM, \(|N_{K/\mathbf Q}s|\le q_0(s)^{n/2}\), so \(sL\subseteq R\) has index at most \(2^{n(n-1)/4}\). Its reduced HNF has polynomially many bits in \(n\). Use this HNF as the representative at the next step. Only the resulting ordinary ideal class enters the proof, so no product of the discarded reduction scalars is needed.

Set \(D=A/\bar A\). It satisfies \(D\bar D=R\) and \([D]=C^{2e}=C\). The ideal \(I/D\) is consequently principal. Any generator \(t\) has \(\alpha t\bar t\) a totally positive real unit, since \(\alpha I\bar I=D\bar D=R\). Each totally positive unit of \(F\) is the square of a real unit. Therefore \(I/D\) has a generator \(b\) with \(b\bar b=1/\alpha\). Apply deterministic prescribed generation to the written pair \((I/D,1/\alpha)\). It returns \(b\) in polynomial bit time. Multiplication by \(b\) is the required interim isometry from \(D\) in \(q_0\) onto \(I\) in its original weight. [Full dyadic unit signatures](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md#ordinary-ideal-class-and-its-full-stabilizer) · [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

## Prime instance and oracle cost

Run the prescribed-class sampler on the reduced \(A\). It produces \(x\in A^{-1}\) with the verified equality \(P=(x)A\), rational prime norm \(p\equiv1\bmod 2n\) and \(P=(p,\zeta_{2n}-r)\). The annulus and precision of that sampler use only the reduced ideal, so its successful prime has polynomial bit length in \(n\) even for an arbitrarily long input presentation. Its trial count is charged in expectation. Then
\[
   P/\bar P=(x/\bar x)D,\qquad
   z\longmapsto \Phi\big(b\,\bar x\,z/x\big)
\]
is the announced isometry. Scalar multiplication commutes with the marking. The ideal, norm and Gram identities verify the result deterministically. HNF supplies mutually inverse integral coordinate maps in the two lattice bases. The basis of the prime instance itself has polynomial written size in \(n\).

A solver on all such single-prime instances in time \(2^{O(\log^2 n)}\operatorname{poly}(\log p)\), or quasipolynomial time with this exponent in the written size of the reduced prime instance, gives the corresponding expected \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) bound for unary unimodular marked input. Outputting all ties also charges their output and transport. The available table solver takes polynomial time in the numerical prime, which may be exponentially large. The reduction supplies an equivalent exact optimization task at binary prime height. [Numerical-prime solver](GROWING_MINIMA_ON_SINGLE_UNITARY_PRIME_TWISTS.md#finding-the-original-winner)
