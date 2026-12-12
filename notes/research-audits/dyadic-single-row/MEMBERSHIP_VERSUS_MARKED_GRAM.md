# Exact SVP with a membership predicate and with a marked Gram matrix

There are free rank-two dyadic modules in the ordinary coefficient metric whose exact minimum requires exponentially many black-box membership queries. The index and quotient type can be public. On these same modules a written marked Gram matrix gives quantum quasipolynomial exact search, including after an arbitrary integral change of basis. A polynomial-size readable membership circuit gives an intermediate representation, on which a quasipolynomial solver would give a quasipolynomial SAT algorithm under randomized reduction.

## A fixed prime and a hidden slope

Let \(N=2f\ge4\) be dyadic, \(R=\mathbb Z[X]/(X^N+1)\) and \(q_0\) squared coefficient norm. Take \(u=X^{N/4}+X^{3N/4}\), so \(u^2=-2,\ \bar u=-u\). Set \(\gamma=1+u\), with \(\gamma\bar\gamma=3\). Its ideal \(P\) has norm \(3^f\) and is prime: it divides \(3R\) and every prime factor there has residue degree \(f=\operatorname{ord}_{2N}(3)\). Write \(E=R/P\), with \(\omega=X\bmod P\). The first \(f\) powers of \(\omega\) form an \(\mathbb F_3\) basis. Multiplication by \(\gamma^k\) scales every squared length by \(3^k\).

Choose \(M=\lceil2\sqrt{f+1}\rceil\) and let \(k\) be least with \(3^k>64M^2\). The slope \(a\) has binary coefficients at the first \(f\) sites and zeros elsewhere. For each public \(t\in\{0,1,X,\ldots,X^{f-1}\}\), put \(b=a-t\) and define
\[
 L_b=\{(x,Mz):x,z\in R,\quad x-bz\in P^k\}.
\]
The columns \((\gamma^k,0),(b,M)\) freely generate it. Its ambient index \(M^N3^{kf}\) is independent of \(b\). Inside the known \(R\oplus MR\), the quotient has type \(R/P^k\). The actual quotient map depends on \(b\).

All shortest words are the signed rotations of \((b,M)\). Indeed \(q_0(b)\le f\). If \(z=0\), a nonzero word costs at least \(3^k\); if \(q_0(z)\ge2\), it costs at least \(2M^2\). For a signed monomial \(z\), the element \(bz\) is the unique cheapest lift modulo \(P^k\), since distinct lifts differ by a vector of length at least \(3^{k/2}>2\sqrt f\). Thus
\[
 \mu(L_{a-t})=M^2+q_0(a-t),\qquad
 a_j=\big(1+\mu(L_a)-\mu(L_{a-X^j})\big)/2.                         \tag{1}
\]

## Exact membership without a supplied basis

For a formula with a unique satisfying assignment of at most \(f\) bits, use those bits as the coefficients of \(a\) and require all padding coordinates to equal zero. A uniform polynomial-time procedure constructs a membership circuit. Require the second track to be divisible by \(M\) and write it as \(Mz\). If \(z\in P^k\), accept exactly when \(x\in P^k\). Otherwise set \(v=v_P(z)<k\), reject \(x\notin P^v\), and compute
\[
       (x/\gamma^v)/(z/\gamma^v)+t\bmod P .
\]
Decode this residue in the specified power basis of \(E\). Require binary digits, correct padding and a satisfying assignment. Reconstruct \(a\) integrally from the candidate and verify \(x-(a-t)z\in P^k\). This handles every valuation of \(z\) and checks all higher digits. On a unique-witness formula the circuit computes literal membership in the displayed module. A common public integer period for both coordinates is \(M3^k\), so a Boolean circuit on \(2N\) coefficient residues suffices. Its size and all arithmetic costs are polynomial. Its construction uses the formula alone.

Use Valiant–Vazirani isolation on a SAT instance and repeat polynomially often. In a unique-witness trial, a shortest vector for \(t=0\) recovers the witness. Alternatively the \(f+1\) values (1), with targets chosen in advance, recover every bit. Clock every call at the promised running time and amplify bounded-error value calls to total error below a small constant per isolated batch. Verify the decoded witness on the original formula. Trials with zero or multiple solutions can violate the supplied fixed-index graph promise, so their answers only count after verification. On an unsatisfiable input there can be no false acceptance. On a satisfiable input the isolation probability is inverse polynomial before repetition. A bounded-error quantum quasipolynomial solver on these circuit descriptions would place NP in bounded-error quantum quasipolynomial time. This is a randomized oracle reduction. [Valiant–Vazirani isolation](https://doi.org/10.1016/0304-3975(86)90135-0)

## Black-box membership

For any hidden binary \(a\), the same test can replace formula verification by an equality query for \(a\). Every membership query uses a constant number of equality queries, including reversible cleanup for a coherent query. Conversely \((a',M)\) for \(t=0\) tests a proposed binary slope \(a'\), since different binary lifts have different residues modulo \(P\). There are \(2^f\) slopes. At \(t=0\), (1) reveals the parity of the Hamming weight. The quantum search hybrid bound gives \(\Omega(2^{f/2})\) queries even for that bit. Compare a computation to the all-zero equality oracle. After \(T\) queries the mean over marked strings of the final-state distances from the null computation is at most \(2T/\sqrt{2^f}\), by Cauchy–Schwarz on query amplitudes. A bounded error on both equally sized parity classes requires a constant mean distance. This comparison is for black boxes. A readable membership circuit also exposes its implementation. [Bennett–Bernstein–Brassard–Vazirani](https://arxiv.org/abs/quant-ph/9701001)

## Exact search on the same lattices in the original input model

A native embedded basis immediately gives \(b\bmod P\): some basis column \((x,Mz)\) has \(z\notin P\) because the projection onto the \(z\)-track is all of \(R\). Divide the residues. Adding the known \(t\) recovers the binary lift of \(a\) and hence the whole first shell.

For an abstract Gram matrix \(G\) and scalar mark \(J\), the native coordinates are unnecessary. Set \(B=M^2+f\). The full lattice has squared normalized determinant
\[
                       (\det G)^{1/(2N)}=M3^{k/2}>8M^2>B.
\]
Compute its canonical filtration at normalized-covolume cutoff \(\sqrt B\). The retained prefix contains every word of squared length at most \(B\), since the projected tail has minimum normalized covolume greater than \(\sqrt B\). The prefix is proper by the displayed determinant bound and is nonzero by (1). Its span is invariant under \(J\), so it is a single line over \(K=\mathbb Q(X)\), namely \(K(b,M)\). Intersecting it with the original integral lattice gives exactly \(R(b,M)\) in native coordinates, since the second entry must be \(Mz\) with \(z\in R\). This intersection and the restricted Gram and mark are computed in the written basis. [Canonical filtration and line extraction](../../REAL_SLOPE_FILTRATION.md#extracting-the-line)

The resulting unary metric is \(q_0(bz)+M^2q_0(z)\). Its squared normalized determinant \(g_{\rm line}\) is at least \(M^2\), by comparison with \(M^2\) times the identity in its native power basis. Thus \(B/g_{\rm line}\le1+f/M^2<5/4\). Apply the rank-one closed-ball algorithm with \(c=3/2\) to the restricted marked Gram. It returns all shortest vectors, transported to the original coordinates, in bounded-error quantum \(N^{O(\log N)}\operatorname{poly}(\beta)\) time at original bit length \(\beta\). [Rank-one fixed determinant ratio](../../TRACE_BOUND_EXACT_SVP.md)

This identifies the precise representation gap on genuine modules: the predicate reduction supplies neither an embedded basis nor an abstract marked Gram for the hard circuit. The known index and ambient marking cannot be substituted for those data. The marked-Gram argument uses an actual short rank-one filtration prefix. On general inputs that prefix can be the whole module, and there is no uniform scalar determinant bound of this size.
