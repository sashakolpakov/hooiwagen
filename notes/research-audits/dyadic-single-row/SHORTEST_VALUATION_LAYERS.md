# A sharp valuation cutoff for shortest words

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta]\), where \(\zeta\) has order \(2n\) and \(n\ge4\) is dyadic. Put \(\pi=1-\zeta\). On **every** full-rank marked \(R\)-lattice \(L\) of module rank \(r\), with any positive definite shift-invariant Gram \(G\), at least one shortest word \(x\) has
\[
0\le v_L(x):=\max\{j:x\in\pi^jL\}<n/4.
\]
Consequently one can find an exact shortest word using **\((n/4)(2^r-1)\) prescribed affine CVP queries**, with polynomial bit overhead at fixed rank. The query count is independent of the input modulus and height. Each query is a full-dimensional closest-vector problem with its own physical cost.

The earlier affine reduction used all \(n\) layers. The eighth-root pivot and its general sharpness are also established. Combining them gives the quarter-width query count above. The odd-index examples below realize each remaining valuation and prescribe a winning unit residue. [Ramified affine layers](../../RAMIFIED_ROUTE.md) · [Eighth-root pivot and its sharpness](../../DYADIC_PROJECTIVE_CONTENT.md)

## Division at a shortest word

Write \(q(x)=\langle x,x\rangle_G\), \(\theta=\zeta^{n/4}\), and \(s=\theta+\theta^{-1}\). Multiplication by \(\theta\) is an isometry, its adjoint is multiplication by \(\theta^{-1}\), and \(s^2=2I\). Both \(1+\theta\) and \(1-\theta\) generate \(\pi^{n/4}R\). Indeed they have absolute norm \(2^{n/4}\), are supported only at the unique prime over two, and \(N(\pi)=2\). For any \(x\in\pi^{n/4}L\), both \(y_\pm=x/(1\pm\theta)\) therefore belong to \(L\). Since \((2I\pm s)^{-1}=I\mp s/2\),
\[
 q(y_\pm)=q(x)\mp\tfrac12\langle x,sx\rangle_G .
\]
For a nonzero shortest \(x\), each successor costs at least \(q(x)\). Their mean is \(q(x)\), so both are shortest. Each has relative valuation exactly \(v_L(x)-n/4\). Iterating proves the cutoff. For \(n=2\), division by \(1-i\) halves squared length when \(x\in(1-i)L\), so every shortest word has valuation zero and \(2^r-1\) queries suffice.

If every returned minimum must have valuation below the cutoff, scale the rational Gram to integral entries, let \(B\) be any integral incumbent grade, and put \(A=4(B+1)\). Use \(q'(x)=Aq(x)+\langle x,sx\rangle_G\). The second term has absolute value at most \(\sqrt2\,q(x)\), so the integer grade gap and \(A>\sqrt2(2B+1)\) ensure every \(q'\)-minimum is an original minimum. At an original shortest \(x\in\pi^{n/4}L\), the identity above gives \(\langle x,sx\rangle_G=0\). Its successors' \(q'\)-grades average \(q'(x)\) and differ by \(-\langle x,(AI+s)sx\rangle_G=-2q(x)\). One is strictly cheaper than \(x\). This perturbation is optional for finding one minimum.

## The affine queries

The quotient \(L/\pi L\) is an \(\mathbb F_2\)-space of dimension \(r\). Indeed \(2R=\pi^n R\) and the ordinary determinant of multiplication by \(\pi\) on \(L\) has absolute value \(2^r\). Smith normal form of \(I-J\), with \(J\) the written shift, supplies lifts \(u_c\) of all nonzero classes. This works for nonfree modules. For every \(0\le j<n/4\) and \(c\ne0\), query the lattice \(\pi^{j+1}L\) at target \(-\pi^j u_c\) in the original metric. Given a closest vector \(v\), the physical word \(v+\pi^j u_c\) has squared grade exactly the least grade in that affine coset and is nonzero. These cosets partition the tested valuation layers. Taking the cheapest returned word recovers the original minimum, including ties with higher layers. A search for the entire first shell would also have to account for excluded tied words.

All candidate and unsuccessful cosets are charged. If \(C_{j,c}\) is the cost of that closest-vector call, total time is \(\sum_{j,c} C_{j,c}\) plus \(n2^r\operatorname{poly}(\text{input bits})\). The separate grade bounds are \(q(\pi^ju_c)\), supplied by the zero vector in the queried lattice. The nearest distance in a particular coset can exceed the global incumbent. Smith normal forms, representatives, targets and bases all have polynomial bit height. In particular, \((I-J)^j\) uses \(j\le n\) matrix factors of written polynomial bit height. A threshold-only implementation may instead charge the bounded-distance search in every coset, certifying emptiness or returning a word through the given grade. A uniform quasipolynomial bound for all the required calls would yield the same bound for shortest-vector search; the linear number of targets alone gives no such time estimate.

## Sharpness in the ordinary coefficient metric

Fix any integer \(0\le j<n/4\). The fractional lattice \(\pi^{-j}R\) has minimum one, with exactly the signed monomials as shortest words. To see the gap, take \(u\in\pi^{-j}R\setminus R\). Then \(2u\in R\) has a nonzero reduction in \((1+X)^{n-j}\) modulo \(2\), where \(R/2=\mathbb F_2[X]/((1+X)^n)\). Put \(b=n/4\). The factor
\[
 (1+X)^{3b}=1+X^b+X^{2b}+X^{3b}
\]
repeats four copies of the same \(b\)-bit block. Multiplication by this factor depends only on the remaining polynomial modulo \(X^b+1\). The residual factor \((1+X)^{b-j}\) forces the block to have even Hamming weight. A nonzero reduction thus has weight at least eight and \(\|u\|^2\ge2\). For \(j=0\) only the integral case occurs. Every integral nonzero nonmonomial also costs at least two.

The gap can be realized on an integral odd-index principal ideal while prescribing the normalized winning residue. Fix \(k\ge1\) and any unit class modulo \(2^kR\), represented by \(a\in R\). Choose a power of two \(D\) divisible by \(2^{k+1}\) and exceeding \(16\cdot2^j\|a\|_1\). Put
\[
 c=a+D/\pi^j,\qquad J=cR .
\]
Here \(D/\pi^j\in2^kR\), since \(2R=\pi^nR\) and \(j<n\). Thus \(c\in R\) is a \(\pi\)-unit and \(J\) has odd index. Each physical word of \(J\) has the unique form \((D+\pi^j a)u\), \(u\in\pi^{-j}R\). Multiplication by \(\pi^ja\) has operator norm at most \(2^j\|a\|_1<D/16\). From \(2(15/16)^2>(17/16)^2\), the entire first shell consists of \((D+\pi^ja)\) times the signed monomials. Every one has ambient valuation \(j\), since \(v_R(c)=0\), and relative valuation \(v_J(c\pi^j\zeta^i)=v_R(\pi^j\zeta^i)=j\). Dividing the physical words by \(\pi^j\) gives precisely the signed rotations of \(c\equiv a\bmod 2^kR\). A canonical coefficient representative has \(\|a\|_1\le n2^k\); the choices of \(D,c\) and a multiplication-matrix basis of \(J\) use polynomially many bits in \(n,k\).

These examples share the same local ideal \(J_{(\pi)}=R_{(\pi)}\). Even modulo global units, many normalized winning residues occur. A global unit \(u\) has \(u/\bar u\) a root of unity by Kronecker's theorem. The kernel of this homomorphism consists of units in the maximal real field of degree \(n/2\). Hence the image of global units modulo \(2^kR\) has at most \(2n\cdot 2^{kn/2}\) elements. There are \(2^{kn-1}\) local unit residues, giving at least \(2^{kn/2-1}/(2n)\) possible winning classes modulo global units. This count concerns selection from local ideal data. The full written ideal retains the archimedean information distinguishing the examples.
