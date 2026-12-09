# Using recovered cofactors to solve the check row

At every fixed module rank \(r\ge2\) there are unweighted split-prime checks with normalized squared minimum of order \(n^{(1/2+\delta)/r}\), for an absolute \(\delta>0\), for which the complete first shell can be recovered deterministically in polynomial bit time. The input is just \(n,p,a,c\), with \(P=(p,\zeta_{2n}-a)\), and the task is to minimize squared coefficient length on the nonzero words \(w\in R^r\) satisfying \(c\cdot w(a)=0\bmod p\). The indexing prime has a recoverable prime cofactor and a nonprincipal class with trivial Galois stabilizer. The calculation uses how expensive a nonzero element of \(P\) actually is. This gives a row certificate beyond the one based on \(p^{2/n}\) alone. [All-input cofactor reduction](A_RECOVERABLE_PRIME_COFACTOR_AT_EVERY_FIXED_RANK.md) · [Subfield-row search and its bound](RECOVERING_SUBFIELD_ROWS_ON_A_SPLIT_PRIME_CHECK.md)

## Transporting a certified lower bound

Use the deterministic search from \(n,p,a\) that tries the dyadic scale bounds through \(p\). Each accepted entry gives an actual element \(g\) and a smaller degree-one prime \(D\) with \(P=(g)D^{-1}\). Repeat the same search on the resulting \(D\). Accepted entries give \(h\) and a smaller prime \(J\) with \(D=(h)J^{-1}\), hence
\[
                                P=(g/h)J .
\]
Derive the bare presentation of each prime from its HNF by reducing \(\zeta_{2n}\) in its degree-one residue field. Test the input-only unary first-shell certificates on \(J\) and keep successful branches. There are \(O((1+\log p)^2)\) branches, including conjugate allocations, and every retained equality is verified as an ideal equality. A successful lower bound \(\mu_J\le\mu(J)\) yields
\[
                  L=\mu_J\,2^{\lfloor\log_2\min_\sigma|\sigma(g/h)|^2\rfloor}
                  \ \le\ \mu(P).
\]
Positive algebraic comparisons with powers of two make this a rational bound of polynomial written size. The strict sign of a comparison can be decided by real algebraic arithmetic, including equality at a dyadic endpoint. [Real-line cofactor search](RECOVERING_A_PRIME_COFACTOR_WITHOUT_ITS_SCALE.md) · [Certified unary prime minima](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md)

For existence start with one of the polynomial-bit split primes \(J\) from the latter theorem for which \(\mu(J)/(N J)^{2/n}=\Theta(n^{1/2+\delta})\), with its exact minimum certified from its own input. Take \(D=(h)J^{-1}\) at a higher split prime, with the constant reference shape and the real-line recovery precision for cofactor \(N J\). Take \(P=(g)D^{-1}\) in the same way, with \(N P>N D>N J\). Both are narrow samples with parameters determined before sampling. The two stages have polynomial written cost given \(J\); the solver on a resulting prime uses no sampling. The blind search contains this branch. The squared absolute values of each multiplier are uniformly within a fixed constant factor of their geometric mean. Since that of \(g/h\) squared is \((p/N J)^{2/n}\), the resulting \(L/p^{2/n}\) has order \(n^{1/2+\delta}\). These two inversions preserve the ordinary class of \(J\) at \(P\). [Narrow shaped prime sampler](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

## Solving a row in the original coordinates

With an integer \(m\ge2\), put \(b=(m^{r-1},m^{r-2},\ldots,m,1)\). The decoder takes the least nonnegative lift of \(c_{r-1}\) in one-based indexing as \(m\), verifies \(m\ge2\) and checks every residue of \(b\) against the written row. Put \(S=\sum_{j=0}^{r-1}m^{2j}\). For a native word let \(y=b\cdot w\). If \(y\ne0\), then \(y\in P\) and \(q_0(w)\ge L/S\). If
\[
                                  S(1+m^2)< L,                      \tag{1}
\]
the whole first shell therefore comes from \(b\cdot w=0\).

This exact kernel separates into \(n\) identical ordinary integer relations, one per coefficient of \(\zeta\). In one packet choose the nonzero coefficient at the lowest power of \(m\) in a relation. It is divisible by \(m\), and at least one other coefficient is nonzero. The squared cost is at least \(1+m^2\). Equality forces a coefficient of magnitude \(m\) and a coefficient of magnitude one with opposite sign at the next power. All adjacent pairs occur. Thus the native minimum is \(1+m^2\) and there are exactly \(2n(r-1)\) first words. The numerical values of \(m,p,N D\) enter the running time only through their bit lengths.

To obtain the stated family take \(m=\lfloor(L/16)^{1/(2r)}\rfloor\) on the exhibited successful branch, choosing \(p\) sufficiently tall that \(2\le m<p\). This is only a choice of the row for the existence construction. The solver recovers \(m\) directly from the row. For \(m\ge2\) one has \(S(1+m^2)<2m^{2r}\), so (1) passes and
\[
         \frac{\mu(H_P)}{p^{2/(rn)}} =
         \Theta_r\!\left(\left(\frac{L}{p^{2/n}}\right)^{1/r}\right)
         =\Theta_r\!\left(n^{(1/2+\delta)/r}\right).
\]
This exceeds the small-subfield height-only ceiling for every \(d=O(\log^2 n)\), even with independent rotations of the lanes. Both the cofactor chain and the coefficients of the row can be tested from the bare input. For an arbitrary compiled row the existence of a sufficiently strong lower bound and an affordable exact fiber remains open.

## A rank-two test near the boundary

More generally let \((u,v)\) be a written primitive integer lift of a projective multiple of a rank-two row, \(C=u^2+v^2\), and suppose \(u\ne0\). The exact kernel has a witness of grade \(C\). For \(w=(x,y)\) define \(s=ux+vy\in P\) and \(t=-vx+uy\). The identity \(Cq_0(w)=q_0(s)+q_0(t)\) implies \(q_0(t)\le C^2-L\) for every word of grade at most \(C\) with \(s\ne0\).

When \(K_0=\lfloor C^2-L\rfloor\) lies between zero and \(O(\log n)\), enumerate all integral \(t\) with \(q_0(t)\le K_0\) in \(n^{O(1+K_0)}\) time. For instance write \(t\) as a sum of at most \(K_0\) signed coordinate units. Since \(\gcd(u,C)=1\), integrality of \(x=(us-vt)/C\) forces \(s\equiv u^{-1}vt\bmod C R\). In that class the remaining bound \(q_0(s)\le C^2\) is an ordinary unit ball after division by \(C\). Round each coefficient to its nearest representative. A changed coordinate costs at least \(1/4\) of the total squared radius after division, so at most four can change, with at most three candidate integers per coordinate. Test the resulting \(O(n^4)\) vectors by exact inverse transformation, integrality, the original prime check and source grade. The zero-value kernel is treated directly. If \(K_0<0\) the kernel supplies every first word. These branches also include every tie at \(q_0(w)=C\).
