# Optimizing large-width dyadic graphs by an exact line at lower precision

Let \(R=\mathbb Z[X]/(X^n+1)\) at dyadic degree \(n\), \(K=\mathbb QR\), and \(\pi=1-X\). Use the ordinary power-basis norm \(q_0\) on each track. The input is \(H\bmod QR\), \(Q\) a power of two of polynomial numerical size, and a rational positive metric \(G\) on the two tracks. Use certified bounds \(\lambda I\preceq G\preceq\Lambda I\), with \(\kappa=\Lambda/\lambda\). Rational bounds of fixed ratio are computable in polynomial bit time whenever \(G\) is well conditioned. The cubic case has \(\lambda=\Lambda=1\).

The following test on the input returns an exact shortest word of the whole graph \(y=Hx\bmod QR\). It applies in particular to dense graphs on which the complete modular indicator has exponentially large bond dimension on every coordinate tree.

## The lower modulus and the remaining integral search

Factor \(Q=mD\) with \(m,D\) powers of two. Seek a nonzero scalar integer \(a\) and a polynomial \(b\in R\) with \(b(1)\) odd. Put \(C=a^2+q_0(b)\). Test
\[
           bH=a\bmod mR,\qquad  m>D C\sqrt{\kappa}.
\]
For a fixed bound on the number of coefficients of \(b\), the search over all splits, positions and signed coefficients costs \((nQ)^{O(1)}\) bit operations up to a polynomial in the written metric size. The second test implies that every coefficient being sought has magnitude less than \(\sqrt m\). Square to perform the comparison. A sufficient certificate with a denser \(b\) can also be processed when a separate algorithm supplies it.

The word \(D(b,a)\) is in the graph. Every minimizing word consequently has cubic energy at most \(\kappa D^2 C\). Every coefficient of \(by-ax\) has absolute value at most \(\sqrt C\sqrt{q_0(x)+q_0(y)}\) by Cauchy–Schwarz, including the signs in negacyclic convolution. These coefficients are divisible by \(m\). The size test forces \(by=ax\) throughout this bound. In particular the graph minimum is attained on the field line \((x,y)=(bz,az)\).

Set \(P=(a,b)\), \(J=P^{-1}\). The parameter of an integral pair on the line ranges over \(J\). The remaining congruence cuts it down to
\[
              J'=\{z\in J:(a-bH)z\in QR\}.
\]
At an odd prime this condition follows from \(az,bz\in R\). At the unique prime above two, \(J_\pi=R_\pi\) because \(b\) is a unit there. Consequently \(J'=\pi^u J\) for an integer \(0\le u\le n\log_2 D\). Indeed \(DJ\subset J'\) since \(a-bH\in mR\) and the odd prime conditions already hold. One can compute \(J\) by rational integral linear equations and \(J'\) by a further kernel computation in the power basis. The index is \(2^u\) since \(N(\pi)=2\). These operations have polynomial bit cost and require no integer factorization.

Write \(u=nt+s\), \(0\le s<n\). The ideal \(\pi^n R=2R\), so \(J'=2^t\pi^sJ\). After the scalar \(2^t\) is removed, the parameter lies between \(2J\) and \(J\). In particular the normalized parameter \(z_0=2\) is available since \(1\in J\). Let \(p\) be the positive generator of \(P\cap\mathbb Z\), found by integer linear algebra. Then \(pJ\subset R\). For every optimal normalized parameter \(z_*\), comparison to \(2\) and the cost of its scalar track give
\[
                  q_0(pz_*)\le K_0=\left\lfloor4\kappa\,p^2 C/a^2\right\rfloor .
\]
The possibly dense rational objective is used exactly in this comparison and in the final tests. Enumerate all nonzero \(h\in R\) of cubic grade at most \(K_0\). For each, test whether \((x,y)=2^t(bh,ah)/p\) is integral and satisfies the given full modular row. Minimize its original \(G\)-cost. Every optimum occurs in the list and all surviving pairs are original graph words. Retaining ties returns the full first shell on this promise.

The integer ball can be enumerated with at most \((2n+1)^{K_0}\) signed-unit step strings since integer \(\ell_1\) norm is at most squared norm. Reject overshoots and remove repetitions if desired. Trial only candidates with \(K_0\) inside the chosen budget. For \(K_0=O(\log n)\) the total running time is \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\), including recognition for bounded support of \(b\), with \(\beta\) the input bit length. All steps are classical. A large index for \(J'\) relative to \(J\) costs only its bit length. The essential reduction is that after removing a rational power of two just one ideal between \(2J\) and \(J\) remains. [Earlier dyadic halving on modular graphs](HALVING_AND_BINARY_TRELLIS.md) · [Polynomial-modulus section with its exact objective](A_POLYNOMIAL_MODULUS_AND_ONE_CUBIC_OUTPUT_AT_THE_ORIGINAL_MINIMUM.md)

## An entire family with large coordinate cuts and polynomial search

Take \(n\ge128\) dyadic, \(b=260-X^{n/128}\) and \(a=257\cdot 2^j\), \(1\le j=O(\log n)\). The ideal \(P=(a,b)\) is the prime of norm \(257^{n/128}\) above the root \(3\) in the \(256\)-th cyclotomic field, and it is nonprincipal. In particular \(p=257\). The norm, nonprincipality, and a small binary correction changing the minimizing parameter on this same primitive line are proved separately. [Nonprincipal prime and explicit change of the first shell](DENSE_DYADIC_CHECKS_WITH_A_SMALL_BINARY_IMAGE_AND_A_NONPRINCIPAL_FIRST_LINE.md)

Use \(D=n\), \(m\) the least dyadic integer strictly exceeding \(D C\sqrt\kappa\), and \(Q=mD\). Fix \(\kappa\) bounded. Take **every** lift \(H\bmod QR\) of \(a/b\bmod mR\). The test succeeds on the graph alone, since \(a,b,m\) occur in its search bank. The numerical bound \(4\kappa\,257^2(1+(260^2+1)/a^2)\) is constant in \(n\). Thus every lifted graph is solved exactly in polynomial time, for the cubic objective or for the indicated bounded-distortion rational objective. The fixed polynomial exponent from enumerating this ball is large. The saturated line in the graph has parameter \(\pi^u P^{-1}\), of the same nonprincipal ideal class for all lifts. The absolute cubic minimum for this family can grow with the choice of \(j\).

There are exactly \(D^n=n^n\) slopes in this bank. For \(j\le c\log_2 n\), the exponent \(h=\log_2 Q\) is bounded by \(A\log_2 n\) for fixed \(A\). The counting theorem for coordinate cuts bounds the base-two logarithm of the number of slopes at modulus \(Q\) admitting any binary coordinate tree with all cut sizes at most \(2^L\) by
\[
                 O(n+h+\sqrt{nhL})
\]
for single-coordinate leaves. Choose a sufficiently small fixed \(\delta_A>0\), then \(L=\delta_A n\log_2 n\) makes the log count less than \((n/2)\log_2 n\) for sufficiently large \(n\). Thus apart from at most a fraction \(n^{-n/2}\), these polynomially solvable graphs have a cut of size \(2^{\Omega_A(n\log n)}\) on *every* binary coordinate tree, including every sequential order. This count uses every possible tree for each slope. It is a statement about the full graph in its given coordinates. Passing to the exact line on an affordable ball is what makes the optimization cheap. [All-order and all-tree count](LARGE_TRELLIS_AND_TREE_CUTS_FOR_DYADIC_CYCLIC_GRAPHS.md)

When \(u>0\) this construction slices the primitive ambient line by an additional dyadic condition. The following bank achieves the same width separation while retaining the whole primitive ambient line.

## Dense denominators recovered without a support assumption

There is a further polynomial recognition trial when \(H\) has known common scalar two-content \(2^j\), meaning \(H=2^j H_1\bmod Q\) with \(H_1\) having an odd coefficient. Test the stronger condition that \(H_1\) is a unit modulo two. For each candidate odd \(c\) with \(0<|2^jc|<\sqrt Q\), take \(b\) to be the centered coefficient lift of \(cH_1^{-1}\bmod (Q/2^j)R\) and \(a=2^jc\). Test the previous certificate with \(m=Q\). This is a sufficient test for arbitrary supports. If the intended \(b\) has all coefficients strictly inside the centered interval, that trial acquires it uniquely. There are only polynomially many trials at polynomial numerical \(Q\).

For an explicit family fix bounded distortion \(\kappa\), take \(j=\lceil4\log_2 n\rceil\), \(a=257\cdot2^j\), \(b_0=260-X^{n/128}\), and use every \(b=b_0+514g\) with \(0\le g_i\le n\). These \(b\) are units at the dyadic prime and agree at \(257\). Hence \((a,b)=(257,b_0)=P\) by checking the primes dividing \(a\). Uniformly \(q_0(b)\le n(260+514n)^2\le a^2\) for \(n\ge128\). Use a single dyadic \(Q>2a^2\sqrt\kappa\) of polynomial size and set \(H=a/b\bmod QR\). The centered reconstruction with \(c=257\) recovers the actual \(b\), since \(Q/2^j>2\|b\|_\infty\). Distinct \(b\) give distinct \(H\) by the same recovery. The whole primitive intersection \(R^2\cap K(b,a)\) lies in the graph because \(D=1\) gives \(u=0\). Every minimizer lies there and the normalized parameter bound is at most \(8\kappa\,257^2\).

The bank has \((n+1)^n\) members at one polynomial modulus. The same all-tree count shows that all but a fraction at most \(n^{-n/2}\), for sufficiently large \(n\), have a full modular cut of size \(2^{\Omega(n\log n)}\) on every binary coordinate tree. Here the entire primitive section agrees with the graph through the optimizer's cap. The algorithm takes the written \(H,Q,G\) as input and recovers \(b\) before any shortest-word search. The model has a bounded normalized parameter ball and a fixed nonprincipal ideal family. The general polynomial-modulus reduction supplies a primitive line but does not give that bound for every ideal class.
