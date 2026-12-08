# The denominator of a shortest profile reaches the full dimension exponent

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(\tau(\zeta_{2n})=-\zeta_{2n}\), \(E=F^\tau\), and \(m=[E:\mathbb Q]=n/4\), with \(n\) dyadic and sufficiently large. Count classes uniformly in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\). Take a unitary ideal \(I\bar I=O_K\) in its canonical coefficient metric. For \(0\ne w\in I\) of squared cost \(q(w)\le n\), write \(h=w\bar w\). This is a totally positive integer in \(F\) of mean at most \(n\). Let \(P\) be the numerator of the reduced fractional ideal \((h/\tau h)\) in \(F\). Its denominator is \(\tau P\). Put \(H=N_F P\).

**Theorem.** Outside an \(e^{-\Omega(n)}\) fraction of unitary ideal classes, simultaneously for every such \(w\),
\[
             n^{n/2}e^{-O(n)}\le H\le n^{n/2},\qquad
             n^n e^{-O(n)}\le N_K((\tau P)O_K)\le n^n .
\]
The same lower bound as for \(H\) holds for its squarefree parity part defined below. These bounds include all shortest words, since every canonical unitary ideal has \(\mu\le n\). They are uniform over its isometric unitary representatives. The lower and upper bounds agree up to an exponential factor. The earlier unconditional estimate downstairs had exponent \(n/4\). [Earlier denominator bound and twisted lattice count](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md) · [Squarefree part and its prime support](SHORTEST_PROFILE_RATIO_IDEALS.md)

## Bounding the common ideal factor

The ideal factorization in the earlier denominator proof gives
\[
            (h)=P(C O_F)\mathfrak p_2^\epsilon,\qquad
             N_F(h)=H\,(N_E C)^2\,2^\epsilon,\qquad \epsilon\in\{0,1\}.
\]
The factor remaining after removal of \(P\) is invariant under \(\tau\). At unramified places it descends as an ideal; at the unique ramified prime only an exponent modulo two remains. On the good classes from the earlier estimate \(H\ge n^m e^{-c_1 n}\). Since \(N_F(h)\le n^{2m}\), this puts \(N_E C\le Y=n^{m/2}e^{c_1 n/2}\).

Fix an integral ideal \(C\) of \(E\). Every resulting \(h\) lies in \(CO_F\), of norm \((N_E C)^2\) in the real field \(F\) of degree \(2m\). Apply the twisted real ideal count to this lattice with mean-absolute cap \(n\) and unit embedding weights. Its norm scale is \((N_E C)^{1/m}\), so the number of eligible \(h\) is at most
\[
      \left[c_2\left(1+\frac{n}{\sqrt{2m}(N_E C)^{1/m}}\right)\right]^{2m}
        \le e^{O(n)}\left(1+\frac{n^m}{(N_E C)^2}\right).
\]
Each \(h\) accounts for at most \(e^{O(n)}\) classes: \((w)I^{-1}\) is an integral ideal divisor of \((h)O_K\) in the required inverse class. [Class multiplicity at an affordable profile](../../IDEAL_CLASS_MINIMUM.md#which-classes-a-field-element-can-represent)

Use the fixed Rankin exponent \(s=3/2\). The Euler product gives \(\zeta_E(3/2)\le\zeta(3/2)^m=e^{O(n)}\). At most \(Y^{3/2}e^{O(n)}\) ideals have norm at most \(Y\), and \(\sum_{N_E C\ge X}(N_E C)^{-2}\le\zeta_E(3/2)X^{-1/2}\). Combining the two terms for \(X\le N_E C\le Y\) gives at most \(e^{O(n)}(Y^{3/2}+n^m X^{-1/2})\) classes, including the divisor choices. The unitary group has at least \(n^m e^{-O(n)}\) classes. The first term divided by this count is at most \(n^{-m/4}e^{O(n)}\). Set \(X=e^{An}\) with a sufficiently large absolute \(A\) for the second. Every affordable \(h\) outside an exceptional fraction \(e^{-\Omega(n)}\) then has \(N_E C<e^{An}\). The upper bound \(Y\) from the old theorem is essential to this estimate.

## The denominator and the actual line of a short word

The unclipped geometric-mean estimate gives \(N_F(h)\ge(cn)^{2m}\) for every nonzero affordable \(w\) outside another exceptional class set of proportion \(e^{-\Omega(n)}\). Taking the intersection of these conclusions and using the ideal factorization proves \(H\ge n^{2m}e^{-O(n)}\). The reverse bound \(H\le N_F(h)\le n^{2m}\) holds on every class. Extension of the denominator from \(F\) to \(K\) squares its norm. [Geometric-mean estimate and proof by logarithmic boxes](TYPICAL_PROFILE_SPREAD.md#unclipped-geometric-mean-and-field-norm)

Write \(P=S T^2\) with \(S\) squarefree as an ideal. The earlier squarefree estimate gives \(N_F S\ge n^m e^{-O(n)}\) for every affordable \(h\) on almost every class, and each prime ideal of \(S\) lies over a rational prime \(p\equiv1\bmod 2n\). Consequently \(N_FT\le n^{m/2}e^{O(n)}\). For each \(T\), all resulting \(h\) lie in \(T^2\), whose norm scale in the real count is \((N_F T)^{1/m}\). Sum the same bound \(e^{O(n)}(1+n^m/(N_FT)^2)\) over \(X\le N_FT\le n^{m/2}e^{O(n)}\), now using the Euler product for \(F\). It gives \(N_F T\le e^{O(n)}\) on the remaining classes, and hence \(N_F S\ge n^{2m}e^{-O(n)}\). All exceptional sets here are combined by a union bound. A large product of split prime norms can come from large primes; this estimate supplies no upper bound on the least split prime required in the planted reduction.

For the standard half-degree line \(wL\), \(L=\mathbb Q(\zeta^2)\), put \(J=w^{-1}I\cap L\) and \(D_w=(w)JO_K I^{-1}\). This is the cofactor of its saturated intersection with \(I\). Since \(JO_K\) is \(\tau\)-invariant and \(I\bar I=O_K\),
\[
        (h/\tau h)O_K=\frac{D_w\bar D_w}{\tau(D_w\bar D_w)} .
\]
After cancellation, the norm of the denominator on the left is at most \((N_K D_w)^2\), so \(N_K D_w\ge H\). Also \(J\supseteq O_L\) since \(w\in I\). It follows that
\[
          n^{n/2}e^{-O(n)}\le N_K D_w
          \le N_K((w)I^{-1})=|N_{K/\mathbb Q}w|\le n^{n/2}.
\]
Thus even the actual half-field line of any shortest word has a cofactor at almost the full cap-allowed norm. Its physical gluing index is at most \(n^{n/2}\) by the relative arithmetic-mean inequality and \(J\supseteq O_L\). The ratio of that index to \(N_KD_w\) has logarithm \(O(n)\); the separated-embedding estimate gives \(\Omega(n)\) as well. The reconstruction algorithm from a named cofactor with quasipolynomial ratio therefore does not automatically recover these winning lines. Each of these large norms still has only \(O(n\log n)\) bits. Direct input-dependent computation of a large cofactor and alternative joint optimization remain possible. [Exact gluing ratio and priced line reconstruction](ORTHOGONAL_LINE_COFACTOR_RECOVERY.md) · [Separated pair estimate](TYPICAL_PROFILE_SPREAD.md#separated-pairs-and-the-geometric-mean)

## Trying the cheapest elements of the relative norm ideal

Consider a direct search for \(z=N_{K/L}(w)\) in the entire child ideal \(N_{K/L}(I)\), with \(L=\mathbb Q(\zeta^2)\) of degree \(2m\). The child ideal has absolute norm one. Choose **any** positive invariant unary metric on it, even using the parent input, and scale that metric to covolume one. Its coefficient weight then has absolute norm one. AM–GM on the child embeddings gives
\[
       q_L(z)\ \ge\ |N_L z|^{2/(2m)}
                =|N_K w|^{1/m}\ \ge\ (cn)^2 .
\]
There are at least \(n^{n/4}e^{-O(n)}\) cheaper child words. Indeed a translate of the ball of radius \(cn/4\) in the child has at least its volume in lattice points by averaging. Subtracting one gives distinct words of norm below \(cn/2\); an inscribed cube gives the stated volume in dimension \(n/2\). This count persists in any normalized invariant child metric independently of the number of these cheaper words admitting a suitable parent lift. The argument rules out searching a quasipolynomial prefix of the full norm ideal at this cut. It leaves open a search that uses the original ideal to discard unsuccessful norm values implicitly. [Earlier distinction between a projected list and a jointly liftable value](PROJECTED_NORM_TRACE_LIST_COST.md)
