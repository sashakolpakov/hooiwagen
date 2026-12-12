# Exact short-vector search from relations among Galois conjugates of an ideal

Let \(K=\mathbb Q(\zeta_{2n})\), with \(n\ge2\) dyadic, \(R=O_K\), \(\Gamma=\operatorname{Gal}(K/\mathbb Q)\), and \(j\) complex conjugation. The input is a rank-one module with an integral positive Gram matrix and its scalar action. Divide the Gram by its integer content, the gcd of its entries. In a fractional ideal chart \(I\), the resulting squared norm is \(q(x)=\operatorname{Tr}(\alpha x\bar x)/n\). The weight \(\alpha\) is totally positive and \(P=\alpha I\bar I\subseteq R\) by integrality of all pairings with scalar rotations. Rational linear algebra gives this chart, weight and ideal. Write \(\beta\) for the input bit length.

**Theorem.** Fix a positive integer squared energy bound \(E\) and a positive integer \(s\). Under the computable ideal-class condition below, a deterministic classical algorithm returns every nonzero word through primitive energy \(E\) in \(n^{O_{E,s}(1)}\operatorname{poly}(\beta)\) bit operations. Hence it finds all shortest vectors if the primitive minimum is at most \(E\). This includes some nonprincipal classes where a single field square cannot be normalized to an integral measurement. The general sparsity theorem gives very large constants.

## A test using only the ideal class

For a nonzero sum \(\psi=\sum_{g\in\Gamma}a_g g\) with nonnegative integer coefficients of total weight at most \(s\), write \(I^\psi=\prod_g g(I)^{a_g}\), and similarly for elements. Set \(M=I^\psi\). Keep \(\psi\) if there is a generator \(t\) of \(\bar M/M\) satisfying \(t\bar t=1\). The deterministic prescribed-generator algorithm tests this and produces \(t\), since the ideal times its conjugate is the unit ideal. Enumerating the sums takes \((n+1)^{O(s)}\operatorname{poly}(\beta)\) bit operations for fixed \(s\). Changing the fractional ideal chart by a principal factor preserves the test. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

The sufficient condition is that multiplication by \(1+j\) and by the retained operators has zero common kernel on \(\mathbb Q[\Gamma]\). This is a rational rank test. Indeed \(\Gamma=\langle j\rangle\times\langle5\rangle\) with the second factor cyclic of order \(n/2\), with the trivial second factor allowed. The minus part, on which \(j=-1\), is the product of the fields \(\mathbb Q[X]/\Phi_{2^a}(X)\) for \(2^a\mid n/2\), including the factor at one. Multiplication by an operator is zero or invertible on each field.

At most \(1+\lfloor\log_2 s\rfloor\) operators suffice even as \(n\) grows. To preserve the entire common kernel, choose a retained operator \(\psi\) nonzero on the lowest-order factor hit by any operator. If none is hit, keep the empty list. Suppose this factor has order \(2^a\). On the minus part, \(\psi\) is a signed integer polynomial \(p(X)\) of coefficient \(\ell^1\) norm at most \(s\), by taking \(X\) to act as \(5\). For every higher factor of order \(2^b\) missed by \(p\), the polynomial \(X^{2^{b-1}}+1\) divides \(p\) in \(\mathbb Z[X]\). Their product divides \(p\), and every such factor reduces to 2 modulo \(X^{2^a}-1\). The reduced coefficient vector is nonzero since \(p\) is nonzero at a primitive \(2^a\)-th root. Its \(\ell^1\) norm is at most \(s\), so at most \(\lfloor\log_2 s\rfloor\) higher factors vanish. Add one retained operator for each missed factor that is hit by any operator. Evaluate the polynomials modulo the cyclotomic factors to make this selection.

## What one measurement reveals

For a desired vector \(x\), put \(h=\alpha x\bar x\) and \(B=(x)I^{-1}\). Then \(h\in R\), \(B\) is integral, and \(B\bar B=D=(h)/P\). The field element
\[
                   U=t\,\alpha^\psi (x^\psi)^2
\]
belongs to \(R\) since \((t)\alpha^\psi M^2=P^\psi\subseteq R\). It satisfies
\[
        |\tau U|=\tau(h^\psi)\quad(\tau\in\Gamma),\qquad
        (U)/P^\psi=(B^\psi)^2.                                      \tag{1}
\]
The first equality bounds the list of possible measurements. The second supplies equations for the cofactor ideal. All conjugates of a chosen \(U\) are known once its coefficients are chosen.

For bounded \(E\), the coefficient \(\ell^1\) norm of every eligible \(h\) is at most a constant \(C_E\) independent of \(n\). The integral correlation \(f(a)=\langle x,\zeta^a x\rangle\) on the group of order \(2n\) has nonnegative Fourier coefficients summing to \(q(x)\). Sanders's quantitative idempotent theorem expresses \(f\) as a signed sum of at most \(\exp(E^{4+o(1)})\) coset indicators as \(E\) grows. Antisymmetrizing at the half turn kills every nonsingleton coset, since every nontrivial subgroup contains that turn. It preserves \(f\) and bounds its \(\ell^1\) norm by the number of terms. The first \(n\) entries give the coefficients of \(h\). Any larger effective bound from the quantitative theorem suffices. [Correlation proof](CORRELATION_ROUTE.md) · [Sanders, *Bounds in Cohen's idempotent theorem*](https://arxiv.org/abs/1610.07092)

Enumerate possible \(h\) as sums of at most \(C_E\) signed power-basis units. Check total positivity, normalized trace at most \(E\), membership in \(P\) and integrality of \(D\). Every conjugate of a retained \(h\) is at most \(C_E\). For each selected operator, (1) and Parseval give the exact squared coefficient norm
\[
                    \|U\|_c^2=\operatorname{Tr}((h^\psi)^2)/n
                                   \le C_E^{2s}.
\]
Reject a noninteger norm and enumerate the corresponding integer coefficient sphere. Every word on it has coefficient \(\ell^1\) norm at most its squared norm, so enumeration costs \((2n+1)^{O(C_E^{2s})}\operatorname{poly}(\beta)\). Require \(U\bar U=(h^\psi)^2\) and that the quotient ideal in (1) be integral. The per-operator lists and the list of \(h\) have polynomial size in \(n\) at fixed \(E,s\). Enumerate one entry per selected operator. The bound \(1+\lfloor\log_2 s\rfloor\) makes the joint list polynomial too.

## Recovering the cofactor and the vector

Under the group-ring condition, rational linear algebra gives
\[
             1=c_0(1+j)+\sum_i c_i(2\psi_i),\qquad c_i\in\mathbb Q[\Gamma].
\]
Indeed on every field component one of the displayed multipliers is nonzero. For each tuple from the measurement lists set \(F_i=(U_i)/P^{\psi_i}\). Form the formal product \(B=D^{c_0}\prod_i F_i^{c_i}\). At a real solution, every exponent of every prime in this product is a nonnegative integer. The norm of \(B\) is at most \(\sqrt{ND}\). The denominators in the \(c_i\) can be large in numerical value. Coprime ideal refinement and exact ideal-root extraction using Smith form realize this formal product in deterministic polynomial bit time, with no integer factorization. Reject a nonexistent integral result and verify \(B\bar B=D,\ (B^{\psi_i})^2=F_i\) directly. [Factor-free ideal inversion and bit bounds](FACTOR_FREE_IDEAL_INVERSION.md)

For each surviving \(B\), set \(J=BI\). Since \(J\bar J=(h/\alpha)\), apply the prescribed-generator test to \((J,h/\alpha)\). A returned generator has the required Hermitian value and lies in \(I\). Every generator of the same ideal with that value differs by a unit of absolute value one at every embedding, hence by a power of \(\zeta_{2n}\). Include these rotations, verify membership and energy in the input coordinates and deduplicate. Conversely a desired vector occurs with its own \(h\), measurements and cofactor. This proves the deterministic theorem.

### When the group-ring kernel is nonzero

For an individual \(h\), factor \(D\) by quantum integer factorization and finite-field and ideal arithmetic. Form the union of the full Galois orbits of its prime factors, with variable \(b_Q\) at each prime. Require \(0\le b_Q\le v_Q(D)\), fixing the variables outside the support to zero. For each tuple impose
\[
          (1+j)b=v(D), \qquad 2\psi_i b=v(F_i)\ \text{for each }i .
\]
Here \((g b)_Q=b_{g^{-1}Q}\). Reject factors outside the union by dividing out the computed valuations. On each orbit this permutation representation embeds in the regular representation as functions constant on cosets of the decomposition group. Thus the operator selection above preserves every relevant common kernel. With nullity \(d\) after fixing the outside-support coordinates, choose \(d\) coordinate functions injective on the affine solution space and try their eligible integer values. Since \(ND\le E^n\), there are at most \((1+n\log_2 E)^d\) trials. Run the same ideal and generator checks on surviving integral solutions.

If \(d=O(\log n)\) for every surviving \(h\), this gives a complete bounded-error quantum quasipolynomial algorithm. A single \(h\) meeting that condition admits a complete representation test. Larger unresolved nullity for a different \(h\) can prevent a negative answer for the whole energy ball.

## All homogeneous allocation relations at bounded energy

Even when the input test fails, one can list all norm-one principal fractional ideals whose denominator divides \(D=(h)/P\), for a supplied positive integral profile \(h\) of mean at most \(E\). If \(w\bar w=1\) and its denominator divides \(D\), then \(u=hw\) is integral since \(D\mid(h)\). Moreover \(u\bar u=h^2\). Conversely enumerate the integral coefficient words of squared norm \(\operatorname{Tr}(h^2)/n\le C_E^2\), test this field identity, and retain \(w=u/h\) precisely when its denominator divides \(D\). For this bound on \(h\), the same half-turn proof applies to its integral coefficients even if representation is unknown: its Fourier transform is supported on odd characters and the nonzero entries are the positive conjugates of \(h\) divided by \(n\). Denominators can be computed by ordinary ideal arithmetic and ideals can be deduplicated in HNF. The entire list is deterministic polynomial time for fixed \(E\).

On the conjugate prime pairs, this lists all principal changes between allocations in the box \(0\le b_Q\le v_Q(D)\). Indeed the difference has anti-invariant valuations of magnitude at most \(v_Q(D)\), and a principal ideal of relative norm one has a unitary generator here, by the real-unit square property. Conversely every such difference can be realized by two allocations on those pairs: choose their two first-coordinate exponents with the desired difference in the allowed interval, and give the conjugate coordinates their complementary exponents. Conjugation-fixed primes require even exponents in \(D\) for an allocation to exist. This supplies the homogeneous relations without determining the translate specified by the class of the input ideal. [Unit normalization and the allocation lattice](CLASS_COFACTOR_HEIGHT.md)

## Bounded powers and an order-17 example

For \(\psi=d\,1\), the ideal test asks for a norm-one generator of \((\bar I/I)^d\). The operator is invertible. One may extract \(x\) directly by factoring \(X^{2d}-U/(t\alpha^d)\) over \(K\) and testing its roots in the input ideal and metric. In particular the bounded-energy search on every free rank-one input is classical polynomial time for fixed \(E\). For fixed \(E\), a growing \(d\) with \(C_E^{2d}=O(\log n)\) still gives classical \(n^{O(\log n)}\operatorname{poly}(\beta)\) time. [Free square reconstruction and the order-17 obstruction to lower powers](FOURIER_SQUARE_RECOVERY.md) · [Deterministic field polynomial factorization](https://doi.org/10.1137/0214015)

Take \(I=\mathfrak p/\bar{\mathfrak p}\), \(\mathfrak p=(193,\zeta_{64}-94)\), in degree 32 with the coefficient metric. Its class has order 17 and squared minimum three. The exact ideal equality \(I^2/gI=(m)\) for \(g(\zeta)=\zeta^{41}\) is verified in the replay. Since \(\bar I=I^{-1}\), this gives \(\psi=2+jg\) with \(t=\bar m/m\). It has weight three and acts on the minus part by \(2-g\), invertible since \(g\) has finite order. A single measurement suffices, even though no plain positive power of \(\bar I/I\) below 17 is principal. For the shortest vector \(x=1-\zeta^3+\zeta^{13}\), the recovered cofactor has norm \(123713\) and the measurement has squared coefficient norm \(9473\). The replay verifies the measurement for this vector and enumerates the original shell of 1,024 minimizers. It does not enumerate the large sphere of candidate measurements. In every higher dyadic extension the same relation persists by lifting \(g\). The class retains order 17 by taking norms back to the base, and the coefficient metric is an orthogonal sum of copies of the base metric. [Order certificate](WITTPIC_ALLOCATION.md) · [Minimum under extension](RAMIFIED_SHELL.md) · [Exact measurement and ideal replay](../code/experiments/galois_class_relations.gp)

A separate degree-four replay executes the complete measurement search at energy two on \((1-\zeta_8)\). Each of two operators has rank one on the two-dimensional minus part, and together they determine the cofactor. Exhaustive measurement and ideal checks recover all 24 shortest words, eight for each of the three Hermitian values. [Complete quartic replay](../code/experiments/galois_class_relations_quartic.gp)

## A limitation already at bounded energy

For every sufficiently large dyadic \(n\), choose a prime \(p\equiv1\bmod 2n\) of polynomial size in \(n\), and let \(Q\) be one prime above \(p\). Put \(I=Q/\bar Q\) with its canonical integral unimodular metric. Its squared minimum is bounded by an absolute constant. Fix an integer \(k\) larger than the polynomial exponent for \(p\). Two distinct binary words of weight \(k\) agree in \(R/Q\) for sufficiently large \(n\), since \(\binom nk>p\). Their nonzero difference belongs to \(Q\subset I\) and has squared norm at most \(2k\). [Polynomial split primes and collision bound](SMALL_INDEX_IDEAL_SVP.md)

Every retained operator of bounded weight vanishes on the whole minus part for sufficiently large \(n\). The conjugates of \(Q\) form a regular \(\Gamma\)-orbit, so \((\bar I/I)^\psi\ne R\) whenever \(\psi\) acts nontrivially on the minus part. Its denominator ideal has norm at most \(p^{2s}\). A norm-one generator for this nontrivial ideal forces its denominator norm to be at least \((7/2)^{n/8}\) by the unramified Frobenius height bound. Hence a useful operator needs weight \(\Omega(n/\log n)\). The class order of \(I\) also grows at least as fast. If \(I^d\) is principal, it has a norm-one generator because totally positive real units are squares in this tower, and its denominator norm is \(p^d\). The original lattice is commensurable with \(R\) at index \(p\) on both sides. This demonstrates a limit of the global operator test on a family solvable by the finite-index method. [Height bound and real-unit fact](CLASS_COFACTOR_HEIGHT.md) · [Finite-index SVP](COMMENSURABLE_ORTHOGONAL_SVP.md)
