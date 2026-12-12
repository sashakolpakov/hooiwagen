# Local tests on the first Gaussian digits

Fix a dyadic degree \(n\ge4\), put \(b=n/2\), \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and write \(i=\zeta_{2n}^{\,b}\). Let \(\tau(\zeta)=\zeta^{-3}\). Its powers give the \(b\) automorphisms of \(K/\mathbb Q(i)\). For an integral word \(g\) define

\[
 W(g)=g^3\tau(g),\qquad P_g(T)=\prod_{j=0}^{b-1}(T-\tau^j W(g)),\qquad
 S_k(g)=\sum_{j=0}^{b-1}(\tau^j W(g))^k .
\]

The first \(h\) digits here are the \(h\) coefficients immediately below the leading monic term in \(P_g\). At a prime larger than \(h\) they determine and are determined by \(S_1,\ldots,S_h\), by Newton's identities. These are the coefficients encoded by the common integer radix in the [Gaussian norm tower](ROTATION_INVARIANT_QUARTIC_TAG.md). The physical energy \(q(g)\) is the sum of the squares of the integral power-basis coefficients.

## A ternary symbol at the first digit

In \(R/3R\), cubing acts as \(\sigma_3(\zeta)=\zeta^3\). Consequently

\[
             W(g)=\sigma_3(g\bar g)\pmod{3R},\qquad
             S_1(g)/b=q(g)\pmod{3\mathbb Z[i]} .
\]

Indeed the normalized relative trace keeps just coefficient positions \(0,b\), as \(a_0+i a_b\). The constant coefficient of \(g\bar g\) is \(q(g)\), its coefficient at \(b\) is zero by conjugation, and \(\sigma_3\) preserves the constant coefficient. In particular the formula gives the imaginary residue as well.

For a native split prime \(p\equiv1\bmod 2n\), an order-\(2n\) root \(\omega\), and \(P=\ker(g\mapsto g(\omega)\bmod p)\), **every** coefficient mask \(a\in\mathbb F_3^n\) can be written this way while preserving the input prime condition. Lift \(a\) by ternary coefficients and add \(3t\) to the constant coefficient, choosing \(0\le t<p\) so the resulting \(c\) belongs to \(P\). On original grade \(q(f)=e\),

\[
       b^{-1}S_1(f+c)=e+q(c)+2a\cdot f\pmod{3\mathbb Z[i]} .
\]

Also \(f+c\in P\) if and only if \(f\in P\). The translate and its written height are polynomial to compute. To use a translated tag for search, retain the grade of \(f\) and test original vectors after subtracting \(c\). If rotating a physical pair, rotate both \(f\) and \(c\).

All the Gaussian coefficients of \(P_g\bmod3\) lie in \(\mathbb F_3\). More precisely, their monic polynomial is \(A(T)^{b/d}\) for one monic irreducible \(A\in\mathbb F_3[T]\) of degree \(d\mid b\). To see this, 3 has order \(b\) modulo \(2n\), and its powers omit \(-1\), as is already visible modulo eight. Thus \(R/3R\) is a product of two copies of \(\mathbb F_{3^b}\) interchanged by conjugation. Its fixed ring is one copy of this field. On the fixed ring, \(\tau\) acts by the cubing automorphism. The \(b\) conjugates in \(P_g\) therefore trace a complete Frobenius orbit with repetitions. Conversely every element of the fixed ring is \(g\bar g\bmod3\), by taking one component of \(g\) equal to one and prescribing the other. This also realizes every stated polynomial shape. CRT can impose the original \(p\)-row on an integral lift at the same time. This local converse fixes a grade residue through \(S_1\); the size of the physical lift is unrestricted.

## What the split prime sees at the other end of the polynomial

Let \(\mathfrak p\subset\mathbb Z[i]\) be the Gaussian prime specified by \(i\mapsto\omega^b\bmod p\), and let \(u=N_{K/\mathbb Q(i)}g\). Since \(\tau\) fixes the Gaussian field, \(P_g(0)=(-1)^b u^4\). For \(g\in P\) we have \(\mathfrak p\mid u\). Moreover \(T^2\mid P_g(T)\bmod\mathfrak p\), since a zero among the \(g(\omega^{(-3)^j})\) kills the tag readings at two distinct cyclic positions. From \(q(g)\le B\), AM–GM on the \(b\) absolute squared conjugates gives \(|u|\le B^{b/2}\). Thus the possible constant digits come from fourth powers on a known Gaussian prime lattice inside a disk, with \(O(1+B^{b}/p)\) candidates by disk packing. This count can grow exponentially.

## Leading coefficients at the native prime

Fix an integer \(h\ge1\) with \(h<p\), write \(s=b-4\), and assume \(s\ge h\) and

\[
  \frac{(p-1)^s}{p^h}>
  \big((h-1)\sqrt p+1\big)^s+p^{h-1}(h-1)^s .                 \tag{1}
\]

For **every** precision \(A\ge1\), every \(c\in P\), every grade residue \(e\bmod p^A\), and every \(h\) prescribed leading coefficients in \((\mathbb Z[i]/p^A)^h\), there is an integral \(f\in P\) realizing these coefficients for \(P_{f+c}\) and satisfying \(q(f)\equiv e\bmod p^A\). For \(p\ge 2^{n/4}\) and all sufficiently large \(n\), (1) holds for \(1\le h\le (b-4)/2-8\log_2(n+2)\). Indeed \((1-1/p)^s>1/2\) eventually, while each error term divided by \(p^{s-h}\) tends to zero under this bound.

**Power sums over the residue field.** For any \(t_1,\ldots,t_h\in\mathbb F_p\), count the \(s\)-tuples \(z_j\ne0\) satisfying \(\sum_j z_j^k=t_k\) for \(1\le k\le h\). Additive character orthogonality gives a main term \((p-1)^s/p^h\). At any other frequency the polynomial in one coordinate has positive degree at most \(h<p\). Its additive sum over \(\mathbb F_p^\times\) has absolute value at most \((h-1)\sqrt p+1\). Thus the entire error is at most the first term on the right of (1). At most \(p^{h-1}(h-1)^s\) tuples use fewer than \(h\) distinct entries, by assigning an ordered list of \(h-1\) values and one list index per position. For \(h=1\) this exceptional set is empty. Condition (1) gives a solution with \(h\) distinct entries. [Weil bound for polynomial additive sums](https://www.math.toronto.edu/swastik/courses/finitefields-F23/polycharsum.pdf)

At those entries the Jacobian \(kz_j^{k-1}\) is an invertible Vandermonde matrix times a row scaling. Consequently each lift of all \(h\) target moments has a lift of the solution to any precision \(p^A\). At each digit, fix the other \(s-h\) entries and solve the invertible linear correction system modulo \(p\). The lifted entries are units.

**Two independent cycles and one grade.** Work over \(\mathbb Z/p^A\), writing \(\Omega\) for the Hensel lift of \(\omega\) with \(\Omega^n=-1\). The polynomial \(X^n+1\) splits at pairwise unit-separated roots. For \(g=f+c\), let \(X_j=g(\Omega^{(-3)^j})\), \(Y_j=g(\Omega^{-(-3)^j})\) with indices modulo \(b\), and define \(c_j,c'_j\) by the same evaluations on \(c\). All these \(X,Y\) coordinates are freely prescribable by CRT. The two Gaussian components of each \(S_k(g)\) are the sums of the \(k\)th powers of \(X_j^3 X_{j+1}\) and \(Y_j^3 Y_{j+1}\). Here the two components evaluate \(i\) at the two square roots of \(-1\).

Set \(X_0=Y_0=X_2=Y_2=0\), \(X_1=c_1+1\), and leave \(Y_1\) free. On the \(b-3\) remaining sites \(3,\ldots,b-1\) set \(X_3=1\), and for \(3\le j\le b-2\) use \(X_{j+1}=z_{j-2}/X_j^3\). These \(s=b-4\) interior edges carry arbitrary chosen units \(z_1,\ldots,z_s\). Every other edge has zero tag. Perform the construction independently for \(Y_3,\ldots,Y_{b-1}\). Given the desired polynomial coefficients, compute their power sums in the two Gaussian components and use the preceding lemma for the two unit sequences.

Finally the constant coefficient of \(f\bar f\) gives

\[
          q(f)=\frac2n\sum_{j=0}^{b-1}(X_j-c_j)(Y_j-c'_j)
                         \pmod{p^A}.
\]

The coefficient of \(Y_1\) is \(2/n\), a unit. Choosing \(Y_1\) enforces the grade and preserves every tag edge, including the two adjacent to site one. As \(X_0=0\) and \(c\in P\), the reconstructed \(f\) satisfies the original prime check. Lifting its power-basis coefficients to integers completes the proof.

Thus the first roughly \(n/4\) Gaussian coefficients at the native prime admit every local value, even with its full local quadratic grade and a native translate selected from the input. A bounded integral search can distinguish configurations that this local relaxation accepts. In particular, using a high \(p\)-adic precision alone in this coefficient prefix leaves the missing global bound on the cost of selecting an attained point.

## Finite checks

At degree eight the replay exhausts all \(3^8=6561\) ternary physical words. It obtains all 81 residue norm profiles and verifies that their 24 Gaussian polynomial reductions are exactly the stated powers of irreducibles. At \(n=32,p=257,\omega=11\), inequality (1) holds for \(h=3,s=12\). The replay prescribes both components of the first three Newton sums, constructs smooth lifts to \(257^4\), inverts the full physical Fourier transform, and recomputes the exact Gaussian polynomial and its two residues. Eight independent checks include all-zero moment targets and a nonconstant native translate. Each prescribes local grade one, where the true native shell is empty since a coefficient unit evaluates to a nonzero signed root. [Gaussian local digit replay](../code/experiments/gaussian_local_digits.py)
