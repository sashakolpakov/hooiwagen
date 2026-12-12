# Recovering a cyclotomic ideal element of prescribed absolute square

Let \(K=\mathbb Q(\zeta_{2n})\), where \(n\) is a power of two, let \(K^+\) be its maximal real subfield, and let \(I\) be a nonzero fractional \(O_K\)-ideal. Given a totally positive \(h\in K^+\), the problem is to find every \(x\in I\) such that \(x\bar x=h\). Form the real ideal
\[
       \mathfrak d=(h)/N_{K/K^+}(I),\qquad X_0=N_{K^+/\mathbb Q}(\mathfrak d).
\]
If \(\mathfrak d\) is nonintegral there are no solutions. Otherwise a solution gives the integral ideal \(A=(x)I^{-1}\) of absolute norm \(X_0\).

**Theorem.** Fix an odd prime \(p\) and \(\gamma>1\). If
\[
                   p\,X_0^{-(p+1)/n}>\gamma ,
\]
one can list all the solutions in bounded-error quantum \(n^{O_{p,\gamma}(\log n)}\operatorname{poly}(\beta)\) time, where \(\beta\) is the input bit length. This bound is independent of the number of ways to distribute the prime exponents of \(\mathfrak d\) between conjugate primes. In particular \(p=3,\gamma=2\) works when \(X_0<(3/2)^{n/4}\).

Two additional algorithms use the same supplied inputs. Recursion at the dyadic prime covers \(X_0^{2/n}\le c\) for every fixed \(c<2\). Separating computable prime-exponent ranges can cover much larger \(X_0\) with few odd-prime calls. The Hermitian value itself can now be found from the SVP input at a fixed ratio of squared energy to normalized determinant. [Dyadic recursion](DYADIC_NORM_COMPLETION.md) · [Allocation support](FROBENIUS_ALLOCATION_SUPPORT.md) · [Exact SVP at a fixed ratio](TRACE_BOUND_EXACT_SVP.md)

## Computing the residue from the input

Write \(\sigma(\zeta_{2n})=\zeta_{2n}^p\). Put
\[
       C=I^p/(\sigma I),\qquad J=I^p\,\overline{\sigma I},
       \qquad \xi=h^p\sigma h.
\]
There is a unique residue \(r\in C/pC\) for which
\[
                   r\,\sigma z\equiv z^p\pmod{pI^p}
                   \qquad(z\in I).
\]
At each prime over \(p\), let \(c\) generate \(I\) locally. This prime is unramified, \(\sigma\) fixes it, and \(\sigma\) acts on its residue field by raising to the \(p\)-th power. The local residue of \(c^p/(\sigma c)\) therefore works for every \(z\). Applying the congruence to a local generator forces this residue. The Chinese remainder theorem gives the global class. To compute \(r\), impose the congruence on an integral basis of \(I\) and solve a linear system over \(\mathbb F_p\) in a basis of \(C/pC\). The binomial formula gives additivity modulo \(pI^p\). This construction permits arbitrary denominators in the original fractional ideal. [The unramified Frobenius congruence and an earlier height application](CYCLIC_TARGET_SELECTION.md#where-multiplier-selection-reaches-a-limit)

Lift \(r\) to \(C\). Since \(h\in I\bar I\), one has \(r\,\sigma h\in J\). For a solution define \(y=x^p\,\overline{\sigma x}\). Its absolute square is \(\xi\), and
\[
              y-r\,\sigma h=(x^p-r\,\sigma x)\overline{\sigma x}\in pJ .
\]
Thus the input determines the residue of \(y\) even when the residue of \(x\) is unknown.

## Decoding the residue and reconstructing the ideal

Give \(pJ\) the squared length \(q_\xi(v)=\operatorname{Tr}_{K^+/\mathbb Q}(v\bar v/\xi)/(n/2)\). Multiplication by \(\zeta_{2n}\) acts irreducibly and isometrically. The first canonical filtration term is invariant, so the minimum normalized subdeterminant equals the covolume to the power \(1/n\). The coefficient lattice \(O_K\) has covolume one before reweighting. Since \(N_K(J)=N_K(I)^{p+1}\) and \(N_{K^+}(\xi)=N_{K^+}(h)^{p+1}\), this gives
\[
      \operatorname{nd}_{\min}(pJ,q_\xi)
      =\left(p^n N_K(J)/N_{K^+}(\xi)\right)^{1/n}
      =p\,X_0^{-(p+1)/n}.
\]
Every desired \(y\) has length one. Apply the rank-one radius decoder to \(pJ\) at the center \(-r\,\sigma h\), then add \(r\,\sigma h\) to its outputs. The hypothesis puts every desired \(y\) strictly inside the guaranteed radius. A positive integer scaling of the rational Gram scales the radius and the distances identically. Keep the outputs with \(y\bar y=\xi\). The list size depends only on the fixed decoding parameter. [Theorem B(a), formal statement](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414-L422)

For each \(y\) put \(V=(y/\sigma h)\). A solution must satisfy
\[
                   (x)^p/(\sigma(x))=V .
\]
On ideal valuations this is the linear equation \((p-\sigma)v=v(V)\). Factor \(V\) and close its prime support under \(\sigma\). Outside this set the only possible valuations are zero. On a cycle of length \(f\), the inverse is
\[
              (p-\sigma)^{-1}
                =\frac{\sum_{j=0}^{f-1}p^{\,f-1-j}\sigma^j}{p^f-1}.
\]
Reject nonintegral exponents. The powers here have polynomial bit length, and the resulting valuations have magnitude at most \(\|v(V)\|_\infty/(p-1)\). Construct the resulting fractional ideal and check that it lies in \(I\) and has norm product with its conjugate equal to \((h)\). Test it for a generator of absolute square \(h\). A successful generator gives all of its solutions by multiplication by the \(2n\) roots of unity. Check their absolute squares, membership and Frobenius identity and deduplicate across \(y\). Factoring the specified ideals uses quantum polynomial time. The prescribed-generator test uses deterministic polynomial time. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

One can also factor just the input ideal \(\mathfrak d O_K\). Indeed \(A=(x)I^{-1}\) is integral, \(A\bar A=\mathfrak d O_K\), and \(A^p/(\sigma A)=V(\sigma I)/I^p\). Solve the valuation equation on that known support with outside valuations set to zero, then check the resulting ideal equation globally. The restricted permutation matrix has maximum absolute row sum at most one, so subtracting it from \(p\) times the identity gives an invertible system. This version avoids factoring individual decoder outputs.

## Exact degree-64 replay

In \(K=\mathbb Q(\zeta_{128})\), take \(P=(257,\zeta_{128}-9)\), \(w=(2+\zeta_{128})/3\), \(I=wP^{-1}\), and \(h=w\bar w\). The solver receives the ideal basis and \(h\). The relative ideal has absolute norm \(257\), with two possible conjugate allocations. At the two primes over three, \(I\) has valuations \((-1,-1)\).

The computation verifies the cubic Frobenius congruence on all 64 basis elements. Exact centered enumeration on \(3J\) finds the length-one value \(y\) in 129 search nodes. The determinant bound certifies uniqueness. Nearest plane independently finds the same \(y\). Inverting the valuations and testing the resulting ideal recovers exactly the 128 signed rotations of \(w\). A separate local check with unequal valuations \((-1,0)\) verifies both a nonzero and a zero residue. The replay uses classical exact arithmetic. Lattice reduction proposes the final generator in this example, and the computation verifies its principal ideal and absolute square. [Reproducible PARI/GP computation](../code/experiments/frobenius_norm_completion.gp)

## Consequence for exact shortest vectors

For an arbitrary rank-one input with squared energy \(\operatorname{Tr}_{K^+/\mathbb Q}(\alpha x\bar x)/(n/2)\), let \(G\) be its integral Gram, \(g=(\det G)^{1/n}\), and \(d=n/2\). The value ideal is \(\nu=\alpha N_{K/K^+}(I)\). For an energy cap \(B\), put \(X=B^d/N(\nu)=(B/g)^d\). The search for a totally positive value \(b=\alpha x\bar x\) in \(\nu\) applies directly to this real field. For every candidate, use \(h=b/\alpha\). Its relative ideal satisfies \(X_0=N((b)/\nu)\le X\).

Consequently every nonzero vector through \(B\) can be recovered in quantum \(n^{O_C(\log n)}\operatorname{poly}(\beta)\) time whenever \(0\le\log X\le C\sqrt d\,\log(2n)\), for each fixed \(C\). For growing \(d\) the bound on \(\log X\) is \(o(n)\), so the Frobenius test with \(p=3,\gamma=2\) always applies to the recovered scalar. In the finitely many smaller degrees, the fixed-dimensional enumeration in the value-ideal proof applies. If \(X<1\), the interval is empty. Equivalently the upper range is \(\log(B/g)=O(\log(2n)/\sqrt n)\). Under this promise on the squared minimum itself, one can take \(B=\lfloor(X_{\max}N(\nu))^{1/d}\rfloor\) with an integer \(X_{\max}=2^{C'\lceil\sqrt d\rceil\lceil\log_2(2n)\rceil}\) covering the promised range. The minimum is integral. [Scalar recovery by reweighting embeddings](PROJECTIVE_VALUE_IDEALS.md#random-weights-for-the-scalar-search)

There is also a structural conclusion for the fixed interval \(B/g\le e^{1/20}\), in every degree. The scalar uniqueness inequality gives at most one \(b\). For this value \(X_0\le(B/g)^{n/2}\) implies \(\operatorname{nd}_{\min}(3J,q_\xi)\ge3e^{-1/10}>2\). Two norm-one values of \(y\) in its prescribed residue would differ by a vector in \(3J\) of length at most two, so they coincide. The recovered ideal is unique. Thus the nonzero words in this interval, when present, form a single orbit of \(2n\) signed rotations. The quasipolynomial algorithm for finding that orbit from \(I,\alpha,B\) uses the narrower asymptotic bound above. [Scalar uniqueness inequality](PROJECTIVE_VALUE_IDEALS.md#recovering-the-scalar-over-a-wider-range)

On all but an \(e^{-\Omega(n)}\) fraction of canonical unimodular classes, every word has \(N_K((x)I^{-1})\ge n^{n/4}e^{-O(n)}\), even after removing its central ideal content. Here this norm before removal is exactly \(X_0\). The guaranteed Frobenius radius therefore falls below one on all of these classes in growing degree, already for a supplied correct \(h\). The radius calculation leaves this part of worst-case exact SVP unresolved. [Class-count obstruction](QUATERNION_IDEAL_DESCENT.md#the-size-of-the-primitive-norm-ideal)
