# Exact cyclotomic SVP through 1.96167 times the determinant scale

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), with \(n\ge2\) a power of two, \(R=O_K\), \(E=K^+\), \(m=n/2\). Let \(I\) be a fractional ideal with squared physical norm \(q(w)=\operatorname{Tr}_{K/\mathbb Q}(\alpha w\bar w)/n\) for totally positive \(\alpha\in E\). An integral marked unary Gram matrix also suffices, by recovering these coordinates through the scalar orbit and trace pairing. Write \(g(A)=\operatorname{covol}(A)^{2/\operatorname{rank}_{\mathbb Z} A}\) in the given metric, and \(g=g(I)\).

**Theorem.** For the rational constant \(C=1.96167\), the whole nonzero ball through any \(B\le Cg\) can be listed in bounded-error quantum time \(n^{O(\log(2n))}\operatorname{poly}(\beta)\), where \(\beta\) is the input bit length. This gives an exact shortest vector whenever \(\mu(I)\le Cg\), including on nonfree inputs. Clear a common Gram denominator and compute \(\lfloor Cg\rfloor\) by integer powers for the minimum version. For \(n=2\) use Gaussian ideal arithmetic. At larger degree the search runs two branches on the same input. One finds the real field line of a word without knowing its Hermitian value. The other finds the value and then completes it. [Earlier trace and standard-line theorem](../../HYBRID_TRACE_LINE_SVP.md)

The later two-prime algorithm lists the ball through \((5/2)g\) without a restriction on the ideal class. [Frobenius trace and projective theorem](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

The fixed cutoff can be raised to every fixed \(C<2\) on all principal ideals, on ideals admitting a sufficiently close norm-one center, and on ideals passing a separate test along the dyadic tower. The proofs use the separation of norm-one phases. [Near-center theorem and a nonprincipal example](NEARBY_NORM_ONE_GENERATORS_AND_THE_RADIUS_TWO.md) · [Lower-field test](HALF_FIELD_PHASES_AT_NEARLY_INVARIANT_CENTERS.md)

## The actual real line and two ways to find its phase

For \(w\ne0\) define \(U=wE,\ J=(I/w)\cap E,\ D=(w)JR/I,\ A=(w)/I\). The integral ideal \(D\) depends only on \(U\). Since \(w\in I\), \(O_E\subseteq J\), whence \(ND\le NA\). Normalize the trace metric on each field by its own degree, and put \(g_E=g(O_E)\) in its unweighted trace metric. With \(b=\alpha w\bar w\) and geometric mean over real embeddings, the two relevant ratios are exactly
\[
 \frac{g(I\cap U)}{g_Eg}=(ND)^{1/m},\qquad
 t=\frac{\operatorname{GM}(b)}g=(NA)^{1/m}.
\]
Indeed \(g(I)=(NI)^{2/n}\operatorname{GM}(\alpha)\) and \(g(wJ)=g_E(N_EJ)^{2/m}\operatorname{GM}(\alpha w\bar w)\). The two conjugate embeddings above each real place have the same absolute value. The phase \(\theta=w/\bar w\) satisfies \(\theta\bar\theta=1\) and
\[
                  (\theta)=U_0D/\bar D,\qquad U_0=I/\bar I .
\]
For a supplied \(T\ge1\), enumerating all integral ideals \(D\) with \(ND\le T^m\) thus lists every real line of ratio at most \(T\) in \(2^{O(m\log T)}\operatorname{poly}(\beta,n)\) bounded-error quantum work. The list of ideals has size \(O(T^{2m})\) by the uniform bound on \(\zeta_K(2)\). Enumerate rational primes up to the same norm cutoff, decompose them and form products within the bound. For each trial run the prescribed-generator test on \(U_0D/\bar D\) with absolute square one. For every generator and its \(2n\) root multiples, solve \(x=\theta\bar x\) by rational linear algebra, intersect with \(I\) and check the determinant bound. A nonempty solution space is exactly one \(E\)-line. This pays every rejected ideal and generator. [Small-ideal enumeration and the other quadratic cuts](../../SLOPE_IDEAL_DESCENT.md) · [Prescribed generator, Theorem 1.3](https://arxiv.org/abs/1706.07373)

For every fixed \(1<T<\sqrt2\), the same line list costs \(n^{O_T(\log(2n))}\operatorname{poly}(\beta)\), independently of \(T^m\). Apply the dyadic phase theorem to the known ideal \(U_0\): the sum of the absolute errors in its prime valuations from \((\theta)\), weighted by log prime norm, is at most \(2\log ND\le n\log T\). All phases have absolute square one. The theorem supplies the phases directly from these bounds, including unknown odd prime support. Intersect and filter as above. It makes no assumption on the sizes of the individual conjugates of \(w\). [Dyadic phase list and its bit complexity](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

There is also a single Frobenius calculation for \(T<3^{1/4}\). Take \(\sigma(\zeta)=\zeta^3,\ V=U_0^3/(\sigma U_0)\), and write \(z=\theta^3/(\sigma\theta)\). Then \(z\bar z=1\) and \((z)=V D'/\bar D'\), with \(D'=D^3\sigma\bar D\) and \(ND'\le T^{2n}\). At \(n\ge4\) each prime over three has norm \(3^{n/2}\), so \(D\bar D\) avoids them. Compute \(r\in V/3V\) such that \(r\sigma a=a^3\bmod 3U_0^3\) for \(a\in U_0\), by imposing the equations on an integral basis. At each prime above three the ratio of the cube of a local generator to its Frobenius is the required class. Thus \(z-r\in3V\) locally there even for fractional \(U_0\). Choose a global lift \(r\in V\). Away from three one has \(z-r\in V/\bar D'\). For a fixed degree \(k\) the polynomial module
\[
                \sum_{j=0}^k (3V)^{-j}(Z-r)^j
\]
therefore evaluates inside \((\bar D')^{-k}\). Give the ordinary monomial coefficients squared norm \((k+1)\sum_j|a_j|^2\) at each place and average. Its evaluation at \(z\) has operator norm at most one. Translation is unitriangular and \(NV=1\), giving squared determinant scale \((k+1)3^{-k}\). Every nonzero image ideal has squared scale at least \(T^{-4k}\). Choose fixed \(k\) with \((k+1)(T^4/3)^k<1\). The evaluation lemma makes the first canonical filtration term vanish at every such \(z\). Factor one nonzero form and keep the roots in \(K\) of absolute square one. Recover the possible ideal of \(\theta\) from \((3-\sigma)\operatorname{div}(\theta)=\operatorname{div}(z)\) on the Frobenius cycles of the factored support. The inverse on a cycle of length \(f\) is \(\sum_{j<f}3^{f-1-j}\sigma^j/(3^f-1)\), with polynomial-bit entries. Reject fractional exponents and use the norm-one generator test. This calculation uses the unknown real line's denominator budget and the known absolute square of its phase. [Earlier Frobenius calculation for a supplied Hermitian value](../../FROBENIUS_NORM_COMPLETION.md) · [Canonical evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

## Real binary forms in the inherited metric

For a dyadic maximal real field \(E_0\) of degree \(2d\), let \(E_1\) be its maximal real half-degree subfield and \(P\) a unary fractional \(O_{E_0}\)-ideal with a positive trace metric. Regard \(P\) as rank two over \(O_{E_1}\), using the real positive definite binary metric at each embedding obtained by the normalized relative trace. We can list every saturated \(E_1\)-line \(W\) with
\[
                         g(P\cap W)\le c\,g(P)
\]
in \(d^{O_c(\log(2d))}\operatorname{poly}(\beta)\) quantum time for every fixed \(c<2\). The case \(d=1\) also admits ordinary planar reduction or direct enumeration.

Extend the rank-two module to the standard CM cyclotomic field \(K'\) with real field \(E_1\) and give the extension the Hermitian complexification of the real binary metric. For a rank-\(r\) projective \(O_{E_1}\)-module, its squared determinant scale is \(g(O_{E_1})\) times the product of the squared determinant-ideal norm and the metric determinant norm, each raised to \(1/(dr)\). After extension both determinant-ideal and metric norms square, the base degree doubles, and \(g(O_{K'})=1\). Thus both the ambient and line scales divide by the same \(g(O_{E_1})\). Here the determinant-ideal factor before taking the power is \(N(\det P)^2\). Flatness over the Dedekind ring, or splitting the torsion-free quotient by a saturated line, gives \((P\cap W)O_{K'}=P O_{K'}\cap K'W\).

Form the degree-\(k\) binary polynomial lattice from the symmetric power of the algebraic dual of \(PO_{K'}\). At each place give it \((k+1)\) times the uniform circle mean of \(|p(x)|^2\), evaluated on the *real* unit circle in the local metric. In real orthonormal coordinates the forms \((X+iY)^j(X-iY)^{k-j}\), \(0\le j\le k\), give distinct Fourier frequencies and are orthonormal before multiplying by \(k+1\). Their values on the real unit circle have modulus one, so point evaluation there has operator norm at most one after the multiplication. The two-variable change of coordinates has determinant of modulus 2. Its degree-\(k\) symmetric power has determinant of modulus \(2^{k(k+1)/2}\), giving monomial Gram determinant to the power \(1/(k+1)\) equal to \((k+1)2^{-k}\). For general local metric \(H\) the same quantity acquires the factor \((\det H)^{-k/2}\). The normalized trace Gram is rational and computable: uniform real-circle moments of \(2k\) linear factors sum the products of their \(H^{-1}\) pairings over all pair partitions, divided by \(2\cdot4\cdots(2k)\).

Consequently the squared determinant scale of the form lattice is \((k+1)2^{-k}g(PO_{K'})^{-k}\). For a nonzero vector \(v\) in a sought real line, evaluate at its real coordinates. The image lies in the \(k\)-th power of its integral content ideal in \(PO_{K'}\). Dividing by this ideal's norm as in the intrinsic binary-form argument leaves \(g((P\cap W)O_{K'})^k\) in the evaluation bound. Thus \((k+1)(c/2)^k<1\) suffices for every such extended line to vanish on the first canonical term. Choose this fixed \(k\), compute one nonzero polynomial from the term, factor it, and retain the directions defined over \(E_1\) in the original coordinates. At most \(k\) directions pass. Only the auxiliary form module uses the CM extension, of ring rank \(k+1\); each physical child is the original saturated real line of ordinary dimension \(d\). [Intrinsic evaluation, saturation and filtration algorithm](../../BINARY_FORM_DESCENT.md#intrinsic-line-bound-and-an-example)

For a real unary node write \(g^*(P)=g(P)/g(O_{E_0})\). This quantity is nondecreasing along saturated real lines. Indeed the relative trace of the weight of \(v\) dominates its relative geometric mean, and \((v)J O_{E_0}/P\) is integral for the child scalar ideal \(J\). The same determinant calculation as for the first real cut gives \(g^*(P\cap E_1v)\ge g^*(P)\). Also \(q(v)\ge g^*(P\cap E_1v)\) by the ideal norm bound and AM–GM. For a real dyadic field of degree \(s\) its integer ring in normalized trace metric has an orthogonal integral basis with squared norms \(1,2,\ldots,2\): in the ambient cyclotomic power basis take \(1\) and \(\zeta^j+\zeta^{-j}\) for \(1\le j<s\). Hence the ring scale \(2^{1-1/s}\) decreases on passage to \(E_1\). It follows that every word through \(B<c\,g^*(P)\) has ordinary child/parent ratio below \(c\) at every subsequent real edge. For weak inequalities use any slightly larger fixed \(c<2\). Recurse on the output lines to degree one and check the integer multiples there.

## Combining the two branches

Take \(T=141421/100000\), \(u=9/10\), so \(T^2<2\). For \(t\le T\) the dyadic phase calculation finds \(wE\), and its real node satisfies \(g^*(I\cap wE)\ge g\). Therefore the real-circle descent lists \(w\) for \(B\le Cg\). All branches can discard nodes with \(g^*>B\). Their ordinary squared determinant scale is at most \(2B\); reducing each physical basis in the root coordinates bounds the new bit lengths polynomially in the original input, by the determinant and the least eigenvalue of the root Gram. No guess of \(t\) is needed.

For \(t>T\) run the Laguerre scalar search on the original Hermitian value \(b\). In its squared evaluation bound the factor from \(\operatorname{GM}(b/g)^{-a}\) is now at most \(T^{-a}\). All metric, filtration and root computations are the original ones. Taking \(a=uk\), the limiting logarithm of the sufficient bound divided by \(k\) becomes
\[
 (1+u)\log\frac{C}{c(u)}-u\log T,\qquad
 c(u)=\sqrt{\mathrm e}\,(1+u)^{(1-u)/2}u^{u^2/(2(1+u))}.
\]
It is strictly negative for the given rational parameters. An integer-arithmetic certificate, with \(e_0=\sum_{j=0}^{11}1/j!\), is
\[
 C^{380}<e_0^{190}(19/10)^{19}(9/10)^{81}T^{180}.
\]
A sufficiently large fixed multiple \(k\) of ten therefore works uniformly. The algorithm can choose the first such multiple with the strict finite determinant test. Factor the resulting form and apply the prescribed-value decoder to each positive root within the physical cap. Every true root has normalized cofactor \(t\le B/g<2\), the required hypothesis. [Finite Laguerre bound and its limit](../../TRACE_BOUND_EXACT_SVP.md#recovering-positive-values-from-a-fractional-ideal) · [Completion from a named value](../../DYADIC_NORM_COMPLETION.md)

The limiting constant for this pair of tests is \(\sup_{u>0}c(u)2^{u/(2(1+u))}\), approximately \(1.9616791182\). For \(L(u)\) the log of this expression, \(L''(u)=\log(u/2)/(1+u)^3\). The derivative starts positive, increases to zero on \(u>2\), and has exactly one zero on \((0,2)\), at approximately \(u=0.90126790\). Every fixed constant strictly below the supremum can use rational parameters with positive slack. The rational certificate above suffices for the stated theorem.

All searches take verified physical intersections, preserve the original energy, and deduplicate returned words. A real root phase has at most \(2n\) torsion multiples per final ideal. Subsequent real nodes have constant branching and logarithmic depth. At the rational leaf the generator's squared length is at least \(g\), so through \(Cg<2g\) at most its two signs are needed. Amplifying the quantum calls over the quasipolynomial tree preserves the stated time and error bounds. The cubic phase branch gives an independent weaker cap, for example \(C=1.89\) with \(T=1.315,\ u=1\), since \(T^4<3\) and \(C^2<\mathrm e T\). Canonical unary ideals can have \(\mu/g=\Omega(n)\); this fixed-ratio theorem leaves that range open. [Large-minimum classes](../../IDEAL_CLASS_MINIMUM.md)
The fixed parameters are large. For the phase test at the stated \(T\), one sufficient degree is \(k=3{,}000{,}000\). Indeed \(k(1-T^2/2)>15\) and \(\sum_{j=0}^{31}15^j/j!>k+1\). The inequality \(1-x\le e^{-x}\) gives \((k+1)(T^2/2)^k<1\). The finite check below tests the example's shortest vector directly in its residue classes.

## An exact example between the two cutoffs

Take \(n=32\), \(p=47809\), \(r=22586\), and \(I=(p,X-r)^{-1}\) in the coefficient metric. Trial division through \(218\) verifies primality, and \(r^{32}=-1\bmod p\). The quotient \(I/R\) has \(p\) elements. Its representatives are the multiples of \((1,r^{-1},\ldots,r^{-31})/p\) modulo the coefficient cube. Indeed the displayed numerator is a nonzero eigenvector of the signed shift with eigenvalue \(r\) modulo \(p\), and hence multiplication by \(X-r\) clears the denominator. For a fixed nonzero residue the least square after multiplying by \(p^2\) is the sum of the centered coefficient squares. The following complete integer check includes every such residue.

```python
p, n, r = 47809, 32, 22586
assert all(p % d for d in range(2, 219)) and pow(r, n, p) == p - 1
coefficients = [pow(r, -j, p) for j in range(n)]
def squared_numerator(t):
    return sum(((t * v + p // 2) % p - p // 2) ** 2 for v in coefficients)

assert min((squared_numerator(t), t) for t in range(1, p)) == (3417148275, 1202)
assert 3417148275 > p ** 2 == 2285700481
```

The nonzero words in the zero residue class have minimum one, so \(\mu(I)=1\) and \(g(I)=p^{-1/16}\). The ratio \(p^{1/16}=1.960962794\ldots\) lies strictly between \(1.733615\) and \(1.96167\). Multiplication of the Gram by \(p^2\) gives an integral presentation with the same ratio. Extension to any higher dyadic cyclotomic field preserves the example: grouping the coefficient sites by their exponent modulo the extension degree gives an orthogonal sum of copies of \(I\), preserving both the minimum and the determinant scale.

## A principal ideal on which the value search finds the minimum

For a different check take the degree-64 positive integral Gram on \(I=R\) in the two-orbit example. Its first shell consists exactly of the signed rotations of \(f=1-X+X^3\) and \(\bar f\) and its squared minimum is 63. In this example even the full small-height phase list at every \(T<\sqrt2\) misses every minimizer. To see this, \(X^3\bar f=1-X^2+X^3\) and \(f-X^3\bar f=X(X-1)\). A prime dividing \(f\) and \(\bar f\) would therefore divide \(X-1\), where \(f\) is congruent to one. Hence the cofactor \((f)\) and its conjugate are coprime. The phase of every minimum has \(\exp(H_R(f/\bar f)/64)=|Nf|^{1/32}\).
[Original metric and exact first-shell certificate](../../FULL_DEGREE_PHASE_PAIR.md#certifying-the-first-two-shells)

For an exact determinant check, evaluate the field norm on the Gram polynomial and on \(f\). At degree \(2d\) replace \(a(X^2)+Xb(X^2)\) by \(a(Y)^2-Yb(Y)^2\bmod (Y^d+1)\), down to degree one. These integer operations give \(Nf=65456257\) and
\[
 \det G=2872343843750167794178472190705561726197206756623687108537531941166045733098090420173038816619521.
\]
Integer powers verify \((Nf)^4>2^{64}\) and \(19596^{64}\det G<630000^{64}<19597^{64}\det G\). Thus \(1.9596<\mu/g<1.9597\) and the Hermitian-value branch covers the whole first shell. The norm-one generator \(1\) of \(I/\bar I\) alone does not determine a winning real line.
