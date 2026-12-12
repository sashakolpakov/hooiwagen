# The position of a shortest product in a projected trace list

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) with \(n\) dyadic, \(F=K^+\), and \(E\subsetneq F\) of degree \(m\), including \(\mathbb Q\). Write \(k=[F:E]=n/(2m)\). In a unary chart \(I\) with positive metric \(\alpha\in F\), take any \(x\in I\setminus\{0\}\). Set
\[
 h=\alpha x\bar x,\quad V=\alpha N_{K/F}(I),\quad
 z=N_{F/E}h,\quad J=N_{F/E}V,\quad D=[J:zO_E].
\]
Then \(z\) is totally positive, \(z\in J\), and \(D=N_K((x)/I)\), by multiplicativity of field and ideal norms. This holds for fractional \(I,V,J\).

**Counting lemma.** Let \(J'\subset J\) be any full-rank additive subgroup of index \(M\). Let \(\ell\ne0\) be any real linear functional of the \(m\) embeddings. Write
\[
                   V_0=\frac{D}{8^m M\sqrt{|\Delta_E|}} .
\]
The affine class \(z+J'\) contains at least \(V_0/2\) totally positive elements with \(\ell(y)\le\ell(z)\). If \(J'\) is an \(O_E\)-ideal and \(V_0>1\), at least \(V_0/2\) such elements satisfy the **strict** inequality. Both conclusions persist for a concave score admitting a nonzero supergradient at \(z\), by using that supergradient for \(\ell\). The score and the congruence may depend on the true product.

Indeed the box \(|\sigma b|\le\sigma z/8\) contains at least \(V_0\) elements of \(J'\). Its half-sized box has volume \(N_E(z)/8^m\) in ordinary embedding coordinates. Averaging over translates modulo \(J'\) gives a translate containing at least this volume divided by \(\det J'=M N_E(J)\sqrt{|\Delta_E|}\) points. Subtract one of those points to obtain the origin-centered assertion. By sign symmetry at least half the points have \(\ell(b)\le0\); adding \(z\) proves the closed-cap count.

For strictness take a nonzero box point \(a\). The real dyadic field has an integral basis \(1,\xi^j+\xi^{-j}\) for \(1\le j<m\), with \(\xi\) primitive of order \(4m\). Each basis element has all conjugates bounded by two. Multiplying the basis by \(a\) gives \(m\) independent members of the ideal \(J'\). Some signed member \(t\) has \(\ell(t)<0\) and \(|\sigma t|\le\sigma z/4\) throughout. The distinct \(z+t+b\) for the preceding nonpositive half stay positive, in \(z+J'\), and strictly cheaper. This applies to geometric mean and to trace minimized anew over totally positive unit multipliers. The latter score is the infimum of positive linear forms. An optimizing unit exists, since a bounded positive weighted trace bounds every embedding of the unit above and its norm one bounds them below. The optimizing form gives a nonzero supergradient.

For an arbitrary additive subgroup the strict assertion can fail at polynomial index. In the canonical unitary case \(J=O_E\) take \(J'=\{a:\operatorname{Tr}_{E/\mathbb Q}a=0\bmod M_0\}\) with \(M_0>\operatorname{Tr}z\). No positive element in this class has strictly smaller trace. At \(k=2\) and parent energy \(\le n\) the trace is polynomial in \(n\), since each conjugate of \(h\) is at most \(n^2/2\). The subgroup index is at most \(M_0\). Equal-cost candidates account for the closed-cap bound on this congruence.

## Uniform size on canonical high-minimum inputs

Take \(I\bar I=R\) with canonical metric and choose its class uniformly in \((1-\mathrm{conj})\mathrm{Cl}(K)\). This group has size \(n^{n/4}e^{O(n)}\), while at most \(X e^{O(n)}\) integral ideals have norm \(\le X\le n^{n/2}\). Each cofactor represents exactly one inverse class. Thus, for a sufficiently large absolute \(A\), outside a fraction \(e^{-\Omega(n)}\) **every** nonzero word has \(D\ge n^{n/4}e^{-An}\). The argument is simultaneous over words, cuts, local tests and embedding weights. It may be intersected with the available high-minimum class bound. [Class count and high minima](../../IDEAL_CLASS_MINIMUM.md) · [Ideal count and earlier product determinant bound](../../RELATIVE_NORM_CHILD_MINIMUM.md)

Here \(J=O_E\). Every such real subfield is standard because \(\mathrm{Gal}(F/\mathbb Q)\) is cyclic. Its absolute discriminant is \((2m)^m/2\) (also one for \(m=1\)). For all proper cuts \(m\le n/4\),
\[
 \frac{D}{2\cdot8^m\sqrt{|\Delta_E|}}
            \ge n^{\,n/4-m/2}e^{-O(n)}
            \ge n^{n/8}e^{-O(n)} .
\]
Even with optimally selected embedding weights this many positive candidates are strictly cheaper without congruences. An adaptive local test whose accepting transcript contains all of \(z+J'\) leaves at least this bound divided by \(M\) in the closed cap, and strictly below the target for ideal congruences when \(V_0>1\). To reduce this particular list to \(Q\ge1\) entries requires \(M\ge D/(2\cdot8^m\sqrt{|\Delta_E|}\,Q)\). This bounds the number of candidates a complete list must emit. The index itself can have polynomial bit length. An operation deciding occupancy of a set without emitting its elements can avoid that cost. [Earlier lifting algorithm from a named product](../../RELATIVE_PRODUCT_VALUE_LIFT.md)

## Conditions at every place

For a **named** totally positive \(y\in J\) on any input, all integral local norm conditions have a direct test. Form \(C=(y)J^{-1}\). At every odd prime ideal \(\mathfrak q\) of \(E\) with \(v_{\mathfrak q}(C)>0\), require
\[
                 f(K/E,\mathfrak q)\mid v_{\mathfrak q}(C).
\]
These conditions are necessary and sufficient. Indeed \(c=y/N_{F/E}(\alpha)\) has \((c)=N_{K/E}(I)\,C\). At an odd place all factors are unramified of the same residue degree \(f\). After accounting for the valuations of \(I\) at those factors, a nonnegative multiple of \(f\) is exactly the possible excess. Assign it to one factor, and use surjectivity of norm on local units. At infinity \(c\) is positive. Thus every local Artin symbol of \(c\) away from the unique dyadic place is trivial. Since \(K/E\) is abelian, global reciprocity forces the remaining symbol to be trivial as well. Local reciprocity gives a dyadic norm preimage; total ramification gives its valuation \(v_{\mathfrak q}(c)\), at least the valuation required by \(I\). This proves integral local feasibility. Factoring the rational integer \(N_E C\), factoring the defining polynomial over the resulting odd finite fields and computing prime-ideal valuations give a bounded-error quantum polynomial-time test in the candidate and chart bit lengths. All its integer factorizations may be verified. The test requires neither the upstairs cofactor of the desired minimum nor its local orientations. [Global product formula and local norm kernels, Milne's *Class Field Theory*](https://www.jmilne.org/math/CourseNotes/CFTc.pdf#page=211)

This test also decides **global field** norm existence for \(c\) amongst these candidates. The dyadic decomposition group is the full Galois group, so the abelian Hasse norm criterion has an identity restriction among its factors. Thus local field norms everywhere are global field norms here. Specifying \(x\in I\) adds an integral global condition, and the named-value test gives no complexity bound for finding such an \(x\). [Koymans and Rome, Lemma 2.1](https://doi.org/10.1112/blms.12978)

A finite congruence around \(z\) does not in general enforce norm representability at primes appearing for the first time in another candidate. For instance, the valuation at an unramified inert prime in a quadratic extension must be even. At any such prime away from the congruence modulus, CRT can prescribe valuation one while retaining the original congruence; adding a sufficiently large positive integer multiple of the CRT modulus attains total positivity as well. The additive box proof by itself counts elements of the lower ideal.

The following smaller lists pass **all** integral local norm conditions. In the canonical unitary ensemble, write \(I=A/\bar A\) by pairing its conjugate prime valuations. At each rational prime choose a semilocal generator \(a\) of \(A\). Multiplication by \(a/\bar a\) sends the completed cube to the completed \(I\) and preserves its \(K/F\) norm. Thus any global norm \(N_{K/E}w\) for \(w\in O_K\) is represented locally from \(I\) at all finite places. Positive values pass at the real places as well. This supplies local compatibility and leaves global membership in \(I\) to be decided.

At the first proper real cut \(k=2\), use any fixed \(H\ge1\) and all positive weights \(\beta\) with \(\operatorname{av}\beta/\mathrm{GM}(\beta)\le H\). On the same classes \(\mathrm{GM}_E(z)=D^{1/m}\ge c_0 n\), \(c_0=e^{-4A}\). Choose \(d=\lfloor c_H n^{1/4}\rfloor\) with \(H(2d+1)^4<c_0n\). Form every monic polynomial \(f\) of degree \(d\), constant term 2, remaining coefficients zero or two. All \(2^{d-1}\) are Eisenstein at 2. At \(\zeta=\zeta_{2n}\) put
\[
 z_f=f(\zeta)f(-\zeta)f(\zeta^{-1})f(-\zeta^{-1})=N_{K/E}(f(\zeta)).
\]
Every conjugate is positive and at most \((2d+1)^4\). Thus \(\operatorname{av}(\beta z_f)<\mathrm{GM}(\beta)\mathrm{GM}(z)\le\operatorname{av}(\beta z)\). Multiplying the displayed Laurent polynomial by \(X^{2d}\) produces a nonzero polynomial of degree \(4d<n\), recovered uniquely from its value at \(\zeta\). It has every possible source polynomial \(f\) in that fiber as a factor. Monicity and irreducibility bound the multiplicity by four. Hence at least \(2^{d-3}\) strictly cheaper distinct values pass the tests at every place, for all these weights simultaneously.

For deeper cuts there is a different all-place bound requiring no weight condition. The symmetric box \(|\sigma a|\le(\sigma z)^{1/(2k)}/2\) contains at least \(D^{1/(2k)}/(2^m\sqrt{|\Delta_E|})\) points of \(O_E\) by the same translate argument. Each nonzero \(a\) gives the genuine cube norm \(a^{2k}=N_{K/E}a\) **strictly below \(z\) at every embedding**, with only the ambiguity \(a\leftrightarrow-a\). The resulting count is at least \((D^{1/(2k)}/(2^m\sqrt{|\Delta_E|})-1)/2\). For any fixed \(\epsilon>0\) and \(m\le n^{1/2-\epsilon}\), this is \(n^{\Omega_\epsilon(m)}\) in the same ensemble, larger than \(n^{O(\log n)}\) when \(m/\log n\to\infty\). The all-place estimates do not assert membership in an additional prescribed residue class. At the nearest cut the arbitrary-weight, arbitrary-congruence count before global norm screening remains the first lemma.

Even the absolute norm cut has many locally admissible values. In the same deep-cut range, for **each** positive weight \(\beta\) there are \(n^{\Omega(k)}\) such strictly cheaper entries. To see this, put \(\eta=\zeta^k\), of order \(4m\). For odd \(a\), the unit
\[
 u_a=\left|\frac{1-\eta^a}{1-\eta}\right|^2
      =N_{K/E}\!\left(\frac{1-\zeta^a}{1-\zeta}\right)
\]
is a global integral norm unit. The equality follows by taking the product over the \(k\) roots of \(X^k-\eta\), then complex conjugation. The circular units have full log rank, and each \(\log|\sigma u_a|\) is \(O(\log(2m))\) by the sine formula. Choose \(m-1\) independent columns and round real coefficients in their log basis for the zero-mean part of \(-\log\beta\). This gives a product \(U\) with \(\max_\sigma(\beta_\sigma \sigma U)\le \mathrm{GM}(\beta)\exp(O(m\log(2m)))\); take \(U=1\) at \(m=1\). [Circular units and their finite index](CIRCULAR_COSET_GENERATOR_SEARCH.md#what-one-needs-to-know-about-the-full-unit-group)

For \(m\le n^{1/2-\epsilon}\), the balancing factor is \(n^{o(k)}\), while \(\mathrm{GM}(z)=D^{1/m}\ge(c\sqrt n)^k\). Every rational prime \(p\equiv1\bmod 8n\) through \(X=n^{k/4}\) therefore gives a cheaper value \(pU\). It is an integral norm locally: the primes over \(p\) split completely, at other odd primes an unramified extension has surjective norm on units, and at 2 the integer \(p\) is a \(2k\)-th power in \(\mathbb Q_2\). Indeed \(v_2(\log p)\ge v_2(8n)\) and division by \(2k\le n\) leaves valuation at least three, in the domain of the 2-adic exponential. At the real places positivity suffices. To count these primes, let \(L\ge1\) be a fixed admissible exponent in Linnik's theorem, and choose an odd auxiliary prime \(q\) between \(X^{1/(3L)}\) and \(2X^{1/(3L)}\). For each nonzero residue mod \(q\), combine it with \(1\bmod 8n\). A distinct prime of size \(O((8nq)^L)<X\) occurs in each class, for all sufficiently large \(n\) in this range. This gives \(n^{\Omega(k)}\) distinct local norms without assuming a supply of small split primes. [Least primes in progressions](https://arxiv.org/abs/0906.2749)

The Eisenstein values and the split-prime values cannot be realized by **any** global word of the chosen \(I\). For the former, \(\mathrm{GM}(z_f)<c_0n\) is below the uniform cofactor floor at that cut. For the latter, \(N_E(pU)=p^m\le n^{n/8}\), again below the same class's cofactor floor. Thus even checking global field norm existence along with all integral local constraints accepts these candidates.
