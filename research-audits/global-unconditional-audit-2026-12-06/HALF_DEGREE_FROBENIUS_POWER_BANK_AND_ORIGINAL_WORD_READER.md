# An exact half-degree Frobenius power bank and its original-word reader

Analytical research note · 11 December 2026

This note identifies an exact whole-source value module of native rank two and raw degree \(n/2\). A line containing one actual first tag has a classical original-word reader. On a nonprincipal ideal, **no positive diagonal metric on this particular whole-source bank has a proper canonical prefix containing a tag**. This assertion includes saturation. It says nothing against an off-diagonal metric or a smaller module generated only by a physical finite shell.

The explicit calculation was obtained in dialogue with the root agent. The published sparse high-degree binary-bank predecessor already acquires endpoint banks in polynomial numerical degree, at native rank two, and gives complete polynomially many Gaussian readers. The general deterministic Galois-character theorem also already acquires the present bank. The contribution here is its exact congruence modulo four, its index, root-character alignment at the half-degree, and the saturated test for all diagonal metrics. There is no claim of a universal first-word selector.

## 1. Conventions and statements

Let \(n\ge4\) be a power of two, and put
\[
 K=\mathbb Q(\zeta),\quad \zeta=\zeta_{2n},\quad
 R=\mathbb Z[\zeta],\quad \pi=1-\zeta,\quad
 \sigma(\zeta)=\zeta^5,\quad h=n/2.
 \tag{1}
\]
Then \(\sigma\) has order \(h\) and fixed field \(\mathbb Q(i)\). Normalize \(v_\pi(\pi)=1\), so \(v_\pi(2)=n\). The prime \((\pi)\) is the only prime above two. All odd primes are unramified in \(K/\mathbb Q\).

An input fractional ideal \(I\ne0\) is given by an ordinary rational basis. Norms are absolute ideal norms, extended multiplicatively to fractional ideals. Define
\[
 V_h(x)=(x^h,(\sigma x)^h),\qquad
 \Gamma_h(I)=\operatorname{span}_R\{V_h(x):x\in I\},\qquad
 C_h(I)=I^h\oplus(\sigma I)^h.
 \tag{2}
\]
The span uses actual global words. The two coordinates are evaluated at the same word, not at independent source variables.

Choose \(c\in I\) generating \(I_{(\pi)}\). Then
\[
 \boxed{\quad
 \Gamma_h(I)=
 \left\{(u,v)\in C_h(I):
       \frac{v}{(\sigma c)^h}-\frac{u}{c^h}
                      \in4R_{(\pi)}\right\},\qquad
 [C_h(I):\Gamma_h(I)]=4^n.
 \quad}
 \tag{3}
\]
If \(I_{(\pi)}=R_{(\pi)}\), as for a canonical unitary ideal \(I\bar I=R\), the congruence is \(v-u\in4R_{(\pi)}\). This simplification is local; it does not assert \(1\in I\).

The full lattice (3) and its integral coefficient dual are acquired in deterministic \(\operatorname{poly}(n,\beta)\) bit time with a fixed exponent of original written height \(\beta\). A supplied \(K\)-line containing \(V_h(x)\) for one original first yields an original shortest word in classical polynomial bit time. Computing (3) does not supply that line. Section 6 proves the stated diagonal-metric restriction.

The original unary metric may be any written positive invariant metric
\[
 q_\alpha(x)=\operatorname{av}_K(\alpha x\bar x),
       \qquad \alpha\in K^+\ \hbox{totally positive}.
 \tag{4}
\]
The reader always compares candidates in this original metric.

## 2. The exact difference ideal is \(4R\)

Put
\[
 D_h=\sum_{z\in R}R\big((\sigma z)^h-z^h\big).
 \tag{5}
\]
We prove \(D_h=4R\), including the boundary case \(n=4,h=2\).

For \(a\ge1\), repeated squaring in a commutative ring gives
\[
 \left(\sum_j z_j\right)^{2^a}
 \equiv
 \sum_j z_j^{2^a}
 +2\sum_{i<j}z_i^{2^{a-1}}z_j^{2^{a-1}}
 \pmod4.
 \tag{6}
\]
The case \(a=1\) is the square expansion. Squaring \(A+2B\) modulo four gives \(A^2\), proving the induction.

Apply (6) to \(z=\sum_{j=0}^{n-1}a_j\zeta^j\), \(a_j\in\mathbb Z\), at exponent \(h\). The diagonal phases are \(\zeta^{jh}=i^j\), fixed by \(\sigma\). In a cross term, \(\sigma\) changes \(\zeta^{(i+j)h/2}\) by the factor
\[
                  \zeta^{4(i+j)h/2}=(-1)^{i+j}.
 \tag{7}
\]
Its coefficient is two, so this sign change disappears modulo four. Thus \(D_h\subset4R\).

At the dyadic prime take \(z=\pi\) and set
\[
 a=\frac{\sigma\pi}{\pi}=1+\zeta+\zeta^2+\zeta^3+\zeta^4,
 \qquad a-1=\zeta\,\frac{1-\zeta^4}{1-\zeta}.
 \tag{8}
\]
The last numerator has valuation four, also when \(n=4\); hence \(v_\pi(a-1)=3\). If \(v_\pi(w)<n\), then
\[
              v_\pi((1+w)^2-1)=2v_\pi(w),
 \tag{9}
\]
because \(w^2\) has smaller valuation than \(2w\). In the squarings from exponent one to exponent \(h\), the last valuation before doubling is \(3n/4<n\). Therefore
\[
 v_\pi(a^h-1)=3h,\qquad
 v_\pi((\sigma\pi)^h-\pi^h)=h+3h=2n=v_\pi(4).
 \tag{10}
\]
There is no equal-valuation cancellation in these squarings.

Let \(\mathfrak p\) be an odd prime of \(R\). If \(\sigma\mathfrak p\ne\mathfrak p\), CRT supplies \(z\in R\) with \(z=1\) modulo \(\mathfrak p\) and \(z=0\) modulo \(\sigma^{-1}\mathfrak p\). Its difference in (5) is \(-1\) modulo \(\mathfrak p\).

If \(\sigma\mathfrak p=\mathfrak p\), the cyclic decomposition group contains \(\sigma\), of order \(h\). The group \(\operatorname{Gal}(K/\mathbb Q)\simeq C_2\times C_h\) has no cyclic subgroup of larger order, so this decomposition group is exactly \(\langle\sigma\rangle\). For the underlying rational prime \(p\), the residue field is \(\mathbb F_{p^h}\), and the fixed field of induced \(\sigma\) is \(\mathbb F_p\). The nonzero \(h\)-th powers have cardinal
\[
 \frac{p^h-1}{\gcd(h,p^h-1)}
          \ge\frac{p^h-1}{h}>p-1.
 \tag{11}
\]
One such power is not fixed by \(\sigma\). Lifting its base supplies a unit difference at \(\mathfrak p\).

Equation (10) and the odd-prime argument determine all valuations and prove \(D_h=4R\). Local existence identifies the ideal; the acquisition algorithm does not factor the input ideal or enumerate these residue fields.

## 3. The actual value module for every fractional ideal

For the ring, \(V_h(1)=(1,1)\), and subtracting \(z^hV_h(1)\) from \(V_h(z)\) gives \((0,(\sigma z)^h-z^h)\). Thus
\[
 \Gamma_h(R)=R(1,1)+(0,4R)
             =\{(u,v)\in R^2:v-u\in4R\}.
 \tag{12}
\]

At \((\pi)\), the actual words \(cz\), \(z\in R\), give
\[
 \operatorname{diag}(c^h,(\sigma c)^h)\Gamma_h(R)_{(\pi)}
                   \subset\Gamma_h(I)_{(\pi)}.
 \tag{13}
\]
Conversely \(x/c\in R_{(\pi)}\) for every \(x\in I\), and \(\sigma\) preserves this local ring. Formula (6) extends to it: it is \(R\) with odd rational denominators allowed, which are units modulo four. This proves exactly the upper inclusion asserted by the normalized congruence (3).

At an odd target prime \(\mathfrak p\), choose \(c_{\mathfrak p}\in I\) generating \(I\) at both \(\mathfrak p\) and \(\sigma^{-1}\mathfrak p\), by ideal CRT. For coinciding primes there is just one condition. The two powers \(c_{\mathfrak p}^h\) and \((\sigma c_{\mathfrak p})^h\) generate the two raw coordinate ideals at \(\mathfrak p\). Values on \(c_{\mathfrak p}R\), together with (12) and the invertibility of four, prove
\[
                  \Gamma_h(I)_{\mathfrak p}=C_h(I)_{\mathfrak p}.
 \tag{14}
\]
Local equality everywhere proves (3). Its normalized difference map is onto \(R_{(\pi)}/4R_{(\pi)}\): take \(u=c^hr\), \(r\in R\), and \(v=0\). This quotient has \(4^n\) elements, giving the index.

The result is independent of the chosen dyadic generator. Directly, \(c'=ce\) for a local unit \(e\), and \((\sigma e)^h\equiv e^h\pmod4\), so the two normalized congruences are equivalent.

### Acquisition and heights

Compute \(I^h\) and \((\sigma I)^h\) by ideal multiplication and HNF. The numerical exponent \(h=n/2\) is charged. Heights are polynomial in \(n,\beta\), and no loop runs to an ideal norm.

An ordinary basis element of \(I\) of minimum \(\pi\)-valuation is a dyadic local generator \(c\). Find it by exact dyadic membership/division after clearing the written denominators. The possible valuation steps are polynomial in their binary heights. Compute \(c^h\) and \((\sigma c)^h\) exactly.

Normalize the actual ordinary raw basis by these two generators. All normalized coordinates are in \(R_{(\pi)}\), so their rational power-basis coefficients have odd denominators. Invert these modulo four. The difference in (3) is an explicit homomorphism \(\mathbb Z^{2n}\to(\mathbb Z/4\mathbb Z)^n\). Integer HNF computes its kernel without listing any of its \(4^n\) syndromes. The resulting actual value lattice has ordinary rank \(2n\) and native rank two.

Its integral coefficient dual
\[
 \Gamma_h(I)^\vee
 =\{(a,b)\in K^2: au+bv\in R
                      \text{ for all }(u,v)\in\Gamma_h(I)\}
 \tag{15}
\]
is obtained by rational linear equations and HNF, including multiplication by the power basis of \(R\). All matrix dimensions and heights are polynomial, with a fixed original-bit exponent. No degree-\(h\) ordinary Veronese dictionary is expanded.

## 4. The first root-character alignment

Every root rotation satisfies
\[
                 V_h(\zeta^j x)=\zeta^{jh}V_h(x),
 \tag{16}
\]
since \(5h-h=2n\). Thus an entire root orbit gives one \(K\)-line in this bank.

The number \(h=n/2\) is the smallest positive exponent with \((\sigma\zeta)^h=\zeta^h\). In particular, at degree one the pair span of a single nonzero root orbit already has rank two. The half-degree therefore changes the actual orbit-retention interface, independently of its compact acquisition.

For comparison, when \(d<h\), the homogeneous binary tags \(x^{d-j}(\sigma x)^j\), \(0\le j\le d\), have the distinct root characters \(\zeta^{a(d+4j)}\) under \(x\mapsto\zeta^a x\). For nonzero \(x\), every coordinate is nonzero. Character orthogonality therefore makes the orbit's tag span all of \(K^{d+1}\); no nonzero homogeneous binary polynomial of degree \(d<h\) vanishes on the entire orbit. At degree \(h\) the two endpoint characters first coincide.

This comparison applies only to equations required on a whole root orbit. A prefix protecting one selected first need not satisfy that condition. Nor does it concern the entire ordinary-coordinate Veronese bank: ordinary coordinate/trace readings are \(\mathbb Q\)-linear and introduce genuine conjugates. Field-polynomial expressions in \(R\)-linear scalar multiples of one unary word form a narrower bank.

## 5. Complete classical original-word readout from a tag line

Suppose a rationally written \(K\)-line \(\ell\subset K^2\) contains \(V_h(x)\) for one nonzero original first \(x\in I\). Compute a nonzero direction \((a,b)\). On a true line both entries are nonzero; otherwise reject this trial. Put \(r_0=b/a\). Then
\[
                      (\sigma x/x)^h=r_0.
 \tag{17}
\]
Factor \(Z^h-r_0\) over \(K\) and retain every linear factor. Unconditional number-field polynomial factorization is polynomial in field degree, numerical polynomial degree and written coefficient height. There are at most \(h\) roots. [A. K. Lenstra, *Factoring polynomials over algebraic number fields*](https://ir.cwi.nl/pub/2541/2541D.pdf)

For each root \(r\), solve
\[
                         \sigma y=r y
 \tag{18}
\]
by rational linear algebra in the original power basis. If nonzero, its solution space is one-dimensional over \(\mathbb Q(i)\): any two nonzero solutions have \(\sigma\)-fixed ratio. Intersect it with \(I\) by HNF. The resulting ordinary rank-two lattice is solved exactly in the restriction of (4) by binary lattice reduction. Verify original membership and evaluate the original metric exactly.

Take the smallest original cost over all sections. The true root is included, so one section contains an original first. Every candidate belongs to \(I\), and hence the least candidate is an original first. False roots, inconsistent equations and empty sections are paid within the same polynomial bound. There is no root-hit sampling factor.

No ideal generator, ideal factorization or original first is supplied to this reader. A rank-one actual finite-shell span would provide the line. Acquiring that span or another first-bearing line remains separate. If the unary presentation arose from an exact marked coordinate change, use its written inverse. For a grade-gap compilation, use precisely its proved minimum readout; do not silently equate different physical metrics or all their ties.

## 6. Saturated tag lines under every diagonal metric

Let the bank metric be any positive diagonal invariant metric
\[
 H_\nu(u,v)=\beta_{0,\nu}|u|^2+\beta_{1,\nu}|v|^2,
 \qquad \beta_0,\beta_1\in K^+\ \hbox{totally positive}.
 \tag{19}
\]
Use normalized trace for the ordinary metric, and \(\operatorname{GM}\) for geometric mean over the \(n/2\) complex places. For an ordinary rank-\(d\) lattice set
\[
 g_H(M)=(\det\operatorname{Gram}_H M)^{1/d}
             =\operatorname{nd}_H(M)^2,\qquad
 g_0=(NI)^{2h/n}
       \sqrt{\operatorname{GM}(\beta_0)\operatorname{GM}(\beta_1)}.
 \tag{20}
\]
The power basis of \(R\) is orthonormal for normalized trace. The raw direct sum has squared normalized determinant \(g_0\). Its index-\(4^n\) sublattice therefore has
\[
                         g_H(\Gamma_h(I))=4g_0.
 \tag{21}
\]

Fix any \(0\ne x\in I\), not necessarily a first. Define integral ideals
\[
                  C=(x)I^{-1},\qquad D=C+\sigma C.
 \tag{22}
\]
For \(v=V_h(x)\), write the actual saturated line as
\[
                         \Gamma_h(I)\cap Kv=A v.
 \tag{23}
\]
Raw coordinate membership implies
\[
 A\subset C^{-h}\cap(\sigma C)^{-h}=D^{-h},\qquad
 (NA)^{2/n}\ge(ND)^{-2h/n}=(ND)^{-1}.
 \tag{24}
\]
The dyadic congruence can shrink \(A\), but cannot reverse the bound.

Normalized-trace determinants on a line give
\[
                 g_H(Av)=(NA)^{2/n}\operatorname{GM}(H_\nu(v)).
 \tag{25}
\]
Applying AM–GM at each place in (19), then using the permutation of places by \(\sigma\) and \(2h=n\), yields
\[
 \begin{aligned}
 \operatorname{GM}(H_\nu(V_h(x)))
 &\ge 2\sqrt{\operatorname{GM}(\beta_0)\operatorname{GM}(\beta_1)}
                  |N_{K/\mathbb Q}x|^{2h/n}\\
 &=2g_0\,NC.
 \end{aligned}
 \tag{26}
\]
Hence the exact saturated lower bound is
\[
 \boxed{\quad
 g_H(\Gamma_h(I)\cap K V_h(x))
                       \ge2g_0\,N(CD^{-1}).
 \quad}
 \tag{27}
\]
The quotient \(CD^{-1}\) is integral, so its norm is a positive integer.

Every canonical filtration term is saturated and root-invariant, hence a \(K\)-subspace section. In native rank two a proper nonzero term has rank one. Strictly increasing canonical slopes force its squared normalized determinant to be strictly less than that of the full lattice. If it contained \(V_h(x)\), equations (21) and (27) would imply
\[
                     2g_0 N(CD^{-1})<4g_0.
 \tag{28}
\]
Thus \(C=D\). Equal norms of \(C,\sigma C\), together with \(\sigma C\subset C\), then imply
\[
                              \sigma C=C.
 \tag{29}
\]
This is a necessity for the actual prefix, including saturation, rather than only a sufficient test on the unsaturated orbit lattice \(Rv\).

### The nonprincipal consequence

A \(\sigma\)-stable integral ideal \(C\) is principal. Away from two, \(K/\mathbb Q(i)\) is unramified. At each odd Gaussian prime the upstairs primes form one \(\langle\sigma\rangle\)-orbit. Equal valuations on that orbit make the odd part of \(C\) the extension of a Gaussian ideal. Its remaining dyadic part is a power of principal \((\pi)\). The Gaussian ring is a PID, so both parts are principal. Since \((x)=IC\), condition (29) would force \(I\) principal. No class-number parity theorem is needed.

There is a larger explicit gap. The unique dyadic prime has the same valuation on \(C\) and \(\sigma C\), so \(CD^{-1}\) has no dyadic factor. At every odd prime \(\mathfrak p\), the residue of \(\zeta\) has exact order \(2n\), whence
\[
                         N\mathfrak p\ge2n+1.
 \tag{30}
\]
If \(I\) is nonprincipal, \(CD^{-1}\ne R\), so
\[
 g_H(\Gamma_h(I)\cap K V_h(x))
                        \ge2(2n+1)g_0>4g_0.
 \tag{31}
\]
Therefore every nonzero original word is excluded from every proper canonical prefix for every metric (19).

For the natural diagonal weights \(\beta_0=\alpha^h,\ \beta_1=(\sigma\alpha)^h\), let \(g=(NI)^{2/n}\operatorname{GM}(\alpha)\). Then \(g_0=g^h\). The stronger conclusion above permits arbitrary totally positive diagonal weights, not only these companion weights. It does not restrict off-diagonal metrics.

## 7. Costs and remaining selection problem

The acquired whole-source value module has polynomial dimension, degree and bit height. There is no scan over a binary-large label modulus and no enumeration of its \(4^n\) dyadic syndromes. Fixed-native-rank canonical filtration on a separately supplied rational positive metric has its previously proved quasipolynomial cost, with the metric's actual written height charged. The output is not asserted to contain a first tag. If it does give such a line, Section 5 completes the reader classically.

On a nonprincipal ideal, changing only the diagonal weights cannot produce a proper first-bearing prefix of this bank. A successful use must change an actual ingredient, such as an off-diagonal metric with proved capture, a different value bank, or acquired finite-shell arithmetic. The exact whole-source formula does not provide any of these. No all-input exact-SVP algorithm is claimed.

An off-diagonal metric can favor a named rational line. Such existence is distinct from acquiring a first-bearing line or metric from the original input.

## 8. Predecessors and audit scope

These operative sources were read statically. No mathematical program, numerical experiment, test or build was run.

- [Sparse high-degree binary banks with a small coefficient-module rank](SPARSE_HIGH_DEGREE_PERTURBED_BINARY_BANKS.md), SHA-256 cb6cffd3819afd31df93049559cdf264648828918de4b2f6622d12f567a42ffc. It already acquires endpoint banks with \(2h+1\) translation predecessors, native rank two, and at most \(h\) complete Gaussian readers. Its credited [parent](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md) has reviewed SHA-256 d804fb9599a123b1bf382330a096f78bb21cf4b9ea37ce7d55871644079e962a. The parent is provenance here; no additional parent result is needed for the proofs above.
- [Deterministic acquisition of complete Galois-character value modules](../dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md), SHA-256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b. It already prices general sparse nonnegative banks with numerical degree charged. Here the special bank is identified exactly without general local closure.
- [Canonical filtration foundations and sampling](../../manuscript/advent-2026-working/CANONICAL_FILTRATION_FOUNDATIONS_AND_SAMPLING.md), SHA-256 1bec45669147e46bec4ca8a161f7dcfc26eb97ce855555466989ba7fd83a139b. Only its elementary saturated filtration and strict-slope facts are used in Section 6.
- [Tensor sections from the product of local patch widths](../dyadic-single-row/TENSOR_SECTIONS_FROM_THE_PRODUCT_OF_LOCAL_PATCH_WIDTHS.md), SHA-256 325b3b0edab93aae9cea4983901658d5a883bbab56afdfa0aaeda32497775431. Section 6 gives its own complete determinant calculation.
- [A same-rank reduction to one cyclic quotient of the coefficient cube](../dyadic-single-row/SAME_RANK_CYCLIC_CUBE.md), SHA-256 4f5ccf2a5666a23dc91a81eb742859828f41d7c49e625ebfc091b697b690c130, and the frozen source-track note FAST_COORDINATES_IN_PERIODIC_CARRY_EQUATIONS.md, SHA-256 947a4660a826949170b406e950d30b04a2bf043afabcdd07403c0f2aeec28440. These motivate the original-label problem but do not supply a winning label to this note. No public checkpoint for the latter snapshot is asserted here.

The proofs above explicitly account for local signs, the \(n=4\) edge, fractional-generator phase, index and squared-determinant powers, actual saturation and every readout branch. The source here is unary; no automatic unary reduction of a higher-rank first shell is asserted.

Provenance: the reviewed private precursor has SHA256 `90e4c3edfb38fb16d909aef982db7c50395485d35329f44dc5879479c06fb9ea`. This repository copy changes only publication metadata and citations.
