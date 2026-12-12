# Convex-body point factors and compatible homogeneous cap Grams

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. No mathematical programs, experiments, tests or builds were used.

This note proves an explicit point-evaluation bound and applies it to the already acquired coefficient lattice and rational cap metric of the isolated-spherical-cap construction. For homogeneous physical degree \(T\), in real dimension \(n\ge2\), the new factor is
\[
 A_{n,T}=\frac{n}{n+2T}\binom{n+T}{T}^{\!2}.                 \tag{1}
\]
It is independent of the angular height of a nondegenerate cap. The same factor applies to a polynomial with one parity of physical degrees after homogenization on the prescribed sphere. An arbitrary mixture of even and odd degrees has a related bound for a different, explicitly constructed metric. No assertion that either metric passes the integral-prefix test on every input is made.

The general convex-domain approach belongs to the classical Nikolskii/Christoffel-function framework; see Ditzian and Prymak, [On Nikol'skii inequalities for domains in \(\mathbb R^d\)](https://arxiv.org/abs/1409.5397v2), Constructive Approximation 44 (2016), 23–51. Jacobi orthogonality and normalization are tabulated in [DLMF §18.3, Table 18.3.1](https://dlmf.nist.gov/18.3). We derive the particular finite constants below rather than treating either reference as an algorithm or as a source for an unverified exact formula.

The arithmetic predecessor is [A compatible rational upper Gram on an isolated spherical cap](ISOLATED_SPHERICAL_CAP_COMPATIBLE_GRAM.md), SHA256 a6e41dc24a558c33b3e68b8084149bf9576c6f3b002a31491bc56e9caa687f02. That predecessor already supplies a singleton physical cap in its stated branches, the sphere-identity quotient, finite-counter cap moments, a compatible rational upper metric, and a conditional integral-prefix test. We retain those constructions and their costs. The present homogeneous point factor does not establish the missing passing-metric or occupied-branch theorem.

## 1. The exact endpoint inequality

Let \(n\ge1\), and give \([0,1]\) the probability measure
\[
 d\mu_n(t)=n t^{n-1}\,dt.
\]
For every complex polynomial \(p\) of degree at most \(T\),
\[
 |p(0)|^2\le \binom{n+T}{T}^{\!2}
                  \int_0^1 |p(t)|^2\,d\mu_n(t).             \tag{2}
\]

Here is a direct proof including the normalization. Define
\[
 J_j(t)=\frac{1}{j!\,t^{n-1}}
       \frac{d^j}{dt^j}\left[t^{n+j-1}(t-1)^j\right],
       \qquad j\ge0.                                      \tag{3}
\]
After differentiating, the expression is a polynomial of degree \(j\). Its leading coefficient and its value at the left endpoint are
\[
 \operatorname{lc}(J_j)=\binom{n+2j-1}{j},
 \qquad
 J_j(0)=(-1)^j\binom{n+j-1}{j}.                           \tag{4}
\]
Integration by parts \(j\) times shows that \(J_j\) is orthogonal, for weight \(t^{n-1}\), to every polynomial of degree less than \(j\). All boundary terms vanish: at 1 the factor \((t-1)^j\) has the required multiplicity, and at 0 the factor \(t^{n+j-1}\) does also, including the case \(n=1\).

Applying the same integrations by parts to \(J_j\) itself gives
\[
\begin{split}
 \int_0^1 J_j(t)^2 t^{n-1}\,dt
 &=\binom{n+2j-1}{j}
       \int_0^1 t^{n+j-1}(1-t)^j\,dt\\
 &=\frac{1}{n+2j}.                                      \tag{5}
\end{split}
\]
The second equality follows from the elementary beta integral
\(\int_0^1t^a(1-t)^b\,dt=a!b!/(a+b+1)!\) for nonnegative integers \(a,b\), itself obtained by repeated integration by parts.

Thus \(\phi_j=\sqrt{(n+2j)/n}\,J_j\) is an orthonormal basis for polynomials of degree at most \(T\) in \(L^2(\mu_n)\). Expansion in this basis and complex Cauchy–Schwarz give the sharp endpoint factor
\[
 K_{n,T}=\sum_{j=0}^T
    \frac{n+2j}{n}\binom{n+j-1}{j}^{\!2}.                  \tag{6}
\]
It equals the binomial square in (2). Indeed, for \(j\ge1\),
\[
 \binom{n+j}{j}^{\!2}-\binom{n+j-1}{j-1}^{\!2}
 =\frac{n+2j}{n}\binom{n+j-1}{j}^{\!2},
\]
and the \(j=0\) term is 1. This proves (2), without an asymptotic constant or a real-coefficient restriction.

## 2. Disintegration on an arbitrary convex body

Let \(C\subset\mathbb R^n\) be a compact convex body with nonempty interior. Write \(\mathbb E_C\) for normalized Lebesgue measure. For every complex polynomial \(P\) of total degree at most \(T\), and every \(x_0\in C\),
\[
 |P(x_0)|^2\le \binom{n+T}{T}^{\!2}\,\mathbb E_C|P|^2.
                                                               \tag{7}
\]

To prove this, use polar coordinates about \(x_0\). For a direction \(\omega\), convexity makes the nonempty ray intersection an interval
\[
 \{x_0+r\omega:0\le r\le L(\omega)\}.
 \]
Directions with \(L(\omega)=0\) have zero contribution. With \(r=tL(\omega)\), the conditional radial probability measure is exactly \(n t^{n-1}\,dt\). Its angular mixing weight is proportional to \(L(\omega)^n\). The restriction \(P(x_0+tL(\omega)\omega)\) has degree at most \(T\) and value \(P(x_0)\) at \(t=0\). Apply (2) on each such ray and integrate against the normalized angular weights. This gives (7).

This argument remains valid when \(x_0\) lies on the boundary. The polar integral covers the interior up to a null set; directions of zero length are simply absent. In dimension one it is the same argument on the two possible rays.

The assertion concerns a norm comparison, not an algorithm for moments on every convex body. In particular, (7) does not acquire the volume moments of an arbitrary high-dimensional rational polytope.

## 3. Homogeneous polynomials on spherical caps

Let \(n\ge2\), let \(e\) be a unit vector, and consider the closed cap
\[
 \Omega_a=\{\omega\in S^{n-1}:\langle e,\omega\rangle\ge a\},
 \qquad -1\le a<1.
 \]
Its measure is normalized surface measure restricted to the cap. For every complex homogeneous polynomial \(P\) of degree \(T\),
\[
 \sup_{\omega\in\Omega_a}|P(\omega)|^2
       \le A_{n,T}\,\mathbb E_{\Omega_a}|P|^2,              \tag{8}
\]
with (1), independently of \(a\).

First assume \(0\le a<1\). The solid radial body
\[
 C_a=\{r\omega:0\le r\le1,\ \omega\in\Omega_a\}
 \]
is convex. For \(a=0\) it is a half-ball. For \(a>0\) its cone is defined by
\(\langle e,z\rangle\ge a\|z\|\), the epigraph form of a convex Euclidean cone, and intersecting it with the unit ball preserves convexity. It has nonempty interior.

Homogeneity and radial integration give the exact identity
\[
 \mathbb E_{C_a}|P|^2
 =\left(\int_0^1 n r^{n-1+2T}\,dr\right)
          \mathbb E_{\Omega_a}|P|^2
 =\frac{n}{n+2T}\mathbb E_{\Omega_a}|P|^2.                 \tag{9}
\]
Apply (7) to \(C_a\) and a point of its spherical boundary. Equations (7) and (9) yield (8).

For completeness, larger caps also satisfy the same factor. If \(-1\le a<0\), each antipodal pair has at least one point in \(\Omega_a\), while
\[
 |P(-\omega)|^2=|P(\omega)|^2.
 \]
Consequently
\[
 \mathbb E_{\Omega_a}|P|^2
       \ge \tfrac12\mathbb E_{S^{n-1}}|P|^2.              \tag{10}
\]
The space of restrictions of homogeneous polynomials of degree \(T\) to the sphere has dimension
\[
 d_{n,T}=\binom{n+T-1}{T}.
 \]
Restriction is injective, since a homogeneous polynomial vanishing on the sphere vanishes on every nonzero ray. The reproducing diagonal for the rotation-invariant \(L^2\) norm is constant by transitivity of the orthogonal group, and its integral equals the dimension. Therefore complex Cauchy–Schwarz gives
\[
 |P(\omega)|^2\le d_{n,T}\mathbb E_{S^{n-1}}|P|^2.
                                                               \tag{11}
\]
For \(T\ge1\),
\[
 \frac{A_{n,T}}{d_{n,T}}
 =\frac{(n+T)^2}{n(n+2T)}\,d_{n,T}\ge2,
 \]
because the first factor is at least 1 and \(d_{n,T}\ge n\ge2\). Equations (10) and (11) imply (8). For \(T=0\), (8) is equality and \(A_{n,0}=1\).

An empty cap is discarded. The limiting cap \(a=1\) is one point; it has no positive angular mass, so no normalized integral is asserted. In a lattice application that point is handled by exact membership and filter checks, as in the predecessor.

## 4. Rational quadratic spheres and parity lifts

Let \(q(x)=x^{\mathsf T}Gx\), where \(G\) is a positive rational symmetric matrix, and let \(B>0\) be rational. A cap on \(q=B\) is obtained by one real linear inequality. Its measure here is the Gaussian-induced angular measure: whiten \(q\), use uniform angular measure, and condition on the inequality. It is not unweighted Euclidean surface area on the ellipsoid.

For the proof only, substitute \(x=\sqrt B\,G^{-1/2}\omega\). A homogeneous degree-\(T\) polynomial stays homogeneous of degree \(T\); the cap becomes a spherical cap. Thus (8) holds unchanged on the original ellipsoid. This proof does not require the algorithm to construct a square-root compositum or to use unrelated approximate whitening matrices at separate number-field embeddings.

There is an exact extension that preserves the original cap Gram. Suppose
\[
 f=\sum_{\substack{0\le j\le T\\j\equiv T\pmod2}}f_j,
 \]
where \(f_j\) is homogeneous of degree \(j\). Define
\[
 \widetilde f
   =\sum_{\substack{0\le j\le T\\j\equiv T\pmod2}}
       (q/B)^{(T-j)/2}f_j.                               \tag{12}
\]
Then \(\widetilde f\) is homogeneous of degree \(T\) and equals \(f\) at every point of \(q=B\). Consequently
\[
 \sup_{\mathrm{cap}}|f|^2
       \le A_{n,T}\,\mathbb E_{\mathrm{cap}}|f|^2.          \tag{13}
\]
In particular, an even-degree bank containing a constant term is covered after choosing a common even \(T\). Odd banks use a common odd \(T\).

Equation (12) is a polynomial identity with coefficients in the original number field when \(G,B\) are rational. Its denominators have at most \(O(T)\) times the written bit height of \(B\), in addition to the original coefficient heights. It need not be expanded in all physical variables: in a selected bank it may be retained as an arithmetic expression, or used solely to prove (13), since the original sphere values and original cap moments do not change.

The integral arithmetic is still attached to the original coefficients and original values. No claim that the homogenized coefficient expression belongs to a new integral lattice is needed. The original sphere-identity quotient is unchanged.

## 5. Mixed parity: an explicit alternative metric

For arbitrary \(f\) of total physical degree at most \(T\), put
\[
 f_{\mathrm e}(x)=\frac{f(x)+f(-x)}2,\qquad
 f_{\mathrm o}(x)=\frac{f(x)-f(-x)}2.
 \]
Let \(T_{\mathrm e}\) and \(T_{\mathrm o}\) be degree bounds of the corresponding parity. An absent part can be omitted. Homogenize the two parts separately by (12), and define
\[
 \|f\|_{\mathrm{split}}^2
  =\mathbb E_{\mathrm{cap}}
       (|f_{\mathrm e}|^2+|f_{\mathrm o}|^2).
 \]
Then
\[
 |f(x)|^2\le
  2\max(A_{n,T_{\mathrm e}},A_{n,T_{\mathrm o}})
            \|f\|_{\mathrm{split}}^2
 \quad (x\text{ in the cap}).                            \tag{14}
\]
This follows from \(|u+v|^2\le2(|u|^2+|v|^2)\) and (13) on each parity.

For a vector of polynomial features, the split Hermitian Gram is exactly
\[
 G_{\mathrm{split}}
   =\tfrac12\bigl(G_{\mathrm{cap}}(f(x))
                    +G_{\mathrm{cap}}(f(-x))\bigr).        \tag{15}
\]
The cross-parity terms cancel algebraically, so two Gram constructions suffice. Both use the same physical cap; the second evaluates the reflected polynomial there. Equivalently, it uses the original polynomial on the reflected cap.

The common kernel is precisely the original sphere-identity kernel. Indeed, a polynomial vanishing on a relatively open sphere cap vanishes on the connected sphere by real-analytic continuation; for \(n\ge2\) this applies to real and imaginary parts. If its sphere restriction vanishes, both parity parts vanish there as well. Conversely a zero split norm makes both parts vanish on the cap and hence on the sphere.

The alternative metric can be much larger than the original cap Gram. Even and odd terms may nearly cancel on a thin cap. Removing that cancellation is not a bounded comparison in terms of \(n,T\) alone. Thus (14) gives a new sufficient test with its own measured determinant scale; it does not substitute its point factor into the old determinant without changing the metric.

The half in the parity decomposition causes no integrality assertion about the separate evaluations. We keep the original coefficient lattice and the original evaluation \(f(x)\). Only the auxiliary positive metric is split.

## 6. The compatible rational metric is still actually acquired

We now state the exact interface to the predecessor. For this arithmetic application retain its dyadic field \(K=\mathbb Q(\zeta_{2n})\), with \(n\ge4\) a power of two, ring \(R=\mathbb Z[\zeta_{2n}]\), complex conjugation, and normalized canonical coefficient metric \(q_0(z)=n^{-1}\operatorname{Tr}_{K/\mathbb Q}(z\bar z)\); \(R\) has covolume 1 in that metric. The geometric assertions above do not need this field restriction. Let \(M\) be the actually acquired coefficient-image lattice after quotienting its selected \(K\)-span by sphere identities. Elements of \(M\) have original integral lifts, and their values at each original word under consideration belong to \(R\). Assume the selected features have the predecessor's finite-counter cap-moment construction. This is a hypothesis on the acquired bank, not an assertion about arbitrary implicitly specified finite-shell polynomials. A zero quotient is discarded.

In a selected quotient basis, that construction gives
\[
 G_{\mathrm{cap},\sigma}
       =\sum_{j=0}^{J}\mu_j\,\sigma(A_j),                 \tag{16}
\]
where \(A_j\) are exactly acquired matrices over \(K\), and the real scalar moments \(\mu_j\) are common to every embedding \(\sigma\). In the predecessor's \(F(Q,W)\) bank of degree at most \(D\), one has \(J\le8D\), physical degree at most \(4D\), and the moments are normalized one-dimensional latitude integrals. No full expansion into all \(n\)-variable monomials is used.

Let \(H_0\) be the exact full-sphere Gram on this quotient. The inherited coercivity bound, used only for precision, is
\[
 G_{\mathrm{cap},\sigma}\succeq K_0^{-1}\sigma(H_0),
 \quad
 K_0=2^{2d+16T}(2T+1)^2(2/h_0)^{d+4T},\quad d=n-1,       \tag{17}
\]
where \(0<h_0\le1\) is a written rational lower bound on the cap height. Only \(\log K_0\) is charged. The predecessor proves rational interval approximation of the scalar moments in a fixed polynomial in the written data, selected-bank size, numerical degree, requested precision, and \(\log(1/h_0)\). It does not normalize by an unpriced numerical inverse cap mass.

Here is the resulting upper-metric construction explicitly. Acquire a rational \(\ell_0>0\) below every least eigenvalue of \(\sigma(H_0)\), using determinant and conjugate-height bounds. Put \(\eta=1/(4K_0)\). Approximate every \(\mu_j\) by one common rational \(\widehat\mu_j\), sufficiently accurately that
\[
 \left\|\sum_j(\widehat\mu_j-\mu_j)\sigma(A_j)\right\|_{\mathrm{op}}
          \le\eta\ell_0
 \]
for every embedding. Bounds on the finitely many conjugate entries determine a sufficient precision before approximation. Hermitian-symmetrize if needed, and set
\[
 \widehat H=\sum_j\widehat\mu_j A_j,\qquad
 H_+=\widehat H+\eta H_0.
 \]
Since \(\ell_0 I\preceq\sigma(H_0)\), the approximation error is between
\(-\eta\sigma(H_0)\) and \(+\eta\sigma(H_0)\). Hence
\[
 G_{\mathrm{cap},\sigma}\preceq\sigma(H_+)
       \preceq\tfrac32G_{\mathrm{cap},\sigma}.             \tag{18}
\]
This is one exactly written positive \(K\)-Hermitian form, not a collection of independently rounded embedding matrices.

For the split metric, apply the same construction to the two Grams in (15), or to their common-scalar sum. Reflection has the same cap height and the same full-sphere Gram \(H_0\), since the full sphere is antipodally invariant. Thus (17) and the same argument give
\[
 G_{\mathrm{split},\sigma}\preceq\sigma(H_{\mathrm{split},+})
        \preceq\tfrac32G_{\mathrm{split},\sigma}.          \tag{19}
\]
In the inherited bank, reflection merely changes the signs of the relevant original linear forms: \(Q(x)=q(x)+\epsilon(c+\ell(x))^2\) becomes \(q(x)+\epsilon(c-\ell(x))^2\), while its degree-four \(W\) is unchanged. The same bounded moment counters therefore apply. For another bank this closure and its cost must be established separately.

The exact full-sphere quotient and the original arithmetic lattice are used throughout. We have neither enumerated cap words nor replaced \(M\) by an unacquired span over an unknown finite shell.

## 7. Integral-prefix contraction and the revised sufficient gate

Suppose first that every polynomial in the selected space has the common parity required in §4. For each original cap word \(x\), at every embedding, (13) and (18) give
\[
 |\sigma(f(x))|^2\le A_{n,T}\,\sigma(H_+)[f].
                                                               \tag{20}
\]
Let \(E\ne0\) be the first canonical term of the actual coefficient-image lattice with metric \(H_+\), and let \(\delta\) be its normalized squared determinant scale. The sufficient strict gate is
\[
                         A_{n,T}\delta<1.                \tag{21}
\]
On this gate every element of \(E\) vanishes at every original word in the cap.

For clarity, the usual semistable quotient argument proves this last assertion directly. Rescale the metric by \(A_{n,T}\); the first term is semistable with squared scale \(A_{n,T}\delta\). If evaluation at \(x\) is nonzero on \(E\), its saturated kernel has native rank one less. Semistability and the determinant product formula imply that the rank-one quotient has squared scale at most \(A_{n,T}\delta\). Evaluation is a contraction by (20), so its nonzero image has scale at most that number. But the image is a nonzero integral ideal contained in \(R\), whose scale in the normalized canonical coefficient metric is at least 1. This contradicts (21). The argument uses the actual kernel and quotient metrics and does not require \(E\), its kernel, or its image to be free over \(R\).

For mixed parity, use \(H_{\mathrm{split},+}\), compute its own first-term scale \(\delta_{\mathrm{split}}\), and replace (21) by
\[
 2\max(A_{n,T_{\mathrm e}},A_{n,T_{\mathrm o}})
                    \delta_{\mathrm{split}}<1.            \tag{22}
\]
The same integral argument applies to the original evaluation. If only one parity occurs, use (21) without the factor 2.

The original predecessor's general mixed-degree \(F(Q,W)\) bank is not automatically a same-parity bank: its encoder \(Q\) contains a physical linear term. One must actually use (15) and (22), or restrict to a same-parity subspace and use (21). The old cap determinant cannot silently be combined with (1) in that general case.

Both comparisons are exact algebraic comparisons for the written metric and lattice; raising a normalized determinant comparison to its positive integral exponent avoids numerical root decisions. Equality or failure declines. A vanishing coefficient still requires the separately proved finite original-word reader and its degree, encoder and coverage hypotheses. The present bound does not supply that reader for an arbitrary new bank.

## 8. Costs and the remaining scope

The binomial coefficient in (1) has \(O(T\log(n+T))\) bits and is acquired by exact integer arithmetic. The rational factor \(n/(n+2T)\) has logarithmic height. Thus
\[
 \log A_{n,T}=O(T\log(n+T)).
 \]
For \(T=O(\log n)\) this is \(O(\log^2 n)\), independently of cap height. In contrast, cap height still appears in the moment-precision budget (17), only through its binary logarithm.

Within the predecessor's explicitly written selected-feature model, the moment work remains polynomial in selected rank, \(n\), numerical degree and original data height, with a fixed exponent on that height. Parity homogenization changes no values; reflection adds at most the second moment construction in (15). The numerical rank and degree costs of forming the coefficient lattice and running canonical filtration remain separately charged. In particular the general native-rank filtration bound
\(\exp(O(u^4\log^2(2n)+u^8))\operatorname{poly}(\text{written height})\)
for rank \(u\) is not made cheap merely by having a compact Gram formula.

The point comparison (7) also applies to an actual convex volume cap, including an ellipsoid-ball intersected with a halfspace, for arbitrary total-degree polynomials. It is a different measure from the exact-grade sphere measure and requires its own acquired moment construction and arithmetic interface. No such general moment oracle is inferred here.

This result improves a quantitative sufficient gate on a supplied or acquired physical cap. The singleton-cap idea, conditional coefficient arithmetic and rational upper-Gram construction are inherited and explicitly credited. Isolation of one original minimum, even when obtained by an input-built chamber family, does not imply (21) or (22), does not reveal the occupied branch, and does not make the finite-shell value lattice available. Those original-word recovery questions remain separate.

Proof provenance: the explicit Jacobi endpoint sum and radial disintegration above are elementary specializations of classical polynomial norm methods. Root and Zariski independently checked the cone factor, large-cap reduction and parity extensions; this file contains the complete argument and retains the distinction between the original cap metric and the split alternative. All comparisons here were made analytically, with no mathematical execution.
