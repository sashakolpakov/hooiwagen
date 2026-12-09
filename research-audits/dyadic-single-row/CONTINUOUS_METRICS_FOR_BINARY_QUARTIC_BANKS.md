# Continuous evaluation with arbitrary metrics on binary quartic-tag banks

Alexander Kolpakov

The lowest exponent occurring on a semistable coefficient space is a trailing coefficient at every embedding. Jensen's formula bounds it with constant one. As a consequence, adding cross terms to the metric or restricting evaluation to the first semistable term gives the same necessary radius bound as the diagonal computation. The coefficient-quotient argument has an earlier application to Witt polynomials. [Local quartic interpolation](BINARY_QUARTIC_LOCAL_INTERPOLATION_CEILING.md) · [Earlier arbitrary-metric Witt bound](../global-unconditional-audit-2026-12-06/WITT_ARBITRARY_METRIC_MAHLER_CEILING.md)

## The coefficient and evaluation bounds

Let \(K=\mathbf Q(\zeta_{2n})\) have dyadic degree \(n\ge8\), \(O=O_K\), \(\tau(\zeta)=\zeta^{-3}\), and let \(\sigma\) generate \(\operatorname{Gal}(K/\mathbf Q(i))\). Set \(W(x)=x^3\tau x\). The source is a nonzero fractional ideal \(I\) with \(q(x)=n^{-1}\operatorname{Tr}_{K/\mathbf Q}(\alpha x\bar x)\) for totally positive \(\alpha\in K^+\). Geometric means count both embeddings at every complex place. The squared normalized determinant scale is \(g=(NI)^{2/n}\operatorname{GM}(\alpha)\), with \(g(O)=1\) in the unweighted coefficient metric. The normalized trace also defines \(q\) on \(K\otimes_{\mathbf Q}\mathbf R\).

Fix \(d\ge1\), a nonempty support \(A\subset\{0,\ldots,d\}\), and columns \(W(x)^a\sigma(W(x))^{d-a}\). Write \(C_a=(I^3\tau I)^a\sigma(I^3\tau I)^{d-a}\), so \(NC_a=(NI)^{4d}\). Suppose a nonzero coefficient module \(M\) satisfies

\[
 [Y^a Z^{d-a}]M\subseteq(C_aD_a)^{-1},\qquad L_a=n^{-1}\log ND_a,       \tag{1}
\]

where \(D_a\) is integral. The local interpolation theorem obtains (1) for the complete module of forms integral on the actual ideal, using a semilocal ideal generator at all places above each rational prime. The argument below uses only (1). [Coefficient inclusion and bounds](BINARY_QUARTIC_LOCAL_INTERPOLATION_CEILING.md)

Give the span of \(M\) arbitrary positive Hermitian metrics at the complex places, compatible under conjugation. Let \(U\) be its first semistable lattice term with squared normalized determinant scale \(\lambda\). Let \(K_{\eta,U}(x)\) be the squared operator norm of evaluation on \(U_\eta\) at \((\eta W(x),\eta\sigma W(x))\). For \(B>0\) define

\[
 E_B(U)=\max_{x\in K\otimes\mathbf R,\ q(x)\le B}\operatorname{GM}_{\eta}K_{\eta,U}(x).
\]

For either the least or the greatest exponent \(a\) whose coefficient functional is nonzero on \(U_K\),

\[
                  \boxed{\ \lambda E_B(U)\ge (B/g)^{4d}e^{-2L_a}.\ }          \tag{2}
\]

Thus the strict certificate \(\lambda E_B(U)<1\) requires \(B/g<\exp(\min(L_{a_-},L_{a_+})/(2d))\), with \(a_-,a_+\) the two active endpoints. Replacing the minimum by \(\max_{a\in A}L_a\) gives a bound independent of the first term. Computing evaluation on a containing space only increases the operator norm when its metric restricts to the given one.

## Coefficient quotient and flat phases

Let \(J\) be the image ideal of the chosen coefficient functional on \(U\), and \(\kappa_\eta>0\) its squared operator norm. Its exact quotient metric is \(|z|^2/\kappa_\eta\). The kernel is saturated. For rank \(r>1\) the kernel has squared determinant scale at least \(\lambda\) by semistability. The covolume product for the kernel and quotient gives quotient scale at most \(\lambda\). In rank one the quotient has scale \(\lambda\). Hence

\[
   \lambda\operatorname{GM}_\eta\kappa_\eta\ge (NJ)^{2/n}
        \ge (NI)^{-8d/n}e^{-2L_a}.                                     \tag{3}
\]

The second inequality is inclusion of fractional ideals in (1). This step uses the image ideal and requires no free basis for \(I\) or \(U\).

Take an archimedean input of energy exactly \(B\) by setting \(|x_\eta|^2=B/\eta\alpha\) at every place, with independent uniform argument at each of the \(n/2\) complex places and the conjugate argument at its partner. The phase of \(\eta W(x)/\eta\sigma W(x)\) is uniform on the circle. Indeed its map on the phase torus is a character with real differential equal to the \(\eta\) coordinate of \((1-\sigma)(3+\tau)\) on phase vectors satisfying \(t_{\bar\eta}=-t_\eta\). Here \(3+\tau\) is invertible because \(\tau\) has finite order. The functional \(t\mapsto t_\eta-t_{\eta\sigma}\) is nonzero since \(\sigma\) is neither identity nor complex conjugation. A nontrivial torus character sends Haar measure to uniform circle measure.

For each \(\eta\), take a unit polynomial \(f_\eta\in U_\eta\) attaining the coefficient norm \(\sqrt{\kappa_\eta}\). Put \(\gamma=\alpha^3\tau\alpha\). After removing the common phase of \((\eta\sigma W(x))^d\), evaluation of \(f_\eta\) is a univariate polynomial in the uniform ratio phase, with fixed coefficients. At the chosen endpoint its coefficient has squared modulus

\[
               \kappa_\eta B^{4d}/[(\eta\gamma)^a(\eta\sigma\gamma)^{d-a}].       \tag{4}
\]

All coefficients preceding the least active exponent vanish on the whole space \(U_\eta\) since they vanish on \(U_K\). Divide out the corresponding power of the phase variable. Jensen's formula says that the exponential of the mean logarithmic modulus of the resulting polynomial is at least the modulus of its constant term. At the greatest active exponent, reverse the polynomial first. Removed phase monomials have modulus one. The logarithm is integrable even in the presence of roots on the circle. [Mahler measure and the endpoint coefficient inequality](https://arxiv.org/pdf/1810.12413)

Pointwise \(K_{\eta,U}(x)\ge |f_\eta(x)|^2\). Average logarithms over the physical phase torus, sum over embeddings and divide by \(n\). Only the individual uniform marginals enter this sum. The maximum over the flat torus therefore dominates the geometric mean of (4). Since \(\operatorname{GM}\gamma=(\operatorname{GM}\alpha)^4\), we get

\[
                   E_B(U)\ge\operatorname{GM}_\eta\kappa_\eta
                                     (B/\operatorname{GM}\alpha)^{4d}.
\]

Combining this with (3) proves (2). The choices of \(f_\eta\) may differ by place because each evaluation norm is taken separately.

## Denominator estimate and scope

For the denominators of the local interpolation theorem, dyadic \(n\ge16\), and \(d<3^{n/4-2}/8\), its odd and dyadic estimates give \(\max_a L_a/d=O((\log n+\log^2(d+2))/n)\). The degree hypothesis holds eventually when \(\log(d+2)=o(\sqrt n)\). In this range (2) forces the necessary bound \(B/g<1+o(1)\) for arbitrary support size and every such Hermitian metric. This includes quasipolynomial numerical degree. Choosing an active endpoint removes even the constant Mahler loss for interior coefficients. The flat test input belongs to the continuous source ball. A bound justified only on a smaller arithmetic set requires a separate argument. [Local estimate](BINARY_QUARTIC_LOCAL_INTERPOLATION_CEILING.md)
