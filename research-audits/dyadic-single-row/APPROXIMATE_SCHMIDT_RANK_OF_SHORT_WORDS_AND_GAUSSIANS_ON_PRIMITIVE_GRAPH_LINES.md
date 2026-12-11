# Approximate Schmidt rank of short words and Gaussian amplitudes on primitive graph lines

Use the canonical unary inputs and polynomial-modulus presentations of [the actual cap-rank theorem, source SHA-256 7cc10cc2](POLYNOMIAL_CAP_MEMBERSHIP_RANK_ON_EVERY_COORDINATE_TREE_OF_A_PRIMITIVE_LINE.md). Write \(I\) for the original unimodular rank-\(n\) ideal lattice, \(\Gamma\subseteq\mathbb Z^{2n}\) for the full systematic graph, and \(P=SI\) for its primitive line. The original squared minimum is at least \(cn\), with \(c>0\) absolute. The squared singular values of \(S\) lie between \((1-\epsilon)D^2\) and \((1+\epsilon)D^2\), \(0<\epsilon\le1/2\). The graph agrees with the line through squared cubic cap \(8D^2 n^2\), and the certified cap \(B_{\rm cap}\) is at most \((2n)^A\). Fix \(A\) as \(n\) grows. The conclusions hold for all sufficiently large \(n\), simultaneously over all such presentations of all but an \(\exp(-\Omega(n))\) fraction of the canonical classes.

Use one Hilbert-space register per ordinary coefficient. The results concern a coherent pure state whose squared amplitudes are the specified probabilities. Arbitrary word-dependent complex phases are allowed. For a normalized amplitude array \(\psi\), write \(p_{\max}(T)\) for the largest **squared** Schmidt coefficient across cut \(T\). A normalized state of Schmidt rank \(r\) has squared overlap with \(\psi\) at most \(r p_{\max}(T)\), by singular-value decomposition and Cauchy–Schwarz. A relative Frobenius error at most \(\eta<1\) in an unnormalized array therefore requires rank at least \((1-\eta^2)/p_{\max}(T)\), by the optimal truncated singular-value approximation.

## Disjoint supports across a small cut

The quoted theorem gives the following uniform data. Every binary coefficient tree has an edge with a set \(T\) of at most \(2\alpha n\) coordinates and projection rank \(s=\operatorname{rank}(\operatorname{pr}_T S)\ge\gamma n\), for constants \(\alpha,\gamma>0\) depending only on \(A\). The same holds for sequential orders. No nonzero word of the interpolating graph supported on \(T\) has squared cubic norm at most \(B_{\rm cap}\). For \(k\ge1\) there are at least \(k^n\) original words of length at most \(k\sqrt n\): average the number of points in a translated half-radius ball and take differences from one of its points. For each fixed prefix, the number of preimages in an original ball of radius \(R\) is at most \((1+2R/\sqrt{cn})^{n-s}\), by packing in its affine fiber.

In any graph ball \(\|w\|^2\le B\) with \(4B\le B_{\rm cap}\), a suffix can be completed by **at most one prefix**. The difference of two such completions would be a nonzero graph word supported on \(T\) of squared norm at most \(4B\). Hence the rows of the entire coefficient array on that ball have disjoint supports. Its squared singular values are precisely the squared row norms. This holds on every subset of the ball and for any amplitudes there. In particular the largest row mass, measured relative to the normalization of the actual state, controls approximate rank.

Take \(k=K\), a sufficiently large constant depending on \(A,c\), or \(k=\sqrt n\). Consider the uniform state on the whole graph ball of squared radius \(B=(1+\epsilon)D^2k^2n\), with the inequality interpreted directly on integer grades. The ball contains \(k^n\) words. All its words are \(Sx\) with \(\|x\|\le\sqrt3\,k\sqrt n\), so
\[
              p_{\max}(T)\ \le\ (1+2\sqrt{3/c})^n k^{-s}.
\]
The bound is \(\exp(-\Omega(n))\) at \(k=K\) and \(\exp(-\Omega(n\log n))\) at \(k=\sqrt n\). The first ball has squared radius within a fixed factor of the actual graph minimum, which is at least \((1-\epsilon)D^2cn\). These same exponents apply to a **single attained shell** working on every tree. First select a most populous original grade in the ball of radius \(k\sqrt n\) in \(I\), then a most populous cubic image grade within that grade. There are at most \((k^2n+1)(B_{\rm cap}+1)\) grade pairs, a polynomial. All their words meet the same packing bound for every cut. One may use all graph words at the selected cubic grade alone, or further restrict to the selected original grade. The predecessor gives the class and presentation hypotheses for this simultaneous statement. The chosen original grade may be fixed before the presentation.

## Full Gaussians, with dense cross terms

Let \(G\) be any positive definite real quadratic metric on the two physical tracks with \(\lambda\,{\rm Id}\preceq G\preceq\Lambda\,{\rm Id}\) and \(\kappa=\Lambda/\lambda\) bounded. Write \(g(w)=w^{\mathsf T}Gw\). Suppose the center \(t\) has Euclidean distance at most \(L D\sqrt n\) to some graph word, for fixed \(L\). Translation by that word is a product of coordinate relabelings, so work with \(\|t\|\le L D\sqrt n\). This condition includes zero and every center in any translate \(\Gamma+\operatorname{span}_{\mathbb R}P\) with a uniform \(L\). Indeed \(I^\#=I\) and \(\lambda_1(I)\ge\sqrt{cn}\); Euclidean covering-radius transference gives \(\rho(I)=O_c(\sqrt n)\). Apply \(S\) to obtain the claim on the span. This is an existence argument and needs no closest-point oracle. [Banaszczyk transference as stated in Theorem 1.1 of Aggarwal and Stephens-Davidowitz](https://arxiv.org/pdf/1907.09020#page=2)

Use the full, countably supported coherent Gibbs state, with probabilities
\[
 \Pr(w)=Z_t(\theta)^{-1}\exp(-\theta g(w-t)),\quad w\in\Gamma,\qquad
 \theta=(\Lambda D^2k^2)^{-1}.
\]
For each allowable center and \(G\), at \(k=K\) sufficiently large depending only on \(A,c,L,\kappa\), every coordinate tree has a cut with \(p_{\max}(T)\le\exp(-\Omega(n))\). At \(k=\sqrt{n/\log n}\) it has a cut with \(p_{\max}(T)\le\exp(-\Omega(n\log n))\). Constants can depend on the fixed parameters. These are bounds on the untruncated state, with its own normalization.

For the proof take \(k\ge\max(1,L)\). The images of the \(k^n\) original words above have \(g(w-t)\le\Lambda D^2 n(\sqrt{3/2}\,k+L)^2\). Thus \(Z_t(\theta)\ge k^n\exp(-5n)\). Truncate to a cubic squared radius \(B\) with \(4B\le B_{\rm cap}\). By the disjoint supports and the original fiber bound, the squared operator norm of this truncated amplitude array **with the full normalization** is at most
\[
 M_B=\frac{\exp(5n)}{k^n}
       \left(1+2\sqrt{\frac{2B}{cD^2n}}\right)^{n-s}.
 \tag{1}
\]
For the tail, Poisson summation for the Euclidean image \(G^{1/2}\Gamma\) gives \(Z_t(v)\le Z_0(v)\) and \(Z_0(v/2)/Z_0(2v)\le 2^{2n}\). The first bound follows by taking absolute values of the phase factors in the dual Gaussian; the second follows from the prefactor \(v^{-(2n)/2}\) and monotonicity of the dual sum. Also \(g(w-t)\le2g(w)+2g(t)\) gives \(Z_t(\theta)\ge e^{-2\theta g(t)}Z_0(2\theta)\). When \(\sqrt B\ge\|t\|\) the discarded probability consequently satisfies
\[
 \delta_B\ \le\
 2^{2n}\exp\!\left(2\theta\Lambda\|t\|^2-
             \tfrac12\theta\lambda(\sqrt B-\|t\|)^2\right).
 \tag{2}
\]
The operator norm of the discarded amplitudes is at most their Hilbert–Schmidt norm \(\sqrt{\delta_B}\). The triangle inequality on the two pieces yields
\[
                p_{\max}(T)\ \le\ (\sqrt{M_B}+\sqrt{\delta_B})^2 .
\]

At \(k=K\), set \(\sqrt B=8\sqrt\kappa\,D K\sqrt n\). Equation (2) is \(\exp(-\Omega(n))\), since \(L\le K\) and \((8\sqrt\kappa-1)^2/(2\kappa)\ge49/2\). Equation (1) is bounded by \(e^{O_{c,\kappa}(n)}K^{-s}\). Choose \(K\) large enough for exponential decay using \(s\ge\gamma n\); \(4B\le B_{\rm cap}\) eventually since \(K,\kappa\) are fixed. For \(k=\sqrt{n/\log n}\) set \(B=D^2n^2\). The last term of (2) is then at most \(-\Omega_\kappa(n\log n)\) in the exponent while its positive terms are \(O(n)\). Equation (1) gives \(\log M_B\le-(s/2)\log n+(n/2)\log\log n+O_c(n)\). This proves both claims including arbitrary phases, since only absolute amplitudes entered the estimates.

## A quantitative cold range

Let \(\ell\) be the minimum nonzero \(G\)-length in \(\Gamma\). Suppose the center is within \(r\ell\) in \(G\)-length of a graph word for some fixed \(0\le r<1/2\), including \(t=0\). Translate that word to the origin. If
\[
                \theta(1-2r)\lambda(1-\epsilon)D^2 c
                       \ \ge\ 2\log 5+\xi,\qquad \xi>0 ,
\]
the squared overlap with this one coefficient-product word is \(1-O_\xi(e^{-\xi n})\), for any phases. Indeed \(g(w-t)-g(t)\ge(1-2r)g(w)\) for \(w\ne0\). The shell of \(G\)-lengths in \([j\ell,(j+1)\ell)\) contains at most \((2j+3)^{2n}\) words by packing in the \(2n\)-dimensional physical space. The cubic minimum bound gives \(\ell^2\ge\lambda(1-\epsilon)D^2 c n\). Since \(\log(2j+3)\le j^2\log 5\) for \(j\ge1\), the total nonzero mass relative to the origin is at most \(\sum_{j\ge1}e^{-\xi n j^2}\). Thus at an attainable center and bounded distortion, constant multiples of the inverse scale \(1/(\Lambda D^2)\) already exhibit both an exponential approximate-rank range and a colder rank-one range. The bounds concern approximation in the specified coefficient registers; determining a first word using other arithmetic remains a separate problem.

## Arbitrary centers for the full Gaussian

Both large-rank Gaussian bounds hold for **every real center** in the full two-track space, with \(K\) now chosen only from \(A,c,\kappa\). Project in the \(G\)-inner product, writing \(U=\operatorname{span}_{\mathbb R}P\) and \(\mathcal L=\operatorname{pr}_{U^{\perp_G}}\Gamma\). The kernel on \(\Gamma\) is precisely \(P\) by primitivity. The image is a rank-\(n\) lattice: extend a basis of the primitive kernel to an ordinary basis of \(\Gamma\) and project the remaining \(n\) vectors, which are real-linearly independent. Let \(\rho_G(P)\le C_c\sqrt\Lambda D\sqrt n\) be the longitudinal covering radius from the transference bound above.

The transverse lattice has large minimum. For each \(0\ne y\in\mathcal L\), lift it to \(\Gamma\) and center the longitudinal component modulo \(P\) to \(G\)-length at most \(\rho_G(P)\). This off-line lift has squared cubic length strictly above \(8D^2 n^2\). By orthogonality,
\[
                g(y)>8\lambda D^2n^2-\rho_G(P)^2
                         \ \ge\ 7\lambda D^2n^2
\]
for sufficiently large \(n\) at bounded distortion. Write \(Z^{\mathcal L}_u(v)\) for the transverse Gaussian sum with center \(u\) and parameter \(v\). At either of the two claimed widths \(Z^{\mathcal L}_0(\theta)\le2\) eventually: pack the shells \([j\ell_\perp,(j+1)\ell_\perp)\) in transverse \(G\)-length using at most \((2j+3)^n\) words, where \(\theta\ell_\perp^2/n\to\infty\).

For any full center \(t\), the total probability \(p_y\) on the coset above \(y\in\mathcal L\) is proportional to \(e^{-\theta g(y-t_\perp)} Z^P_{t_y}(\theta)\). The center \(t_y\in U\) is the difference between the longitudinal components of \(t\) and a chosen lift. Modulo \(P\), every \(t_y\) has \(G\)-length at most \(\rho_G(P)\). The longitudinal partition sums therefore have uniform maximum-to-minimum ratio at most \(2^{n/2}\exp(2\theta\rho_G(P)^2)\): the upper bound is \(Z^P_0(\theta)\), and the lower bound is \(e^{-2\theta\rho_G(P)^2}Z^P_0(2\theta)\), as in the earlier Poisson comparison in dimension \(n\).

The following identity controls the number of significant transverse cosets even at a deep hole. For any \(z\) in transverse space,
\[
 \sum_{a\in\mathcal L/2\mathcal L}
   \left(\sum_{y\in a+2\mathcal L}e^{-\theta g(y-z)/2}\right)^2
                  = Z^{\mathcal L}_{z}(\theta)Z^{\mathcal L}_0(\theta).
\]
Indeed pairs with equal parity correspond bijectively to an arbitrary midpoint and half-difference in \(\mathcal L\); the parallelogram identity separates their exponents. Cauchy–Schwarz across the \(2^n\) parities gives \((Z^{\mathcal L}_z(\theta/2))^2\le 2^n Z^{\mathcal L}_z(\theta)Z^{\mathcal L}_0(\theta)\). With the longitudinal partition-ratio bound this proves
\[
       \left(\sum_{y\in\mathcal L}\sqrt{p_y}\right)^2
          \ \le\ 2^{3n/2} e^{2\theta\rho_G(P)^2} Z^{\mathcal L}_0(\theta)
          \ \le\ e^{4n}.
\]
For the last inequality choose \(K\ge C_c\); the growing choice of \(k\) also satisfies \(\theta\rho_G(P)^2\le n\) eventually.

Each normalized coset state, after a translation of its integer coordinates, is exactly a \(P\)-Gaussian with center of Euclidean length at most \(\rho_G(P)/\sqrt\lambda\). It obeys the earlier bounds (1)–(2) on the **same tree cut**: the sparse-difference exclusion holds on \(P\), the lower mass and fiber bounds are unchanged, and the Poisson dimension factor for \(P\) is only \(2^n\) instead of \(2^{2n}\). Use \(L=C_c\sqrt\kappa\) there. For \(k=K\) increase \(K\) so that \(M_B\le e^{-10n}\); the displayed choice \(8\sqrt\kappa D K\sqrt n\) gives \(\delta_B\le e^{-20n}\). Each normalized coset state then has squared operator norm at most \(4e^{-10n}\). For \(k=\sqrt{n/\log n}\) that norm is \(\exp(-\Omega(n\log n))\). Translation back to the actual coordinates acts by local permutations. Summing the amplitude arrays with factors \(\sqrt{p_y}\) and using the operator-norm triangle inequality costs at most \(e^{4n}\) in the squared bound. This proves the two claimed min-entropy exponents on the whole graph for arbitrary centers and phases. The argument controls interference between cosets without requiring any one of them to have constant mass.
