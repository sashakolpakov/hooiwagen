# Recovering a hidden scalar from its unitary phase and a dyadic square

In a dyadic cyclotomic field \(K=\mathbb Q(\zeta_{2n})\), use \(R=O_K\), \(\pi=1-\zeta_{2n}\), \(v_\pi(2)=n\), and \(q_\alpha(x)=\operatorname{av}_K(\alpha x\bar x)\). Start with the actual unary ideal \(I\) and its totally positive original weight \(\alpha\), obtainable from the rational marked Gram. Test a reference fractional ideal \(M\), a positive reference weight \(\beta\), and a reference algorithm with an explicitly checked complete-ball budget. The chart scalar from the original marked model to this reference is unknown. An archimedean residual between the two metrics is allowed, including a nonunit with arbitrarily large odd numerator and denominator.

## A finite search for all admitted scalars

Let \(A=M/I\) be the fractional ideal quotient. For an integer \(a\ge2\) and \(g=\pi^{v_\pi(A)}\), write \(r=v_\pi(\alpha/(\beta g\bar g))\), and \(d_0=\pi^r\). Given any finite list of local units modulo \(2^{a+1}\), the algorithm obtains all \(s\) satisfying
\[
      (s)=A,\qquad \delta=\frac{\alpha}{\beta s\bar s},\qquad
      \delta/d_0\bmod 2^{a+1}\ \text{in the list},\qquad
      \frac{\operatorname{av}_K(\delta^{-1})}{\operatorname{GM}_K(\delta^{-1})}
                       \le \frac{4^a}{9}.
\]
Here \(\delta/d_0\) is always a unit at two, even for fractional input ideals, because \(s/g\) is such a unit. A list containing only one gives the simple test \(\delta\equiv1\bmod 2^{a+1}\) when \(r=0\). For example, one may enumerate the units in the image modulo this precision of a standard subfield of dyadic degree \(b\) in time \(2^{(a+1)b}\operatorname{poly}(n,a)\) by its integral power basis. The [sparse signed-cycle list](DYADIC_INVERSION_AND_SPARSE_GAUSSIAN_SYMMETRY_OF_A_ROTATION_INVARIANT_RATIO.md#original-word-readout-and-acquired-congruence-menus) gives another input-only choice of trial residues.

Compute the fractional ideal \(C=A/\bar A\). The deterministic [prescribed generator test](https://arxiv.org/abs/1706.07373) applied to \(C\bar C=R\) lists all generators \(\lambda\) with \(\lambda\bar\lambda=1\): after finding one, all others are its \(2n\) signed rotations by Kronecker's theorem. On an admitted scalar one of the trials is \(s/\bar s\). This avoids finding an unrestricted generator of \(A\), whose unit ambiguity could affect the size of an expanded generator.

For each \(\lambda\) and trial unit \(c\), solve
\[
 u^2\equiv\frac{\lambda}{g/\bar g}\,
                  \frac{\alpha}{\beta g\bar g\,d_0c}
                          \pmod {2^{a+1}}
\]
in dyadic units, projecting the solutions to precision \(2^a\). The desired \(u=s/g\) solves this with its actual residual. Apply the triangular finite-unit presentation and Smith procedure of the [dyadic ratio inverse](DYADIC_INVERSION_AND_SPARSE_GAUSSIAN_SYMMETRY_OF_A_ROTATION_INVARIANT_RATIO.md#a-polynomial-bound-at-every-ramified-depth) to squaring. Compute the image of its affine solution group in the smaller quotient before listing any elements. There are at most two images there: if \(v^2=1\bmod 2^{a+1}\), then \((v-1)(v+1)\) is divisible by \(2^{a+1}\), and at most one factor has \(\pi\)-valuation greater than \(n\). Hence \(v=1\) or \(-1\bmod 2^a\).

For every surviving residue \(u_0\), the condition \(s/g=u_0\bmod 2^a\) on \(s\in A\) gives one coset of \(2^aA\). The map \(A/2^aA\to R_2/2^aR_2\) given locally by division by \(g\) is an isomorphism because \(A_2=gR_2\). Ordinary integer normal forms lift the coset, clearing odd denominators there. Use the metric \(\gamma=\beta/\alpha\) on \(A\), and run the [arbitrary-center unary decoder](RECOVERING_AN_INTEGRAL_CORE_AFTER_SMALL_METRIC_CHANGES.md#unary-core-recovery-at-constant-relative-error) with radius one third of the normalized length covolume of \(2^aA\). In the invariant metric the unary lattice is semistable by irreducibility of the root action. For \(sR=A\),
\[
 q_\gamma(s)=\operatorname{av}_K(\delta^{-1}),\qquad
 g_\gamma(A)=(NA)^{2/n}\operatorname{GM}_K(\gamma)
             =\operatorname{GM}_K(\delta^{-1}),
\]
where \(g_\gamma\) is the squared determinant scale. The length cap squared is \(4^a g_\gamma(A)/9\). These formulas prove coverage on every admitted scalar regardless of its written height or phase. Test exact ideal generation and the residual for every returned point. All data, including the logarithmic precision of rational targets and the bit sizes of returned points in the specified ellipsoids, are polynomial in \(n,a\) and the original input bits. Amplifying across finitely many calls gives bounded-error quantum cost \(2^{O(\log^2(2n))}\operatorname{poly}(\mathrm{bits})\) times the size of the residual list, including its generation cost when specified. A finite bank of references charges its whole size and all unsuccessful trials.

After obtaining one \(s\), its actual \(\delta\) is known. If \(z_0\) is any nonzero reference word in \(M\), all original firsts transport into the reference ball through \(q_{\beta\delta}(z_0)/\min_\tau \tau(\delta)\). Any pass of a complete original reference-ball budget at or above this threshold certifies the answer: list that closed ball, divide by \(s\), and select by original energy. A larger certified upper bound is equally valid. There is no need for a reference first to survive the metric change. Each trial uses a checked numerical budget or reports no result from that reference. The source of the phase is a norm-one ideal test; the source of the radial information is a congruence and a measured unary ball. Neither asserts a passing reference or residual on all inputs.

## A bare marked family with growing minimum and only mixed firsts

Use the [complete wide split-window decoder](AFFINE_BALLS_IN_WIDE_SPLIT_PRIME_WINDOWS_AND_EXACT_NEIGHBOR_SEARCH.md). For fixed sufficiently large lower dyadic degree \(l\) and \(0<\nu<1/(l+2)\), put \(e=n/l\). In its canonical coefficient reference \(M\), the least squared grade is \(E=\Theta_l(n^{1/2+\nu})\); all reference firsts have the form \(\zeta^j z\) with \(z\in K_l\). For any prescribed integral design \(1\le T\le C_l\lceil\log_2(2n)\rceil\) with fixed constant, the widened model lists its entire reference ball through \(TE\) in strict quasipolynomial bit time. The design is used when forming the reference, and polynomially many numerical prime and primitive-root trials contain the actual model. Each false trial checks the same size and window guards from that theorem before using its list routine.

Let \(s_0\) be the largest power of two at most \(\lceil\log_2(2n)\rceil\), choose the design \(T=8s_0\), take \(a=\lceil\log_2(4\sqrt{1+16s_0})\rceil\), \(N=2^{a+1}\), and put
\[
 D=Ns_0+1,\qquad \epsilon=(N+1)/D,\qquad \kappa=Ns_0/D,\qquad
 P=(2+\zeta+\zeta^{-1})^2,\qquad \delta_0=\epsilon+\kappa P .
\]
For the physical form use either this residual or its integral multiple \(D\delta_0\), both congruent to one modulo \(2^{a+1}\). The integral version is primitive for large \(n\), since \(M\bar M=R\) and its coefficient at \(\zeta^2\) is \(Ns_0\), coprime with the constant coefficient \(N+1+6Ns_0\). Multiply the weight by \(t^2\) for an arbitrary real global unit \(t\), whose height is charged only in bits. One can also present the marked lattice in any basis. In the acquired fractional ideal chart there is still a scalar from the actual ideal to \(M\) with exactly this residual: compose the chart change with multiplication by \(t\). The finite test does not need the unit, the residual polynomial, or its coefficients. Choose the singleton local list, and use the approximate-ratio test only through the computed scalar and the checked reference cap.

For large \(e>3\), the relative trace to \(K_l\) of \(P\), divided by \(e\), is \(6\). That of \(|1-\zeta|^2P\) is \(4\), by multiplying the Laurent polynomials and taking the constant term. Thus every pure nonzero word has \(\delta_0\)-cost at least \((6\kappa+\epsilon)E\), whereas for any reference first \(y\) the word \((1-\zeta)y\in M\) costs \((4\kappa+2\epsilon)E\). The latter is strictly smaller. Every winner is mixed in this recovered reference chart. All winners have coefficient grade at most \((4\kappa+2\epsilon)E/\epsilon\le(4s_0+2)E\). This ensures a certified search even if the algorithm uses just one reference first multiplied by \(1-\zeta\) as its explicit competitor. Use the actual computed \(\delta\) for the cost comparison. Common scalings cancel.

The inspected precision \(a+1\) is only \(O(\log\log n)\) rational binary digits here. The hidden \(s\) is in the admitted multiplier ball because \(0<\epsilon\le\delta_0\le\epsilon+16\kappa\) and \(1+16\kappa/\epsilon\le1+16s_0<4^a/9\) for large \(n\). Its cost in determinant units nevertheless tends to infinity. Since \(P=|1+\zeta|^4\) and \(|N_{K/\mathbb Q}(1+\zeta)|=2\), one has \(\operatorname{GM}(\delta_0)\ge\kappa\,2^{4/n}\). A proportion \(\gg s_0^{-1/4}\) of the odd embedding angles are within \(s_0^{-1/4}\) of \(\pi\); at them \(P\le s_0^{-1}\) and \(\delta_0\le 3/s_0\). Consequently \(\operatorname{av}(\delta_0^{-1})\operatorname{GM}(\delta_0)\gg s_0^{3/4}\). An origin-ball search at any fixed determinant-normalized radius misses this specific scalar at large \(n\); other gauges have not been excluded. The original normalized minimum is at least \(\epsilon E/\operatorname{GM}(\delta_0)\gg E/s_0\) by the bounded mean of \(\delta_0\), so it remains above the square-root scale. All these ratios are invariant under the hidden principal transport.

More generally, even if the real residual polynomial is not part of the design, the same input-only scalar search and the verified reference budget suffice whenever there is an admitted \(s\) and a tested reference incumbent satisfying that budget. For a uniform implementation on this family list the reference firsts and try each one and its multiple by \(1-\zeta\); this uses only the reference data. The explicit signs and trace gap above prove the concrete coverage. Global canonical norm data and small-index changes were already treated in the wide-window theorem. Here the determinant ideal may vary and the transport uses only a *local* approximation to its Hermitian norm together with the exact unitary phase of its ideal.

The same algorithm works simultaneously on an exponential set of unreported residuals. Take \(Q=256Nns_0+1\), \(m=n/2\), and add
\[
          h_\mathbf e=\frac{N}{Q}\sum_{j=1}^{m-1} e_j(\zeta^j+\zeta^{-j}),
          \qquad e_j\in\{0,1\},
\]
to \(\delta_0\). These \(2^{m-1}\) perturbations have zero mean, belong to \(2^{a+1}R_2\), and have house below \(\epsilon/256\). Thus the new weight lies between \(255/256\) and \(257/256\) times \(\delta_0\) at every place. At sufficiently large \(n\) the strict pure/mixed comparison survives these factors; the original reference grade cap is at most \((257/255)(4s_0+2)E<8s_0E\). The reciprocal mean/GM lower bound survives by the same factors, and the contrast is at most \((257/255)(1+16s_0)<4^a/9\). The single local menu, scalar algorithm and complete reference budget are common to all masks. Multiplication by \(DQ\equiv1\bmod 2^{a+1}\) gives an integral version. No primitiveness claim is required for these additional masks.

Even up to a common positive scaling between two individual forms and a marked isometry, these masks are distinct. A marked self-map of the ideal \(M\) is multiplication by a global unit \(b\), and its norm factor has geometric mean one. If one residual equals \(c b\bar b\) times another, taking geometric means puts \(c\) in \([255/257,257/255]\). Hence \(q_0(b)\le(257/255)^2<2\), so \(b\) is a signed root. The residuals have identical means, forcing \(c=1\); the distinct signed-symmetric power coefficients then recover the mask. This count concerns original metric types. The input algorithm does not enumerate the masks.
