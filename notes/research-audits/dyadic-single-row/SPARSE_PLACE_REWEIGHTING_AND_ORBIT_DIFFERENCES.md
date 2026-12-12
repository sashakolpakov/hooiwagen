# Searching for a minimum by changing the weights at a few embeddings

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), let \(m=n/2\), and let \(L\) be a positive rational marked lattice of fixed ring rank \(r\). Its physical squared length splits as \(q(z)=\sum_{i=1}^m E_i(z)\) over the \(m\) complex-conjugate pairs of places. This convention includes the normalized-trace factor in \(E_i\). Let \(s_1\) be the least squared normalized determinant in the canonical filtration and let \(\mu=\min_{0\ne w\in L}q(w)\). Degree one can be handled directly in fixed dimension.

## A search at the unknown first grade

Choose up to \(k\) places as singleton blocks and put all remaining places in one block, omitting empty blocks. For this partition \(\mathcal P\), write \(\theta_A=|A|/m\) and \(E_A(z)=\sum_{i\in A}E_i(z)\). Define

\[
   \Phi_{\mathcal P}(z)=\prod_{A\in\mathcal P}
          \left(\frac{E_A(z)}{\theta_A}\right)^{\theta_A}.
\]

Fix rational \(0<c<C\), where a complete homogeneous marked ball through \(Cs_1\) is available. For example, one can take \(C=19/10\) in every fixed ring rank, \(C=9/4\) in rank two and \(C=5/2\) in rank one. **If at least one globally shortest word \(w\) has \(\Phi_{\mathcal P}(w)\le c s_1\) for some such partition, an exact shortest word can be recovered in bounded-error expected quantum time \(2^{O_{r,c,C}(\log^2(2n))}\operatorname{poly}(\beta)\) for \(k=O(\log n)\).** The binary input of length \(\beta\) supplies the lattice, metric and mark. The search acquires the places and their weights and does not require the first grade, an approximate minimum or a norm realization. When every minimum satisfies the condition it recovers the entire first shell. [Complete marked balls in fixed rank](PROJECTIVE_BRACKETS_ON_EVERY_COMPONENT.md) · [Larger unary and binary caps](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

For any positive coefficients \(\lambda_A\), multiply the physical metric by \(\lambda_A\) at all places in \(A\). On every marked saturated submodule the squared normalized determinant multiplies by \(\gamma=\prod_A\lambda_A^{\theta_A}\). Indeed each local rank-\(j\) Hermitian determinant gains \(\lambda_A^j\), and the ordinary covolume uses each conjugate pair twice in its squared determinant. For a rational tilt the ordinary first canonical term is invariant under the mark for both metrics. Taking the minimum over marked saturated submodules therefore gives \(s_1'=\gamma s_1\). At a fixed nonzero word, weighted AM–GM gives the exact real optimization

\[
  \min_{\lambda_A>0}\frac{\sum_A \lambda_A E_A(z)}{\prod_A\lambda_A^{\theta_A}}
     =\Phi_{\mathcal P}(z),
      \qquad \lambda_A\ \text{proportional to}\ \theta_A/E_A(z).
\]

All partial energies here are positive for a nonzero rational field vector. The optimization describes both narrow high-energy and narrow low-energy sets of places. It also gives the attainable threshold for this class of positive weights at arbitrarily fine rational accuracy.

### Finite acquisition and bit cost

Compute the first canonical term and a rational bracket \(0<s_-\le s_1\le s_+\le2s_-\) from its determinant. At the homogeneous root take \(B_*=rn\,s_+\). Minkowski's bound on the first canonical term gives \(\mu\le rn\,s_1\le B_*\). More generally take any fixed rational input cap \(B_*>0\) for the following search. Choose a fixed rational \(0<\eta<1/4\) with \(c(1+\eta)^2<C\). For a word through the original cap the unknown values

\[
                a_A=\frac{E_A(z)}{\theta_A B_*}
\]

satisfy \(0<a_A\le m\). For every partition, try independent ceilings \(b_A\) in a geometric grid of ratio \(1+\eta\), from \(b_{\min}=(1+\eta)^{-J}\) through the first grid point at least \(m\). Choose the least nonnegative \(J\) with

\[
       b_{\min}\le
          \min\left(1,\frac{c s_-}{4mB_*}\right)^m .
\]

These bounds are computed by rational arithmetic. One trial rounds every \(a_A\) up, clipping it to \(b_{\min}\) when necessary. The trial weights \(1/b_A\) give total grade at most \(B_*\) to this word. If no block was clipped, then \(B_*\prod_A b_A^{\theta_A}\le(1+\eta)\Phi_{\mathcal P}(z)\). If a block was clipped, its fraction is at least \(1/m\) and every other ceiling is at most \((1+\eta)m\). Hence \(B_*\prod_A b_A^{\theta_A}\le B_*(1+\eta)m b_{\min}^{1/m}\le c s_1/2\). This also covers the case where the minimum in the definition of \(J\) is one.

Realize each trial by a totally positive \(v\in K^+\) whose value on each place of \(A\) lies between \(1/((1+\eta)b_A)\) and \(1/b_A\). To do so, take as the requested embedding values the midpoints of these intervals. Invert the real cosine transform in the basis \(1,\zeta^j+\zeta^{-j}\), \(1\le j<m\), and round its coefficients to rational dyadics. The absolute embedding error is at most \(2m\) times the largest coefficient error. It suffices to make this smaller than half the smallest interval width. The trial values have minimum at least \(1/((1+\eta)m)\), and their logarithmic heights are \(O(J+\log(2m))\) for fixed \(\eta\). The transform and rounding consequently take polynomially many bit operations, including for the smallest retained ceiling. This constructs one rational marked metric \(q'(z)=\sum_i\sigma_i(v) E_i(z)\). [Inverse transform with rational output](LEARNED_SPECTRAL_LEVEL_SETS.md#computing-the-levels-and-lifting-profiles)

The word still has \(q'(z)\le B_*\), and its trial satisfies \(B_*\le Cs_1'\) with the strict margin just proved whenever \(\Phi_{\mathcal P}(z)\le c s_1\). Call the complete-ball solver only on trials that pass \(B_*\le C s_1'\). This is an exact determinant comparison, since \(s_1'=s_1(N_{K^+/\mathbb Q} v)^{1/m}\). Decode in the original lattice, exclude zero for SVP, reprice every word in the original \(q\), and retain the least grade found. Even when the coverage promise fails, every retained word is a verified candidate. Global minimality on an arbitrary input requires coverage or an independent certificate.

Each block has \(O_{\eta,c}(1+m\log(2+m B_*/s_1))\) possible ceilings. The partition and ceiling trials together cost

\[
  \bigl(2+n(1+m\log(2+m B_*/s_1))\bigr)^{O(k+1)}
       2^{O_{r,c,C}(\log^2(2n))}\operatorname{poly}(\beta).
\]

At the homogeneous root \(B_*/s_1\le 2rn\). Amplify the bounded-error subroutines by the logarithm of the number of calls to keep constant total failure probability. For an affine target \(t\in KL\), use \(z=x-t\), handle \(t\in L\) directly, and use an available *affine* cap constant \(C\). Every qualifying point through the specified \(B_*\) is then listed. For instance \(C=1.04\) works in all fixed ranks, and \(C=3/2\) works in rank one. The displayed cost retains its dependence on \(B_*/s_1\) for affine targets. [Affine bounds](PROJECTIVE_BRACKETS_ON_EVERY_COMPONENT.md) · [Unary affine bound](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md)

[Learned spectral level sets](LEARNED_SPECTRAL_LEVEL_SETS.md) searches for actual Hermitian profiles close in RMS to a fitted prediction and then uses a norm-realization step. The search above changes the metric on the original physical lattice, computes the optimal determinant-normalized price for each chosen partition, and decodes physical words directly. For a known limitation, the fractional ideals \(I=A^{-1}\supseteq R\) in the visible split construction have coefficient first shell exactly the signed monomials and \([I:R]^{2/n}=\Theta(n/\log n)\). For *every* positive embedding tilt \((v_i)\), each such winner has tilted grade divided by the tilted \(s_1\) equal to \([I:R]^{2/n}\operatorname{AM}(v_i)/\operatorname{GM}(v_i)\). Even the full set of singleton places therefore requires a growing cap on these examples. Their arithmetic orientation permits a different exact search. [Guard, index and shortest shell](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md#one-visible-factor)

## An all-input limit on concentration at selected places

Let \(z\ne0\) belong to \(L\), put \(Q_z=q(z)\), and let \(T=\sum_{i\notin S}E_i(z)\) for *any* \(k\) places \(S\). For integers \(1\le l\le n\) and \(0<\epsilon<1\), set

\[
 h=\left\lceil\binom nl\big/(1+4l/\epsilon)^{2k}\right\rceil.
\]

Whenever \(h\ge2\), an explicit nonzero integral multiple \(az\) with coefficient \(\ell_1\)-norm \(\|a\|_1\le2l\) obeys

\[
      \mu\ \le\ q(az)\ \le\ \epsilon^2(Q_z-T)
                      +\frac{2lh}{h-1}T.                         \tag{1}
\]

For every \(l\)-element subset \(A\subseteq\{0,\ldots,n-1\}\), choose signs for \(f_A=\sum_{j\in A}\pm\zeta^j\) so the outside energy of \(f_Az\) is at most \(lT\). Independent random signs give exactly this expectation on each support. Every complex number \(\sigma_i f_A\) has absolute value at most \(l\). Partition each of the \(2k\) selected real coordinates into intervals of length at most \(\epsilon/\sqrt2\), using at most \(1+4l/\epsilon\) per coordinate. Some cell contains \(H\ge h\) distinct supports. The average squared difference of their outside vectors over ordered unequal pairs is at most \(2lTH/(H-1)\), by subtracting their mean. Any two in the cell differ by at most \(\epsilon\) in each selected complex value. Take a pair realizing at most the average outside difference and subtract its polynomials. Their distinct power-basis supports give \(a\ne0\), so \(az\ne0\) and (1) follows.

Given \(z\), enumerate all multipliers with \(0<\|a\|_1\le2l\), evaluate their actual grades, and take a shortest. This deterministic search costs \((2n+1)^{2l}\operatorname{poly}(\beta,\operatorname{bits}(z),l)\) and attains (1) without learning \(S\), the signs, or the embedding energies. Whenever its right side is below \(q(z)\), it produces a strict improvement. [Near-first local optima for comparisons by field multiples](NEAR_FIRST_ORBIT_MULTIPLIER_OPTIMA.md)

* For every fixed \(C_0\), a shortest word keeps a positive fraction depending only on \(C_0\) of its grade outside any \(k\le C_0\log n\) places. Set \(\epsilon=1/2\) and take fixed \(l>2C_0\log(1+8l)+1\). Since \(\binom nl\ge(n/l)^l\), eventually \(h\ge2\). If \(k=o(\log n)\), take \(l=1\) and \(\epsilon=\exp(-\sqrt{\log n/(1+k)})\). Then \(h\to\infty\) and (1) gives \(T\ge(1/2-o(1))\mu\). For one place the direct Fejér estimate has a sharper finite-degree error term. [One-place bound and a matching first shell](SHORTEST_ORBIT_HARMONIC_MASS.md)
* Suppose \(q(z)/\mu\le n^A\) and \(k\le n^{1-\delta}\) for fixed \(A,\delta>0\). Take \(\epsilon=(2\sqrt{q(z)/\mu})^{-1}\) and \(l=\lceil C_{A,\delta}(k+1)\rceil\). For large \(n\), \(\log(n/l)\ge(\delta/2)\log n\), while \(\log(1+4l/\epsilon)\le(2+A/2)\log n\). A sufficiently large fixed \(C_{A,\delta}\) gives \(h\ge2\). Equation (1) forces \(T\ge 3\mu/(16l)\). In particular this applies to every nonzero difference of two lattice words whose individual grades are polynomial multiples of \(\mu\). The statements hold simultaneously for all sets \(S\), including sets chosen from the actual words.

The two results give a necessary quantitative condition at growing \(\kappa=\mu/s_1\). For \(1\le k\le C_0\log n\), write \(b=b(C_0)>0\) for the lower bound on \(T/\mu\) for a shortest word. The complement block contributes at least \(b\) to \(\Phi_{\mathcal P}(w)/\mu\) after factoring out the singleton terms, since \(((T/\mu)/\theta)^\theta\ge b\) for \(0<\theta\le1\). If \(k\) singletons achieve \(\Phi_{\mathcal P}(w)\le c s_1\), at least one of them satisfies

\[
          \frac{m E_i(w)}{\mu}\le\left(\frac{c}{b\kappa}\right)^{m/k}.
\]

The finite search above pays for that degree-dependent smallness with a geometric grid of polynomial-bit weights. Concentration on the selected places alone cannot supply the necessary gain as \(\kappa\) grows.
