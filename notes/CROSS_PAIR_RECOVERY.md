# Recovering a primal and dual vector from their field product

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), with \(n\) a power of two. Write \(\langle\cdot\rangle\) for the average over all embeddings, including both complex conjugates. For a fractional ideal \(I\) and totally positive weight \(\alpha\), the squared energies of a primal vector and an integral covector are
\[
 q(x)=\langle\alpha x\bar x\rangle,\quad x\in I,\qquad
 q^*(v)=\langle\alpha^{-1}v\bar v\rangle,\quad v\in\bar I^{-1}.
\]
These covector coordinates use the self-dual normalized coefficient trace. The physical dual vector for \(v\) is \(\alpha^{-1}v\). The product \(w=x\bar v\) belongs to \(R\). Put \(A(w)=n^{-1}\sum_\sigma |\sigma w|\).

**Search with a specified product.** Fix a rational \(0<d<e/4\). Given \(w\ne0\) and positive rational squared radii \(B,C\) with
\[
                         0\le BC-A(w)^2\le d,                                 \tag{1}
\]
one can list all pairs with \(q(x)\le B,\ q^*(v)\le C,\ x\bar v=w\). There are \(O_d(\log(n+2))\) candidate slopes. The number of ideal allocations per slope is at most
\[
 H(w)=\prod_{\{\mathfrak p,\bar{\mathfrak p}\},\ \mathfrak p\ne\bar{\mathfrak p}}
       \big(1+v_{\mathfrak p}(\gcd((w),(\bar w)))\big),                      \tag{2}
\]
taking one prime per conjugate pair. Total bounded-error quantum time is \((1+H(w))\operatorname{QP}_d(S)\), where \(S\) is the expanded input bit length. A trivial ideal gcd gives one generator test per surviving slope, even for a product of large norm.

## Finding the slopes

Set \(E=BC\), \(a=\sqrt{C/B}\), and let the embedding phases of \(\theta\) be \(\overline{\sigma w}/|\sigma w|\). They respect complex conjugation. On \(I\oplus\bar I^{-1}\) use the invariant quadratic form
\[
 Q_t(x,v)=a q(x)+a^{-1}q^*(v)-2t\,\mathrm{Re}\langle\theta x\bar v\rangle,\qquad 0\le t<1 .
\]
The local Hermitian determinant is \(1-t^2\) at each embedding. The two coefficient covolumes multiply to one. Thus \(g_t=(\det G_t)^{1/(2n)}=\sqrt{1-t^2}\). For a desired pair,
\[
             Q_t(x,v)/g_t\le 2(\sqrt E-tA(w))/\sqrt{1-t^2}.                   \tag{3}
\]
Its right-hand side has infimum \(2\sqrt{E-A(w)^2}\), attained at \(t=A(w)/\sqrt E\) if \(A(w)<\sqrt E\).

Choose a constant \(h>0\) and rational \(c<\sqrt e\) such that \(2\sqrt{d+h}<c\). Use \(t=A(w)/\sqrt{E+h}\). Replacing \(\sqrt E\) in the numerator of (3) by \(\sqrt{E+h}\) bounds (3) by \(2\sqrt{E+h-A(w)^2}\), including at equality in (1). Moreover \(1-t^2\ge h/(E+h)\). A rational invariant form \(Q'\) with \((1-\epsilon)Q_t\le Q'\le(1+\epsilon)Q_t\) therefore puts every desired pair below \(c\,g(Q')\) for a sufficiently small fixed \(\epsilon>0\).

Such an approximation needs polynomial bit precision. The embeddings of \(w\) have a common upper bound of polynomial bit length, and its nonzero norm is an integer, giving a reciprocal lower bound of polynomial bit length. Clearing the denominator of \(\alpha\) gives analogous bounds. The least local eigenvalue is at least \((1-t^2)/(a\alpha_\sigma+(a\alpha_\sigma)^{-1})\). Compute each local matrix to a fraction of this bound, apply the inverse embedding transform, round power-basis coefficients, and enforce Hermitian symmetry by adjoint averaging. Evaluating the rounded coefficients contributes at most \(n\) times their individual errors. This gives the required relative bounds and \(g(Q')\ge(1-\epsilon)g_t\). [Coefficient metric construction](COEFFICIENT_REDUCTION.md)

Apply the binary-form construction over \(K\) to the rational rank-two module. Its first cut uses the total determinant to find a nonzero homogeneous form of degree \(O_c(\log(n+2))\) vanishing on all points up to \(c\,g(Q')\). The form's norm test can be raised to an integer power to compare rational quantities exactly. Factor it over \(K\) and keep the rational lines with both coordinates nonzero. Each has the form \(v=\lambda x\). The next step uses the original ideals; it needs no determinant bound on a line in the metric \(Q'\). [Binary-form determinant, norm test and complexity](BINARY_FORM_DESCENT.md)

## Recovering a pair on one line

Compute
\[
        J=I\cap\lambda^{-1}\bar I^{-1},\qquad
        u=w/\bar\lambda,\qquad D=(u)(J\bar J)^{-1}.
\]
A desired \(x\) belongs to \(J\) and has \(x\bar x=u\). Discard the line unless \(u\) is totally positive real and \(D\) is an integral ideal dividing \(\gcd((w),(\bar w))\).

For a desired pair let \(A=(x)I^{-1}\) and \(A'=(\bar v)I\), so \(AA'=(w)\). Write their prime valuations as \(a_{\mathfrak p},b_{\mathfrak p}\) with sum \(s_{\mathfrak p}\). Taking the larger prime valuation in the intersection defining \(J\) gives
\[
 v_{\mathfrak p}((x)J^{-1})=\min(a_{\mathfrak p},b_{\bar{\mathfrak p}}).
\]
Adding the conjugate equality proves the screening test:
\[
 v_{\mathfrak p}(D)
  =\min(a_{\mathfrak p},b_{\bar{\mathfrak p}})
    +\min(a_{\bar{\mathfrak p}},b_{\mathfrak p})
  \le\min(s_{\mathfrak p},s_{\bar{\mathfrak p}}).
\]

Factor \(D\) by quantum integer factoring and prime-ideal arithmetic. Enumerate integral \(T\) with \(T\bar T=D\). At a prime fixed by conjugation the valuation must be even and fixes the exponent in \(T\). At each conjugate pair distribute the common valuation between its two primes. This gives (2). Each \(JT\) satisfies \((JT)\overline{(JT)}=uR\). The norm-prescribed generator algorithm decides whether \(JT\) has a generator \(x\) with \(x\bar x=u\) and returns one if so. All other such generators differ by a root of unity, since their ratio is a unit with absolute value one at all embeddings. Try the \(2n\) roots and check the pair \((x,\lambda x)\) exactly. The argument includes nonprincipal input ideals and uses no real unit index bound. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

## Paying for the product and the energy scales

The following input-only bound applies when a shortest \(x\) has some nonzero integral covector \(v\) satisfying
\[
     P=q(x)q^*(v)\le K_0,\qquad
     P-A(x\bar v)^2\le d_0<e/4,\qquad H(x\bar v)\le H_0 .                    \tag{4}
\]
Here \(K_0,H_0\ge1\) are resource caps and \(d_0\) is fixed. The covector need not minimize dual energy. Under (4), exact SVP has total bounded-error time
\[
 (1+H_0)(4n+1)^{O(K_0\log(n+2))}\operatorname{QP}_{d_0}(S)
               \operatorname{poly}(K_0).                                      \tag{5}
\]
This is quasipolynomial for \(K_0,\log H_0\) polylogarithmic in the input length. Coverage in (4) is a hypothesis about an actual global minimum.

Cauchy–Schwarz gives \(A(w)\le\sqrt{K_0}\). The inverse negacyclic Fourier transform expresses each integral coefficient \(w_j\) as the real part of the average of \(\sigma(w)\sigma(\zeta)^{-j}\). Put \(L=2\lceil\sqrt{K_0}\rceil\). Separate real and imaginary parts of \(\sigma(w)\), assigning their magnitudes divided by \(nL\) to the corresponding signed vectors
\[
    L(\mathrm{Re}\,\sigma(\zeta)^{-j})_{j<n},\qquad
    L(\mathrm{Re}\,(i\sigma(\zeta)^{-j}))_{j<n}.
\]
Their total probability is at most \(\sqrt2 A(w)/L\le1\); put the remainder on zero. The mean is the coefficient vector of \(w\). Hoeffding's inequality and a union bound give a sequence of \(O(K_0\log(n+2))\) atoms whose average has error less than \(1/4\) in every coordinate. Enumerate all sequences, approximate each average within \(1/8\) per coordinate, and round. This generates every desired integral word without access to the unknown sampling probabilities. Skip zero and words whose computable count (2) exceeds \(H_0\).

Each nonzero energy has a lower bound of polynomial bit length from the determinant and trace of the corresponding rational Gram in integer coordinates. The product cap gives an upper bound on each energy using the lower bound on the other. Sweep both intervals in rational multiplicative steps \(1+\eta\), with \(\eta\) a sufficiently small fixed multiple of \(1/(1+K_0)\). Some upper bounds \(B,C\) cover the true energies with \(BC-P\le(2\eta+\eta^2)K_0\). The multiple is chosen so \(d_0+(2\eta+\eta^2)K_0\) stays a fixed distance below \(e/4\). The total number of grid pairs is polynomial in \(K_0,S\).

Choose two nested constant tolerances inside this last gap and compute \(A(w)^2\) with certified constant additive error below both. Retain trials whose interval for \(BC-A(w)^2\) intersects the required range. A retained trial can have a slightly negative true lower endpoint; choose the regularization \(h\) above larger than this error, preserving positive definiteness and the fixed upper slack. If the screen guarantees \(E-A(w)^2\ge-\epsilon_A\), the eigenvalue estimate uses \(1-t^2\ge(h-\epsilon_A)/(E+h)>0\). This avoids equality tests on sums of radicals. Split one error budget across the entire computation. On the promise (4), at least one trial recovers a global minimum, so minimizing original energy over the verified outputs proves (5).

## Reweighting embeddings before the line search

The word search can also be charged independently of the original energy product. Write \(G_w=|Nw|^{1/n}\). For \(0\le s\le1\) multiply the entire local Hermitian matrix at each embedding by
\[
 \rho_\sigma=(G_w/|\sigma w|)^s,\qquad
 A_\rho=\langle\rho |w|\rangle,\qquad
 P_\rho=\langle\rho\alpha |x|^2\rangle
         \langle\rho\alpha^{-1}|v|^2\rangle .
\]
The geometric mean of the weights is one, so the squared normalized determinant remains \(\sqrt{1-t^2}\). Equation (3) holds with weighted energies and \(A_\rho\). The ideals and the slope calculation use the same covector coordinates as before. AM–GM and concavity of the power \(1-s\) give \(G_w\le A_\rho=G_w^s\langle |w|^{1-s}\rangle\le A(w)\). At \(s=1\) put \(r_\sigma=\alpha_\sigma|\sigma x|^2/|\sigma w|\). The infimum with exact weighted energy caps is \(2G_w\sqrt{\langle r\rangle\langle1/r\rangle-1}\).

Suppose some shortest \(x\) and nonzero integral covector \(v\) have \(A(w)\le L_0\), \(H(w)\le H_0\), and \(P_\rho-A_\rho^2\le d_0<e/4\) at some \(s\in[0,1]\), with fixed \(d_0\). Bound (5) holds with \(K_0\) replaced by \(O(1+L_0^2)\). Enumerate words by the original \(A(w)\) bound. Discard words certified to have \(A(w)>L_0+1\), using an interval of width at most one so every retained word has \(A(w)\le L_0+2\). For each word, the maximum \(M=\max_\sigma|\log(G_w/|\sigma w|)|\) is bounded by a polynomial in its bit length, from the coefficient and norm bounds above. For integer coefficients \(w_j\), the computable mesh bound \(\bar M=n\lceil\log_2(1+\sum_j|w_j|)\rceil\) dominates \(M\): with \(C_w=\sum_j|w_j|\), every embedding magnitude is in \([C_w^{-(n-1)},C_w]\). Use \(\bar M\) in the mesh size. A change in \(s\) of at most \(\delta/(1+M)\) changes each weight by a factor in \([e^{-\delta},e^\delta]\). At the desired pair \(P_\rho\le L_0^2+d_0\), so the change in \(P_\rho-A_\rho^2\) is at most \((e^{2\delta}-1)(2L_0^2+d_0)\). Choose \(\delta\) a sufficiently small fixed multiple of \(1/(1+L_0^2)\). A polynomial-size mesh preserves fixed slack for the energy grid and rational approximation. Lower bounds for the weighted energies follow from the original Gram bounds and \(\min\rho_\sigma\ge e^{-M}\). Final minimization uses the original primal energy. This extension allows a large original energy product. Coverage still requires the small word, the valuation cap and the weighted variance bound.

## A native prime with an additional split factor

In degree \(64\), take \(p=67073\), \(\omega=1266\) of order \(128\) modulo \(p\), and \(I=(p,\zeta-\omega)\) with coefficient length. Its entire shortest shell is the scalar orbit of
\[
       f=-1-\zeta^{18}-\zeta^{41}+\zeta^{44},\qquad q(f)=4 .
\]
All 128 elements have absolute norm \(2\cdot67073\cdot48779777\). The additional odd prime occurs at exactly one root, \(27635174\), modulo \(48779777\). Searching principal ideals supported over \(2,p\) therefore misses every minimum.

The replay enumerates all signed supports of size at most four up to rotation, tests the double monomials separately, and checks the norms by integer determinants. Centering every nontrivial coset of \(I^*/\mathbb Z^{64}\) gives least nonintegral squared norm \(249571/67073>1\). Hence the dual minimum is one and its minimizers are the signed coordinate units.

For \((x,v)=(f,1)\), a rational polynomial lower bound for the square root at all embeddings gives \(25 A(f)^2>84\). The infimum in (3) is therefore less than \(8/5\). On the slope \(1/f\), each odd prime divisor of \((f)\) occupies one root distinct from its conjugate. Taking the intersection \(I\cap f\bar I^{-1}\) gives \(J=(f)\). Thus \(D=R\) and the additional split prime creates no allocation in recovery. The product with any shortest covector here is already \(f\) up to a scalar root. The fixture checks the new metric and the recovery calculation on a true minimum. It supplies no faster way to discover this product on the growing native family.
[Exact replay](../code/experiments/native_cofactor.py) · [Lean scalar inequalities](../formalization/CrossPairRecovery.lean)
