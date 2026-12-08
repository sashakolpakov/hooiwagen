# MaxCut in primitive labels of a folded centered-square objective

Alexander Kolpakov

Let \(n\ge2\) be any power of two, \(R=\mathbb Z[\zeta_{2n}]\), and \(q_0\) the sum of squared power-basis coefficients. Given an unweighted loopless graph on \(k\ge2\) vertices and \(h\ge1\) edges, the following deterministic construction uses polynomial time in \(n+k+h\). It gives an odd integer \(Q\), a residue \(\xi\) of order \(2n\) at every rational prime dividing \(Q\), an integer scale \(A\), and a list of units \(c_l\bmod Q\). For the actual folded endpoint score put

\[
 E(t)=\sum_l\sum_{j=0}^{n-1}\operatorname{dist}(t c_l\xi^j/Q,\mathbb Z)^2.
\]

With \(W=16(h+1)\), its minimum **over unit labels** satisfies

\[
 \left|A^2\min_{t\in(\mathbb Z/Q)^\times}E(t)
       -\big[Wk+4(h-\operatorname{MaxCut})\big]\right|<1/4.
\]

An optimal unit label also gives a maximum cut. All tracks have coefficient one, with repetitions listed explicitly. The number of tracks grows with the graph. A specified nonzero nonunit has scaled energy below \(1/16\). These quantifiers matter for the fixed-rank first-minimum problem. [Endpoint convention](CYCLIC_CAYLEY_SPECTRAL_GAP.md)

## Cyclic factors and unit steps

Set \(K=2^{16}(n+k+h+2)^6\), \(d_i=K+i\) for \(1\le i\le k\), and \(c'_i=d_i^2\prod_{j\ne i}(j-i)\). Choose \(T\) to be twice the product of all positive absolute differences \(|d_i^n-d_j^n|\), \(i<j\), and all absolute integer resultants

\[
 \left|\operatorname{Res}_Z(1+(d_i Z)^n,\;1+c'_iZ^{k+1})\right|.
\]

The resultants are nonzero because \(|c'_i|<d_i^{k+1}\), so roots of the two polynomials have different absolute values. Put \(A=KT\), \(a_i=Td_i\), \(\pi_i=a_i-\zeta\), \(m_i=a_i^n+1\). The \(m_i\) are pairwise coprime. A common prime would be prime to \(T\) and divide \(d_i^n-d_j^n\), which divides \(T\).

Use the integers

\[
 C=Wk+h,\quad C_0=Wk+4h+2,\quad L=2^{16} C_0^4,\qquad
 b=2^{12} A n L C_0\prod_i m_i .
\]

Write \(\nu=b-\zeta\), \(m_*=b^n+1\), \(\Pi=\nu^2\prod_i\pi_i\) and \(Q=m_*^2\prod_i m_i\). Evaluation at \(a_i\) identifies \(R/\pi_iR\) with \(\mathbb Z/m_i\). There is also \(R/\nu^2 R\simeq\mathbb Z/m_*^2\): lift \(b\) to \(b+c m_*\), where \(1+c n b^{n-1}=0\pmod {m_*}\). The derivative is invertible since \(n\) is dyadic and \(b\) even. Evaluation at this lifted root kills \(\nu^2\); the two indices are \(m_*^2\). Since \(m_*\) is prime to every \(m_i\), CRT yields \(R/\Pi R\simeq\mathbb Z/Q\); denote the image of \(\zeta\) by \(\xi\). Every residue prime is odd and \(\xi^n=-1\) there, giving the asserted order.

For \(t\in R/\Pi R\) let \(z\) be the coefficientwise centered representative of \(t/\Pi\bmod R\), and set \(U_i=\Pi/\pi_i\). Take \(L\) copies of step \(1\), \(W\) copies of each \(1+U_i\), and one copy of \(1+U_i+U_j\) for each edge. This is \(L+C\) tracks. At a factor \(\pi_i\), every foreign \(U_j\) vanishes and \(U_i\equiv c'_i T^{k+1}\pmod {m_i}\), since \(b\equiv0\pmod {m_i}\). If \(1+U_i\) and \(m_i\) shared a prime, evaluating the two resultant polynomials at \(T\) would show that this prime divides the selected resultant, hence \(T\), impossible since \(m_i\equiv1\pmod T\). At \(\nu^2\) the steps all equal one. Thus all steps are units.

For completeness the scalar address in the displayed objective includes a fixed unit. Write \(u=Q/\Pi\in R\) in power-basis coordinates. Its residue modulo \(Q\) has additive order \(Q\), and \(\zeta u\equiv\xi u\pmod {QR}\). Hence \(u_j\equiv u_0\xi^{-j}\pmod Q\) with \(u_0\) a unit. For every ring step \(V\), multiplying its scalar residue by \(u_0\) gives the requested \(c_l\). The lists of distances for powers \(\xi^{-j}\) and \(\xi^j\) agree up to signs and permutation. Equivalently each whole track costs the squared distance of \(Vt/\Pi\) from \(R\) in the coefficient cube. These computations use polynomial-bit polynomial arithmetic, CRT and determinants of integer Sylvester matrices. The prescribed products have polynomial bit length, and the numerical repetition count \(L+C\) is polynomial.

## Decoding at the stated scale

Let \(E_0(t)\) omit the guard and use steps \(U_i,U_i+U_j\), with the same repetitions. The torus distance to \(R\) is 1-Lipschitz, so

\[
 \left|\sqrt{E(t)-L\|z\|^2}-\sqrt{E_0(t)}\right|\le\sqrt C\,\|z\|.
\]

For any contender with \(A^2 E(t)\le C_0\), this implies \(A^2E_0(t)\le A^2 E(t)+1/32\), since \(2C_0\sqrt{C/L}+C C_0/L<1/32\). Conversely every tuple of signed power-basis axes \(\epsilon_i\) has a unit lift with a small guard: solve \(t\equiv\epsilon_i\pmod {\pi_i}\) and \(t\equiv1\pmod \nu\); subtract a multiple of \(\nu\prod_i\pi_i\) to center the coefficients of \(t/(\nu\prod_i\pi_i)\). The resulting label is a unit even modulo \(\nu^2\), with \(\|z\|\le\sqrt n/[2(b-1)]\) since the least singular value of multiplication by \(\nu\) is at least \(b-1\). Thus whenever such a tuple has \(A^2 E_0(t)\le C_0\), it admits \(A^2 E(t)\le A^2 E_0(t)+1/32\), by the same Lipschitz estimate and the displayed choice of \(b\).

In the ordinary coefficient norm, \(\|A\pi_i^{-1}-1\|_{\rm op}\le\varepsilon=(k+2)/K\), by the geometric series for \((1-\zeta/a_i)^{-1}\). Every nearest lift of a vertex reading is \(v_i/\pi_i\) with \(v_i\equiv t\pmod{\pi_i}\). For a unit \(t\) all these numerators are nonzero. If any chosen numerator is not a signed axis then

\[
 A^2E_0(t)\ge W(1-\varepsilon)^2(k+1)>C_0+1/32 .
\]

Consequently every unit contender must select signed axes. Conversely every CRT tuple of axes has those axes as the unique nearest numerators: the lifts have norm below \(1/2\). The sums on each edge also have norm below \(1/2\), so no coefficient wraps. Comparing ordinary squared norms with their scaled values now gives

\[
 \left|A^2E_0(t)-Wk-\sum_{ij\text{ edge}}\|\epsilon_i+\epsilon_j\|^2\right|
 \le (3Wk+12h)\varepsilon<1/16.
\]

All axis tuples therefore have a unit lift below \(C_0\). The least axis score equals \(4(h-\operatorname{MaxCut})\): Ising spins on a single axis attain it, and assigning an independent random sign to each unsigned coordinate axis rounds any axis tuple to Ising spins with the same expected inner product on every edge. Thus no axis tuple beats the Ising optimum. The displayed errors prove the claimed gap. A minimizing unit's axis score is an integer and equals that optimum. Assign the coordinate signs sequentially by conditional expectation to recover a maximum cut deterministically.

Finally \(t=\nu\prod_i\pi_i\) is nonzero modulo \(\Pi\) and vanishes at every vertex factor. Each unguarded base reading is then zero and every actual track costs \(q_0(1/\nu)\le1/(b-1)^2\). Its scaled cost \(A^2(L+C)/(b-1)^2<1/16\) lies below the entire optimal unit band.

## How many tracks preserve the signed-axis score?

Suppose the graph is a matching with \(h\) edges. Any additive packing that preserves the displayed score on **every** tuple of independently signed and rotated axes needs at least \(h\) tracks. The packing coefficients may be chosen after the graph, \(T\) and all the CRT factors are known.

Specifically, take any \(c_i\in R^r\) and any fixed offset \(p\) in the torus \((R\otimes_{\mathbb Z}\mathbb R)^r/R^r\). Set
\[
 \Phi(e)=p+\sum_i c_i e_i/\pi_i \pmod {R^r},\qquad
 P(e)=Wk+\sum_{ij\ {\rm edge}}\|e_i+e_j\|_0^2 .
\]
Give the packed tracks the coefficient norm, or any positive inner product integral on \(R^r\) for which simultaneous multiplication by \(\zeta\) is an isometry. Write \(d(\Phi,0)\) for the distance to the lattice in this norm. Assume
\[
 \big|A^2d(\Phi(e),0)^2-P(e)\big|\le\eta,\qquad \eta\le 1/8,
 \qquad e_i\in\{\pm\zeta^j:0\le j<n\}.                         \tag{1}
\]
An application with an auxiliary contribution can use (1) if the error in the *actual scaled score* is at most \(\eta_0\) and dropping the auxiliary changes that score by at most \(\eta_1\) uniformly on the designated lifts, with \(\eta_0+\eta_1\le1/8\). For instance, a packed auxiliary displacement of norm at most \(\tau/A\) changes the scaled squared distance by at most \(2\sqrt{C_0}\tau+\tau^2\) when the actual scaled distance is at most \(\sqrt{C_0}\). Bounds on the auxiliary before packing require a bound on its packed image.

Every tuple in (1) has a lift \(x(e)\) of norm at most \(\sqrt{C_0}/A\). Nonzero lattice periods have norm at least one, and \(4\sqrt{C_0}<A\). Changing the \(i\)-th axis from \(-\zeta^j\) to \(+\zeta^j\) therefore gives the unique lift of \(2c_i\zeta^j/\pi_i\) of norm at most \(2\sqrt{C_0}/A\). This difference is \(\zeta^j D_i\), independently of the other axes, where
\[
           b_i=\pi_iD_i\in R^r,\qquad \|A D_i\|\le 2\sqrt{C_0}.
\]
For fixed rotation exponents \(j_i\), the lifts on the sign cube consequently have the form \(x_*+\tfrac12\sum_i s_i\zeta^{j_i}D_i\). Taking the mean of the score in (1) times \(s_i s_l\) over independent uniform signs, for distinct \(i,l\), gives
\[
 \left|A^2\langle\zeta^{j_i}D_i,\zeta^{j_l}D_l\rangle
       -4\,\mathbf1_{\{i,l\}\ {\rm edge}}\mathbf1_{j_i=j_l}\right|\le 2\eta .
\]
Indeed the corresponding coefficient of \(P\) is twice the coefficient inner product of the two signed-axis directions on an edge.

Now \(\|\pi_i/A-1\|_{\rm op}\le k/K+1/A\le\varepsilon\). Replacing \(AD_i,AD_l\) by \(b_i,b_l\) changes the pairing by at most \(4C_0(2\varepsilon+\varepsilon^2)\). The constants above give \(2\eta+4C_0(2\varepsilon+\varepsilon^2)<1/2\). For example, with \(S=n+k+h+2\) one has \(C_0\le22S^2\) and \(\varepsilon\le2^{-16}S^{-5}\). The resulting pairing is integral, hence equals the displayed target exactly. Orient each matching edge left to right. The matrix pairing the \(hn\) rotations on the left with the \(hn\) rotations of their matched vertices on the right is \(4I_{hn}\). Its rank is at most the ambient real dimension \(rn\), proving \(r\ge h\).

This conclusion applies to uniform score preservation on the independent signed-axis tuples. A construction preserving only the optimum, or using a varying auxiliary with an essential contribution to the packed score, remains outside (1).

## Finding a nonunit below the prescribed scale

Consider any packing into \(r\) coefficient tracks with a common address \(u/Q\) of additive order \(Q\) modulo \(\mathbb Z^D\), where \(D=rn\). A unit entry suffices for the order assumption. For any vertex factor \(m_i>1\), the labels divisible by \(m_i\) give the lattice
\[
 V_i=\mathbb Z^D+\mathbb Z\,m_i u/Q,\qquad
 [V_i:\mathbb Z^D]=Q/m_i,\qquad \operatorname{covol}(V_i)=m_i/Q .
\]
Compute a basis by integer Hermite normal form after multiplying by \(Q\). Ordinary \(3/4\)-LLL gives a nonzero \(v\in V_i\) with
\[
 \|v\|_2^2\le 2^{(D-1)/2}(m_i/Q)^{2/D}.
\]
Indeed, size reduction and the Lovász inequalities bound the \(j\)-th squared Gram–Schmidt length below by \(2^{1-j}\|v\|^2\) for the first reduced vector \(v\). Multiplying these bounds gives the displayed estimate. If it is strictly below one, \(v\) has a nonzero label modulo \(Q\). This label is divisible by \(m_i\) and is therefore a nonunit. A Bézout row \(b^{\mathsf T}u\equiv1\bmod Q\) returns the label \(b^{\mathsf T}(Qv)\bmod Q\). Centering its coordinates can only improve the score. All these operations take polynomial bit time.

The LLL bound is strictly below \(A^{-2}\) precisely when
\[
                Q/m_i>2^{D(D-1)/4}A^D .
\]
For the parameters above, \(Q/m_i>A^{n(k-1)}\). Thus when \(k>r+1\) it suffices that \(A^{n(k-1-r)}>2^{D(D-1)/4}\). The chosen \(T\) already ensures this: every factor \(|d_j^n-d_l^n|\) for \(j\ne l\) is at least \(K^{n-1}\), giving
\(\log_2 A\ge(n-1)\binom{k}{2}\log_2 K>nr^2/4\).
In particular, whenever a proposed packed unit minimum stays at or above \(A^{-2}\), the unrestricted minimum is strictly smaller. The argument requires the coefficient metric and a homogeneous address map. It uses no approximation of the signed-axis score.
