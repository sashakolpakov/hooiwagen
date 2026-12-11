# Finite source phase banks and the exact cofactor wrap test

Analytical note · 11 December 2026

This gives finite source-derived banks of actual carry phases. One bank is deterministic and has inverse-polynomial contrast; the other is randomized and has constant contrast simultaneously on every nonzero seam class. They preserve the nonzero-tag calculation under explicit cap gates. They do not turn nonzero tags into a proper original ideal cut. The last section identifies that additional arithmetic condition exactly.

## 1. Actual ideals, pairing and norms

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta]\), and let \(\mathfrak A\) be a written integral ideal with \(\mathfrak A+\bar{\mathfrak A}=R\). Put
\[
 D=N\mathfrak A>1,\quad Q=D^{1/n},\quad
 V=\mathfrak A^{-1},\quad W=\bar{\mathfrak A}\mathfrak A^{-1}.
\]
Use the normalized coefficient pairing
\(\langle z,w\rangle=n^{-1}\operatorname{Tr}(z\bar w)\).
Then \(W\) is integral selfdual, \(R\cap W=\bar{\mathfrak A}\), and \(R+W=V\). The actual phase group is \(H=V/R\), dual to \(B=R/\bar{\mathfrak A}\).

For \(\gamma\in W\), the phase function is
\[
 f_\gamma(h)=\exp(-2\pi i\langle\gamma,x(h)\rangle),
 \tag{1}
\]
where \(x(h)\) is the coefficientwise centered representative. Its parameter is \(\gamma\bmod R\in H\). Replacing \(\gamma\) by another \(W\)-representative of that parameter changes it by \(\bar{\mathfrak A}=V^*\), so (1) is unchanged.

Every nonzero \(z\in V\) satisfies
\[
 q_0(z)\ge Q^{-2}.
 \tag{2}
\]
Indeed \(z\mathfrak A\) is a nonzero integral ideal, so \(|Nz|D\ge1\), and AM–GM gives (2). This is an unconditional coefficient-metric bound, not a shortest-word computation.

For any probability distribution \(\nu\) on a finite list of phases, define its seam character average by
\[
 \phi_\nu(w)=\mathbb E_{\gamma\sim\nu}
                         e^{2\pi i\langle\gamma,w\rangle},
 \qquad w\in R.
 \tag{3}
\]
It depends only on \(w\bmod\bar{\mathfrak A}\). The conjugate ideal in this statement is essential.

## 2. A deterministic polynomial bank at compact scale

Compute any ordinary integral basis \(\gamma_1,\ldots,\gamma_n\) of the fractional ideal \(W\). Physical shortness is unnecessary. Let
\[
 M=2\lceil Q\rceil\lceil\sqrt n\rceil+1
\]
and form the list, with repetitions retained,
\[
 \Omega_{\rm det}
   =\{r\zeta^j\gamma_i:1\le i\le n,\ 0\le j<n,\ 0\le r<M\}.
 \tag{4}
\]
The required integer ceilings can be obtained by integer root comparisons on \(D\) and \(n\); no algebraic-valued algorithmic input is required.

For every \(w\in R\setminus\bar{\mathfrak A}\),
\[
 1-\operatorname{Re}\phi_{\Omega_{\rm det}}(w)
                           \ge\frac1{2n^2}.
 \tag{5}
\]
To prove it, selfduality gives some \(\gamma_i\) with
\(\langle\gamma_i,w\rangle\notin\mathbb Z\). Thus
\(\gamma_i\bar w\notin R\). Center its ordinary coefficients by subtracting an element of \(R\). The nonzero remainder belongs to \(V\), so (2) implies that one centered coefficient \(\vartheta\) has
\[
                    |\vartheta|\ge\frac1{Q\sqrt n}.
\]
A signed power-basis rotation \(\zeta^j\) reads this coefficient, up to sign, as \(\langle\zeta^j\gamma_i,w\rangle\bmod\mathbb Z\). For that pair \(i,j\),
\[
 \left|\frac1M\sum_{r=0}^{M-1}e^{2\pi i r\vartheta}\right|
 \le\frac1{2M\|\vartheta\|_{\mathbb R/\mathbb Z}}
 \le\frac14.
 \tag{6}
\]
Here the first inequality is the finite geometric-sum formula and
\(\sin(\pi t)\ge2t\) for \(0\le t\le1/2\).
Every other pair \(i,j\) contributes a nonnegative average of \(1-\cos\). Averaging (6) over all \(n^2\) pairs proves the slightly weaker displayed bound (5).

The list has \(n^2M=O(n^{5/2}(Q+1))\) entries. At the compact scale \(Q=n^{O(1)}\), it is polynomial in \(n\). Its entries have polynomial written height: ordinary ideal bases, multiplication by roots and the integer multipliers in (4) have polynomial bit cost. The phases themselves need not have polynomial numerical norm. Formula (1) uses their rational coefficient encodings, and the word-tail theorem is pointwise in the phase parameter.

## 3. A random bank with constant simultaneous contrast

Fix rational \(0<\epsilon,\delta<1/2\). Choose independently \(L\) uniform labels \(b_j\in H\), and compute their actual representatives \(\gamma_j\in W\) by the split ideal construction. It suffices to take the integer
\[
 L=\left\lceil16\epsilon^{-2}
       \left(2+\lceil\log_2D\rceil+
                    \lceil\log_2\delta^{-1}\rceil\right)\right\rceil .
 \tag{7}
\]
With probability at least \(1-\delta\), this one bank satisfies
\[
 |\phi_\Omega(w)|\le\epsilon
          \quad\hbox{for every }w\in R\setminus\bar{\mathfrak A}.
 \tag{8}
\]
For a fixed nonzero character of \(H\), the exact uniform mean is zero. Apply the bounded-variable exponential-moment inequality separately to its real and imaginary parts. The probability that either empirical component exceeds \(\epsilon/2\) is at most \(4\exp(-L\epsilon^2/8)\). A union bound over the at most \(D-1\) nonzero characters proves (8), with room in (7). This union bound is a proof only: the algorithm never enumerates these characters or tests (8).

Smith coordinates give independent uniform labels with polynomial expected bit cost. A finite rejection clock adds an explicitly declared failure probability. Exact uniform sampling or this bounded version does not require integer factorization. The list size is polynomial in \(\log D,\epsilon^{-1},\log\delta^{-1}\), and every phase is computed in polynomial original bit cost.

All retained phases are known after this single randomized preparation. They can then be tried exhaustively or sampled uniformly. A coherent register can index the known list, but no coherent shortest-word state is supplied by this construction.

## 4. Transfer to the nonzero-tag and cap calculation

Let a fixed protected \(x\in V\) have nonzero label \(h_0\), and suppose the usual dual-separation hypothesis \(\lambda_1(\bar{\mathfrak A})>2\sqrt n\) holds. Let \(d\) be the additive order of \(h_0\). For the carry map \(\mathcal D\), define
\[
 U_a(h)=\mathcal D(h+a)-\mathcal D(h)\in B .
\]
For two conditional Fourier outputs \(c_0,c_1\), put \(\Delta=c_1-c_0\). Cyclic Parseval gives
\[
 \Pr_\nu[\lambda(h_0,\Delta)\ne0]
 =\frac1d\sum_{j<d}\mathbb E_{h,h'\in H}
       \left[1-\operatorname{Re}
           \phi_\nu\!\left(U_{jh_0}(h)-U_{jh_0}(h')\right)\right].
 \tag{9}
\]
The argument of \(\phi_\nu\) is an actual class in \(B\), represented by an integer wrap-pattern difference. The fixed-word part of the carry increment cancels. Formula (9) uses the same common phase for the two conditional samples.

Suppose a bank has contrast at least \(\kappa\) on every nonzero class. Comparing (9) with uniform phase orthogonality and the reviewed repeated-grid collision proof yields
\[
 \Pr_\nu[\lambda(h_0,\Delta)\ne0]\ge\kappa\,\frac8{27}.
 \tag{10}
\]
Thus (5) permits \(\kappa=1/(2n^2)\); a bank satisfying (8) permits \(\kappa=1-\epsilon\). This is a simultaneous assertion for every protected label after the bank is acquired. It does not say that one sampled output contains every protected word.

The direct-difference quantile is pointwise in the phase, so it remains valid for either bank. If \(q_0(x)\le n\eta^2=U\), \(\|x\|_1\le n\eta\), and the declared tag-tail failure is \(0<\beta<1\), use
\[
 B_v=(16n^2\eta/\beta)^2,\quad
 \rho=U/B_v,\quad E=2U.
 \tag{11}
\]
Under the actual rational paired gate
\[
                       D^2(4UB_v)^n<1,
 \tag{12}
\]
the complete native-rank-two prefix captures a nonzero tag pair with probability at least \(\kappa(8/27)-\beta\), before the separately charged circuit and recognized-readout errors. With the stated dual-separation gate, (12) also implies \(U<1/4\), so every protected word is its centered representative.

For the randomized bank, \(\epsilon=1/16\) and \(\beta=1/32\) give
\(5/18-1/32>0.24\). Assigning \(1/100\) to the bank-preparation failure and \(1/100\) to each of three other implementation errors still leaves more than \(1/5\). For the deterministic bank, \(\beta=1/(100n^2)\) leaves a positive inverse-polynomial bound; choose the other errors on that scale. In a near-flat compact compiler, increasing its numerical magnitude by a polynomial factor satisfies (12) for these choices. Explicitly the sufficient inequality is
\[
        32n^{5/2}\eta^2/\beta<Q^{-1}.
 \tag{13}
\]
The deterministic bank therefore introduces no circular exponential height requirement.

An exhaustive phase bank is useful for measured per-phase calibration. It does not prove that any phase has a useful proper-output rate. The original metric is retained by the existing exact projection and transport, not by changing the notion of an original first.

## 5. The exact remaining cofactor condition

Fix any nonzero protected \(x\in V\), and let \(c\in R\) be an integral lift of the sampled multiplier. Its actual centered tag is
\[
 v=\operatorname{center}(cx),\qquad w=cx-v\in R,\qquad
 \mathfrak C_x=(x)\mathfrak A\subset R .
 \tag{14}
\]
Suppose the paired prefix really contains this pair, so its line has multiplier \(T=v/x\). Its exact projected ideal
\[
 C=\{z\in V:Tz\in V,\ (T-c)z\in R\}
\]
satisfies the equivalence
\[
                          C=V\quad\Longleftrightarrow\quad
                                  w\in\mathfrak C_x.
 \tag{15}
\]
Indeed \(C=V\) is equivalent to \(T\in R\) and \(T-c\in\mathfrak A\). Since \(T=c-w/x\), this is equivalent simply to \(w/x\in\mathfrak A\); that latter condition already implies \(T\in R\). This proves (15), including nonunit first labels. Changing \(c\) by an element of \(\mathfrak A\) changes \(w\) by an element of \(\mathfrak C_x\), so the condition is intrinsic.

If \(x=x_{\rm original}/F\) and \(\mathfrak A=(F)I^{-1}\), then
\(\mathfrak C_x=(x_{\rm original})I^{-1}\), the actual first cofactor on the original input. In particular a generating first has \(\mathfrak C_x=R\) and cannot yield a proper retained ideal in this paired interface.

The phase-bank contrast concerns classes modulo \(\bar{\mathfrak A}\), while (15) concerns the unknown first cofactor \(\mathfrak C_x\). Even if those ideals are coprime, every class modulo \(\bar{\mathfrak A}\) has a representative in \(\mathfrak C_x\), by the Chinese remainder theorem. Thus the contrast calculation alone cannot be substituted for a bound on the mass of \(w\notin\mathfrak C_x\) within the paired cap. This identifies the additional arithmetic distribution required; it is not a claim that such a distribution cannot be acquired.

## 6. Provenance and scope

The actual law, cyclic-subgroup Parseval calculation and general \(8/27\) bound are from [Fourier carries on a finite abelian ideal quotient](FINITE_ABELIAN_FOURIER_CARRIES_AND_PAIRED_IDEALS.md), SHA-256 201fa85469dd42a2ced560c80b5185f3300da39ac37369a82fe48feeb8a913c6. The weighted quantile is from the root-authored [Weighted paired Fourier quantiles](WEIGHTED_PAIRED_FOURIER_QUANTILES.md), SHA-256 453606f9912f29fe8355c5d076457beea5426a190b288390c1d36525ba30d4bb. Both operative proofs were fully read.

The parent supplied the randomized simultaneous small-bias bank. The deterministic coefficient-norm bank, its multiplier averaging, and the exact cofactor wrap formulation were developed in this note. These are finite phase interfaces, not an all-input proper-descent theorem. No mathematical programs, numerical experiments, tests, builds, repository edits or Git changes were used.
