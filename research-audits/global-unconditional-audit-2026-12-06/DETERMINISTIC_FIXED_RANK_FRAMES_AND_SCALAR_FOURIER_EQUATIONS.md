# Deterministic free frames and scalar Fourier equations at fixed native rank

Alexander Kolpakov — Advent 2026

Analytical derivation, 11 December 2026.

The arbitrary-phase construction extends to every fixed native rank without acquiring a cyclic quotient, a true short integer basis, or a conjugate-coprime cofactor. A deterministically rounded free frame gives a finite abelian quotient. One scalar Fourier equation is then acquired with fixed-word retention, and a polynomial half-integral phase bank makes its actual scalar tag nonzero with constant probability. The resulting original section can still equal the entire source.

## 1. The acquired first-bearing prefix

Let \(L\) have ordinary dimension \(N_0=rn\), with fixed native rank \(r\), a positive rational Gram and the isometric dyadic cyclotomic mark. Work in \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta]\), \(n\ge4\).

Use the developed Chapters 31 and 35 contracts, exactly as in Chapter 39, Section 2. First acquire \(y\ne0\) with
\[
 \|y\|\le2000N_0 s_{\min}(L).
\]
Take the primitive canonical prefix \(M=L_{\le\|y\|}\). It contains every original first, has native rank \(1\le k\le r\), and has ordinary dimension \(N=kn\). If
\[
 s=\operatorname{covol}(M)^{1/N},
\]
then \(s_{\max}(M)\le2000N_0s\). A second developed independent-vector call supplies \(N\) ordinary independent words \(b_j\in M\) satisfying
\[
                          \|b_j\|\le C_0s,\qquad C_0=(2000N_0)^2.
 \tag{1}
\]
Each returned word and independence assertion is exact. Recognized failure is charged in the final error allowance. No conversion of this list to a short basis is needed.

Because \(M\) contains all original firsts, \(\mu(M)=\mu(L)\). The ordinary Minkowski bound gives
\[
                              \mu(L)\le Ns^2.
 \tag{2}
\]
The mark identifies \(M\otimes\mathbb Q\) with \(K^k\) by rational linear algebra. Its metric is a positive Hermitian form \(\mathcal H\): reconstruct the coefficients of each field-valued pairing from its traces against the \(n\) powers of \(\zeta\). The normalized trace matrix of the power basis is a signed permutation, and mark invariance gives the Hermitian symmetry. These coordinate operations have polynomial written height.

## 2. Deterministic rounding of an approximate isometry

Fix rational \(0<\varepsilon\le1/4\) with polynomial numerical inverse. At each complex embedding \(\sigma\), choose a matrix \(B_\sigma\) with
\[
                         B_\sigma^*\mathcal H_\sigma B_\sigma=I_k,
\]
using a positive square root or a Cholesky inverse; use conjugate matrices at conjugate embeddings. Its columns specify \(k\) vectors in the real extension of \(M\). Multiply each by \(Ds\), where \(D\) is a polynomial integer scale chosen below.

Express each target column in the real basis \(b_1,\ldots,b_N\). Approximate every coefficient to absolute error at most \(1/4\), then round to an integer. Let the resulting words be \(F_1,\ldots,F_k\in M\), defining the \(K\)-linear map
\[
                              F:K^k\longrightarrow M\otimes\mathbb Q.
\]
Every coefficient error is at most \(3/4\). Hence each column error has physical norm at most \(3NC_0s/4\). At a fixed embedding, its Hermitian norm is at most \(\sqrt n\) times that quantity. Combining the \(k\) columns gives the operator error
\[
 \left\|\mathcal H_\sigma^{1/2}
             (F_\sigma-DsB_\sigma)\right\|_{\rm op}
       \le \frac34N^{3/2}C_0s
       \le C_0N_0^2s.
 \tag{3}
\]
Thus, for example \(D\ge2C_0N_0^2/\varepsilon\) suffices for
\[
 (1-\varepsilon)Ds\|z\|_0
              \le\|Fz\|_L\le(1+\varepsilon)Ds\|z\|_0
                   \qquad(z\in K^k\otimes_{\mathbb Q}\mathbb R).
 \tag{4}
\]
In particular \(F\) is invertible and \(FR^k\subset M\).

All these are finite-precision computations with rational output. The independent basis matrix has nonzero rational determinant and polynomial source height, so its inverse has at most exponential size in a polynomial of the original bit length. The same lower-bound argument controls the positive Gram eigenvalues. Certified embedding and fixed-size matrix calculations therefore approximate the target coefficients with polynomially many bits. No exact tie decision, field compositum, or exact field square root is required. The resulting \(F\) has polynomial written height.

Define the actual overmodule and its index
\[
 V=F^{-1}M\supset R^k,\qquad
 D_A=[M:FR^k]=[V:R^k],\qquad Q=D_A^{1/N}.
 \tag{5}
\]
Taking determinants in (4) gives
\[
                            (1-\varepsilon)D\le Q\le(1+\varepsilon)D.
 \tag{6}
\]
Every original first has inverse image \(x\in V\) with
\[
                    q_0(x)\le U=\frac{N}{(1-\varepsilon)^2D^2}.
 \tag{7}
\]
Choose \(D\) so that \(U<1/4\). Then these words are centered and represent nonzero labels modulo \(R^k\). The exact original objective remains \(q_L(Fx)\); neither ordering by \(q_0\) nor any claim about its ties is substituted.

The index has \(O_r(n\log n)\) bits. Neither its parity, cyclicity, prime factors, nor local unit structure is prescribed.

## 3. A scalar equation from an arbitrary rational phase

The retention parameter \(0<\beta<1\) is rational. Statements that the numerical frame scale is polynomial in \(n\), and that the index has \(O_r(n\log n)\) bits, use a fixed \(\beta\) or a polynomial numerical bound on \(\beta^{-1}\). An arbitrary smaller binary-written \(\beta\) instead adds \(O_r(n\log(1/\beta))\) to the index bit bound and polynomial dependence on \(\log(1/\beta)\) to the written-height cost; the exact gate and retention statements remain unchanged.

Use the standard normalized Hermitian pairing on \(K^k\), and put
\[
             H=V/R^k,\qquad H^\vee=R^k/V^* .
\]
Both have order \(D_A\). All quotient and character coordinates are acquired by integer normal forms from the actual bases.

For any written \(\gamma\in K^k\), prepare the uniform centered phase
\[
 |f_\gamma\rangle=D_A^{-1/2}\sum_{h\in H}
        e(-\langle\gamma,z(h)\rangle)|h\rangle .
 \tag{8}
\]
A plus-sign Fourier sample has an integral lift \(d=(d_i)\in R^k\). Put
\[
                    a_i=\overline{d_i-\gamma_i},\qquad
                    y=\left[\sum_{i=1}^k a_i x_i\right]_R.
 \tag{9}
\]
Changing the character lift by \(w\in V^*\) changes \(\sum_i a_ix_i\) by \(\sum_i\bar w_ix_i\in R\). To see the field-valued integrality, apply the scalar dual condition to every rotation \(\zeta^j x\); all power-basis coefficients of that field pairing are then integers. Thus the tag and its actual shear lattice are independent of the chosen integral character lift.

For a protected fixed \(x\), the total coefficient wrap probability is at most
\[
                          \|x\|_1\le\sqrt{NU}.
\]
The same translation identity and geometric-sum averaging as in the arbitrary-phase unary theorem give, for each of the \(n\) root rotations,
\[
 \Pr\!\left(\operatorname{dist}
       (\langle\zeta^j x,d-\gamma\rangle,\mathbb Z)>\tau\right)
                         \le4\|x\|_1/\tau .
\]
There are \(n\) coefficients of the scalar tag, not \(N\) output coordinates. Integrating their truncated squares gives
\[
                         \Pr(q_0(y)>B)\le\frac{8n\sqrt{NU}}{\sqrt B}.
 \tag{10}
\]
Consequently
\[
                  B_1=\frac{64k n^3U}{\beta^2}
 \tag{11}
\]
gives failure at most \(\beta\), pointwise in \(\gamma\).

Form the full native-rank-\((k+1)\) shear module
\[
 \Gamma_a=\{(u,v):u\in V,\ v-a\cdot u\in R\},
 \qquad q_\rho(u,v)=q_0(u)+\rho q_0(v).
 \tag{12}
\]
Its exact scalar projection is \(R+a\cdot V\). It need not coincide with any component of \(V\). The shear from \(V\oplus R\) has determinant one, so
\[
 \operatorname{covol}(\Gamma_a)=D_A^{-1},\qquad
 g(\Gamma_a)=\rho^{1/(k+1)}Q^{-2k/(k+1)}.
 \tag{13}
\]
Here \(g\) is squared normalized determinant.

Take \(\rho=U/B\) and cutoff \(E=2U\). A proper native prefix of rank at most \(k\) is obtained under precisely
\[
 2^{k+1}U^kB<Q^{-2k},
 \quad\text{equivalently}\quad
 D_A^2(2^{k+1}U^kB)^n<1.
 \tag{14}
\]
The latter is a rational exact test. For (11), the prefix captures the actual pair (9) with probability at least \(1-\beta\), before the separately charged implementation errors.

This gate is feasible at polynomial scale for fixed \(k\). For \(B=c k n^3U/\beta^2\), \(c=64\) or \(256\), a sufficient choice in addition to (3) is
\[
 D^2>
 \frac{2^{k+1}c k n^3N^{k+1}(1+\varepsilon)^{2k}}
      {\beta^2(1-\varepsilon)^{2(k+1)}}.
 \tag{15}
\]
No numerical index or quotient is enumerated to impose this scale.

## 4. Exact original readout, including vertical prefixes

Let \(W\subset K^{k+1}\) be the \(K\)-span of the computed prefix, and let \(P\subset K^k\) be its first-coordinate projection. Always
\[
                             C=\operatorname{pr}_1(W\cap\Gamma_a)
 \tag{16}
\]
is an actual acquired \(R\)-submodule of \(V\), and \(FC\subset L\) has the exact original metric. The intersection and projection are HNF operations on written modules.

If \(W\) contains a nonzero vertical vector, it contains the full vertical \(K\)-line. Then
\[
                            C=V\cap P,\qquad \dim_K P\le k-1.
 \tag{17}
\]
Indeed any lift of \(u\in P\) can have its last coordinate changed arbitrarily inside \(W\), so it can be changed to \(a\cdot u\). Thus a captured vertical prefix yields genuine original rank reduction.

If \(W\) is nonvertical, it is the graph of a \(K\)-linear form \(T:P\to K\), and
\[
                      C=\{u\in V\cap P:(T-a)\cdot u\in R\}.
 \tag{18}
\]
When \(P\ne K^k\), this again gives original rank reduction on the capture event. When \(P=K^k\), the exact remaining operation is a full-rank congruence cut. It can equal \(V\). Constant capture or nonzero tag probability alone supplies no lower bound for a proper congruence or a rank reduction.

## 5. A deterministic bank giving nonzero scalar tags

Use \(N=kn\) coefficient positions. Choose a power of two \(S\ge16N\), \(S<32N\), and write the list
\[
 \epsilon_j(s,t)=\operatorname{Tr}_{\mathbb F_S/\mathbb F_2}(st^j),
       \quad 0\le j<N,\quad (s,t)\in\mathbb F_S^2.
 \tag{19}
\]
Interpret these \(N\) bits as the coefficients of \(\gamma_\epsilon\in\frac12R^k\), and retain all \(S^2=O_r(n^2)\) list entries with multiplicity. For every nonzero parity pattern \(w\), the exact average is
\[
 \mathbb E_{s,t}(-1)^{\epsilon(s,t)\cdot w}
       =\frac{\#\{t:\sum_jw_jt^j=0\}}S<\frac1{16}.
 \tag{20}
\]
It is nonnegative. The field and the list can be constructed deterministically in polynomial time by searching degree-\(\log_2S\) binary irreducibles and using polynomial gcd tests.

For each translation label \(b\in H\), the literal centered carry
\[
                       r_b(h)=z(h+b)-z(h)-z(b)\in R^k
\]
has each coefficient either zero or one fixed signed unit. Two such carries differ in \(\{-1,0,1\}^N\), so (20) distinguishes every unequal pair.

Take two Fourier samples independently conditional on the same bank phase. For fixed protected \(x\), cyclic Parseval on its nonzero label gives the collision calculation from the unary bank. Some coefficient has order \(m\ge3\): order two would have magnitude \(1/2\), contradicting \(U<1/4\). The mean probability that this coordinate's two carries differ is
\[
                   \frac1m\sum_{a=0}^{m-1}2\frac am(1-\frac am)
                         =\frac{m^2-1}{3m^2}\ge\frac8{27}.
\]
This identity holds also for even \(m\), since complementary residues give the same product. Applying the multiplicative contrast \(15/16\) from (20) proves
\[
 \Pr\bigl(\langle x,d_1-d_0\rangle\ne0\bmod\mathbb Z\bigr)\ge5/18.
 \tag{21}
\]

Write \(c_i=\overline{(d_1-d_0)_i}\in R\), and use the scalar tag
\[
                              y=[c\cdot x]_R.
\]
The event (21) implies \(y\ne0\). The direct difference characteristic has twice the one-output error, so the capped-square bound gives
\[
                    B_2=256k n^3U/\beta^2,\qquad
                    \Pr(q_0(y)>B_2)\le\beta .
 \tag{22}
\]
Use the actual shear (12) with \(a=c\), not an assumed ambient \(V^2\). Under (14) the proper tag prefix captures a nonzero actual pair with probability at least \(5/18-\beta\). For \(\beta=1/32\) and total preparation, finite-circuit and recognized-algorithm failure at most \(1/25\), this remains strictly greater than \(1/5\).

## 6. Costs and precise conclusion

At fixed original native rank \(r\), and fixed or polynomial-inverse \(\beta\), choose \(D=N_0^{O_r(1)}\) with a fixed prefactor large enough for (3), (7), and (15). All exact ideal/module arithmetic, interpolation of the physical targets, index calculation, phase-bank formation, character lifts and original readout have height and classical cost polynomial in the original input length and the written lengths of any supplied phase and accuracy parameters. A true ordinary basis from the original presentation or the canonical certificate is used for HNF; only its shortness is unnecessary.

The finite Fourier sampling uses polynomial-bit circuits on the Smith factors of \(H\). Quantum canonical and independent-vector calls have their developed bounded cost
\[
                       2^{O_r(\log^2(2n))}
                         \operatorname{poly}\!\left(B_{\rm in},\operatorname{bits}(\gamma),\operatorname{bits}(\beta),\operatorname{bits}(\varepsilon),\log(1/\delta)\right).
\]
Here the rational-parameter lengths in particular charge \(\log(1/\beta)\) and \(\log(1/\varepsilon)\). For the half-integral bank with the stated fixed retention allowance and source-computed polynomial-height parameters, these extra lengths are already polynomially bounded by the original input length. Their ranks are bounded in terms of \(r\), and all unsuccessful trials are charged. No integer factorization, cyclic cofactor, local-unit test, odd quotient or randomized frame pencil is used.

The single-output version retains each fixed original first with tunable probability \(1-\beta\). The bank version retains it with a nonzero scalar tag at paid probability greater than \(1/5\). These statements are pointwise in the protected first, not simultaneous assertions about every first in one trial. The output is an original section (16) with the exact metric. Its useful proper rate remains unproved on arbitrary inputs.

The main dependencies were read in full: Chapter 39 Sections 1–2 for the first-bearing prefix and independent-vector scale; Chapters 31 and 35 for the already developed algorithms; [the arbitrary rational-phase proof](ARBITRARY_RATIONAL_PHASES_AND_ONE_OUTPUT_CARRY_GRAPHS.md) at SHA256 5483a3f58a6636504ce227cfcea41de32af1a4faa0ca3575a12ab91cf2c0ac06; and [the unary flat-frame and binary-bank proof](DETERMINISTIC_FLAT_FRAMES_AND_BINARY_PHASE_BANKS.md) at SHA256 e139bcfd5441213a6e0240c977c8599317768d8c1e75bc59e2b0f52cfc6c08eb. This extension is derived here. No mathematical program, numerical experiment, test, build, or repository mutation was used.
