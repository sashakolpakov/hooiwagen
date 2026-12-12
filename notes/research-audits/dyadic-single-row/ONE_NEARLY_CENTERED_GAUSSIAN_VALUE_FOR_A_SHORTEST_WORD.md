# A shortest word from one nearly centered Gaussian value on the original unimodular lattice

Let \(L\) be any positive integral unimodular lattice of ordinary dimension \(N\), given by its Gram matrix. A randomized classical polynomial-time reduction returns an original shortest word using **one positive displaced Gaussian sum per trial on this same lattice**. A trial succeeds with absolute constant probability, can recognize a valid word, and can be repeated. The query has the form
\[
     Z_L(c,1/y)=\sum_{v\in L}\exp(-\pi\|v-c\|^2/y),\qquad
     y=(m+1)/m .
\]
Here \(m\) is a power of two of polynomial numerical size in \(N\). The center is a dyadic rational vector on a single selected line and can have physical length at most \(2^{-N}\), or any prescribed smaller bound \(2^{-h}\) at an additional cost polynomial in the numerical \(h\). The requested *absolute* precision is polynomially many bits in \(N\) at the default bound. All preparatory work and readout are classical, including for an arbitrary marked presentation of any ring rank. The mark and the metric remain the original ones. The theorem prices recovery **given the Gaussian value**.

The construction combines geometric isolation, a positional code for an integer vector, Jacobi theta transformations and CM reconstruction. The earlier isolated Gaussian moment reduction used a displaced target, normalization and low temperature. Here an infinitesimal displacement at a reciprocal temperature close to one encodes all the needed first-shell moments in one positive number. The ordinary scalar CM theorem recovers a shell size but cannot distinguish marked directions related by an ordinary isometry. [Geometric isolation](../../GEOMETRIC_ISOLATION.md) · [Coarse score and positional code](../global-unconditional-audit-2026-12-06/COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md) · [Scalar CM reconstruction and its effective precision](THETA_READOUT_AT_A_RATIONAL_IMAGINARY_TIME.md)

## A separating direction with polynomial moment degree

For \(N=1\) solve directly. Apply ordinary LLL, carrying its unimodular coordinate transformation. Write \(G\) for the resulting Gram. Its entries and the entries of \(G^{-1}\) have polynomial bit length in \(N\), independent of the input presentation height. Indeed \(L=L^\#\), \(\lambda_1(L)\ge1\), and transference gives \(\lambda_N(L)\le N\). The standard LLL basis length bound is \(2^{O(N)}\lambda_N(L)\). Cofactors and \(\det G=1\) give the inverse bound. A first word has grade \(\mu\le N\) by Minkowski, and all its integer coordinates have magnitude at most the computable integer
\[
                      H=\left\lceil\sqrt{N\max_i(G^{-1})_{ii}}\right\rceil .
\]
Use \(b(x)=\sum_{i=0}^{N-1}(2H+1)^i x_i\), with \(|b(x)|\le B_b=((2H+1)^N-1)/2\) on the first shell. This reading is injective in that box and its signed digits can be decoded by centered remainders. In particular \(\log(2+B_b)=\operatorname{poly}(N)\).

In orthonormal physical coordinates choose a uniform direction in the cube \([-1,1]^N\). Let \(S\) be the signed first shell, \(R=\sqrt\mu\) and \(\epsilon=1/(8N)\). Partition the cube into maximizer cells for \(x\in S\), breaking boundary ties on null sets. Translate the cell for \(x\) by \(\epsilon x/R\), and scale the resulting sets by \(1/(1+\epsilon)\). Their images are disjoint inside the original cube. For each other \(x'\in S\) the new winning gap is at least
\[
     \frac{\epsilon\|x-x'\|^2}{2R(1+\epsilon)}
                \ \ge\ \frac{\epsilon R}{2(1+\epsilon)} .
\]
The union has volume fraction \((1+\epsilon)^{-N}\). Approximate the draw by independent dyadic cube coordinates and compute the corresponding rational covector in the reduced basis. A Cholesky factor of \(G\) can be evaluated to polynomially many bits using its determinant, reduced height and positive principal minors. Use sufficient precision that rounding all scores on \(S\) changes each by at most \(1/(200N)\). For example grid the physical cube to Euclidean error \(1/(500N\sqrt N)\), and round each pulled-back covector entry to error \(1/(500N^2 H)\). This couples the actual finite draw to the uniform one. Clear the common dyadic denominator to give an integral covector \(a\). Its size and an integer bound \(A\ge\max_{S}|a(x)|\) from the coordinate box have polynomial *bit* lengths. On the displayed constant-probability event there is a unique maximizing \(x_*\), with \(A_*=a(x_*)>0\); every \(x\ne\pm x_*\) has
\[
                |a(x)|\le \rho A_*,\qquad
                \rho=1-1/(128N^2).
\]
Indeed the signed competitor gap after rounding is at least \(R/(32N)\) before clearing, its maximum score is at most \(2\sqrt N R\), and the shell is antipodal.

For even \(j\ge4\), let \(S_j=\sum_{S}a(x)^j\) and \(T_{j-1}=\sum_S a(x)^{j-1}b(x)\). Put \(S_0=|S|\). Packing disjoint balls of radius \(R/2\) gives \(|S|\le3^N\). Choose even \(J\) with \((J-2)/(128N^2)>\log(16\cdot3^N(1+B_b))\). Then
\[
       \left|\frac{T_{J-1}}{\sqrt{S_JS_{J-2}}}-b(x_*)\right|<1/4 .       \tag{1}
\]
To see this, divide the numerator by \(2A_*^{J-1}\); its error from \(b(x_*)\) is at most \(3^NB_b\rho^{J-1}\). Divide the two even sums by their corresponding \(2A_*^i\); each differs from one by at most \(3^N\rho^{J-2}\). These bounds prove (1) with room to spare. Crucially, the *numerical* degree \(J=\operatorname{poly}(N)\) depends only on the logarithm of the positional-code range. Sign and squared-integer comparisons suffice for the final rounding.

Choose an integer \(M>4\cdot 3^N(2+A+B_b)^J\) and set \(u=M a+b\). In the exact first-shell sum of \(u(x)^j\), the two leading signed base-\(M\) digits are \(S_j\) and \(jT_{j-1}\). Every binomial coefficient sum, including the lower digits, has magnitude below \(M/4\) by this choice. Thus the grades at \(j=J,J-2\) suffice once the first grade is known. The dual vector \(u^\#=G^{-1}u^{\mathsf t}\) is integral in the source; \(k=\|u^\#\|^2\) is an integer with polynomial bit length. Discard a trial with \(u=0\).

## Integral modular forms for the Taylor coefficients

Use \(q=e^{\pi i\tau}\) and the exponential variable \(w=2\pi iz\). Put
\[
 F(\tau,w)=\sum_{x\in L}e^{w u(x)}q^{\|x\|^2},\qquad
 C_j(\tau)=j![w^j]\,e^{-kE_2(\tau)w^2/24}F(\tau,w).
\]
Here \(E_2=1-24\sum_{l\ge1}\sigma_1(l)q^{2l}\). Odd coefficients vanish. Under \(S\colon\tau\mapsto-1/\tau\), Poisson summation gives the Jacobi factor \(\exp(k w^2/(4\pi i\tau))\) in \(F(-1/\tau,w/\tau)\). The extra term in \(E_2(-1/\tau)=\tau^2 E_2(\tau)+6\tau/(\pi i)\) cancels this exponent. Consequently \(C_j(-1/\tau)=(-i\tau)^{N/2}\tau^j C_j(\tau)\), and translation by two fixes it. The other cusp is holomorphic: translation by one inserts \((-1)^{\|x\|^2}\), the additive character defined by a characteristic vector divided by two. Fourier inversion then gives the shifted theta of its shadow coset; the same quadratic exponential cancels under correction. The resulting Taylor coefficients have no negative exponents, since the shadow norm is nonnegative and \(E_2\) has a regular expansion after the anomaly is removed. This also covers even lattices with trivial characteristic. [Poisson transformation for weighted theta](https://people.math.harvard.edu/~elkies/M272.19/oct16.pdf) · [Theta-group forms and shadows](https://arxiv.org/abs/math/0502313)

Write \(\phi=\theta_4^4-\theta_2^4\), and set \(e_j=1\) if \(j\equiv2\pmod4\), zero otherwise. The S-sign of \(\phi\) relative to its weight is negative. Its Fourier expansion is integral with constant term one. Thus
\[
         V_j=24^{j/2}\phi^{e_j} C_j
             =\theta_3^{N_j} P_j(s),\quad
    N_j=N+2j+4e_j,\quad
    s=\Delta_8/\theta_3^8,\quad \deg P_j\le D_j=\lfloor N_j/8\rfloor .   \tag{2}
\]
The theta-group polynomial description is the ordinary scalar one after the sign correction. Integrality follows because \(j!/(l!(j-2l)!)\) is integral in the exponential correction, and the coefficients of every raw moment are integers. Triangular subtraction against \(\theta_3^{N_j-8d}\Delta_8^d=q^d+\cdots\) gives \(P_j\in\mathbb Z[T]\). [Nebe and Venkov, theta-group characters](https://doi.org/10.1016/S0022-314X(02)00079-3) · [Scalar polynomial coordinates](THETA_READOUT_AT_A_RATIONAL_IMAGINARY_TIME.md#modular-coordinates-and-cm-degree)

The coefficient heights and the necessary recognition precision in (2) are effective polynomials in \(N,J,\log(2+k)\) **in bits**. For clarity, at depth \(D=\max_j D_j\), each raw moment coefficient of degree at most \(J\) is bounded by \((1+2\sqrt D)^N(1+\sqrt{kD})^J\). Bound products by the product of the truncated coefficient \(\ell_1\) norms. For \(E_2\) this norm is at most \(1+24(D+1)^3\); for \(\phi\) one can use \(2(4\sqrt{D+1}+4)^4\). Include the factors \((J+1)24^J J!(1+k)^J\) and the \(J\)-th power of the \(E_2\) bound. For each public triangular basis column one can use \((8(D+2))^{2N_j+4}\), by the one-dimensional theta products. If the bounds on source coefficients and basis columns are \(H_0,H_1\) respectively, \((H_0+1)(2+D H_1)^{D+1}\) bounds all triangular coefficients. Choose a uniform upper bound on these integers for all even \(j\le J\).

Take one dyadic \(m\ge\max(2,N+2J+4)\), within twice that maximum, and \(\tau=i(m+1)/m\). The CM norm bound (2) and LLL reconstruction of the scalar readout apply to all \(P_j\) with this coefficient bound and degree \(D<m/2\). Let \(P_*\) denote a sufficient number of bits to recognize each \(V_j\), increasing it to allow multiplication by \(24^{J/2}\phi^{e_j}\) and rounding of public constants. It is polynomial in the parameters above by the explicit scalar formulas. Once recognized, \(C_j\) itself can be reevaluated to any prescribed polynomial number of bits at this point. Indeed \(\phi^2=\theta_3^8(1-64s)\), with \(1-64s\ne0\) by the same CM degree bound (or the direct theta formulas for imaginary height greater than one). The scalar norm bound applied to \(1-64s\) prices division by \(\phi\), including when \(D=0\) by using degree one and \(m\ge4\). [CM separation, precision, and integer relation recovery](THETA_READOUT_AT_A_RATIONAL_IMAGINARY_TIME.md#an-explicit-precision-and-integer-reconstruction)

## Extracting every needed order from one positive value

Take a positive dyadic \(z_0\) specified below and \(w_0=2\pi i z_0\). Poisson summation, using \(L=L^\#\), gives
\[
            F(iy,w_0)=y^{-N/2}\,Z_L(z_0u^\#,1/y).
\]
This identity has no center-dependent normalization. Multiply by the public factor \(\exp(-k E_2(iy)w_0^2/24)\) to obtain the corrected function at \(w_0\).

Here are precision details for successive Taylor subtraction. Choose a dyadic \(r\le1/(8(1+\sqrt{k}))\) within half that number. On \(|w|\le r\), \(\Re(w u(x))\le\sqrt{\|x\|^2}/8\), and \(|E_2(iy)|\le2\). Integral-ball packing and the Gaussian tail give an effective bound \(H_c=2^{O(N\log(2N))}\) on the corrected function there. For example sum \((1+2\sqrt{h+1})^N e^{-\pi h/2}\) over nonnegative integral grades \(h\), up to an absolute factor, bounding the tail past \(100(N+1)^2\) by a geometric series. Cauchy's coefficient bound is \(H_c r^{-j}\). For every \(j\le J\), after subtracting terms of degree below \(j\), dividing by \(w_0^j\), and multiplying by \(j!\), the contribution past that order is at most
\[
                 2 J! H_c r^{-J-1}|w_0|\qquad (0<|w_0|<r/2).
\]
Choose \(z_0=2^{-L_0}\) so this quantity is below \(2^{-P_*-6}\) and \(z_0\sqrt k\le2^{-N}\) (or the requested smaller length). These conditions require polynomial \(L_0\). Request the physical Gaussian with, for example, \(P_*+JL_0+\lceil\log_2(J!)\rceil+O(N+J+\log(H_c+2))\) fractional bits, using ample constant guard bits for public operations. The public multiplier remains bounded for this \(w_0\). At each even order the earlier recognized polynomials can be reevaluated independently: compute all preceding terms to total absolute error less than \(2^{-P_*-4}|w_0|^J/J!\), subtract, and recognize (2). Powers of \(w_0\), signs and factorials are public. All work is polynomial in the stated bit counts; there is no iteration of a polynomial height exponent on previously rounded data. A fresh evaluation of known polynomial coordinates supplies each additional required bit. This argument applies to a value with a guaranteed absolute-error interval, not to samples from its Gibbs law.

Finally expand the recovered series through \(q^N\). From \(C_0\) read \(\mu\). Multiplying the corrected Taylor series by \(\exp(kE_2 w^2/24)\) formally gives the \(q^\mu\) coefficients of the raw derivatives of orders \(J\) and \(J-2\). Recover their two leading balanced digits and apply (1). Decode the positional integer and verify membership and grade \(\mu\) in the original basis; a failed check triggers a new draw. This prices all nonisolating trials. The forward numerical evaluator on arbitrary inputs remains open. In fact this precision also recovers the ordinary modular coordinates of \(L\), which already contain hard higher-shell information on certain fixed-rank inputs even when their minimum is given. Success of a first-shell-only method would not require computing that additional information. [Hard unimodular theta prefixes](LEVEL_ONE_THETA_PREFIX_HARDNESS.md)

## Amplification in the same value

One query can also cover \(l\) independent isolation draws. Construct each integer direction \(u_i=M_i a_i+b\) as above with a common degree \(J\). For each take a different small rational prime and a power \(q_i\) of that prime exceeding twice \(3^N\max(1,H\|u_i\|_1)^J\). By coordinatewise CRT find one integral covector \(u\equiv u_i\bmod q_i\) for all \(i\). The true shell moments of \(u\) at orders \(J,J-2\), reduced and centered modulo \(q_i\), recover the exact moments for each separate direction. Reprice all the decoded words against the one recovered minimum. The failure probability is exponentially small in \(l\), and \(\log(2+\|u\|_*)\) and the required precision are polynomial in \(N,l\). This uses the same ordinary displaced scalar and never conditions on knowing which trial succeeds.

On \(\mathbb Z^4\), use \(u=(1,2,0,0)\), \(m=16\), and \(z_0=2^{-90}\). At 220 decimal digits, taking the product of the four positive one-dimensional shifted sums and peeling orders zero, two, four recovers respectively \(P_0=1, P_2=-10+640s, P_4=300+384s\). In this small check the search for the linear coefficient is bounded by 1000. In a separate exact check on its first shell, \(a=(2,5,3,1)\), \(b=(1,3,9,27)\), \(M=2^{128}\), \(J=14\) give a ratio within \(1/4\) of the code 3 for \((0,1,0,0)\). The example checks both components separately; the proof above supplies the general precision and degree bounds. [Executable replay](../../../code/research-audits/dyadic-single-row/check_one_nearly_centered_gaussian.py)
