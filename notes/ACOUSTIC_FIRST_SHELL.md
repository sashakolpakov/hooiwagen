# The first shell near the width-one spectral boundary

Let \(n\ge8\) be dyadic, \(J\) the signed shift on \(\mathbb Z^n\), and
\[
 G=A I-B(J+J^{-1}),\qquad B>0,\qquad
 1\le A-2B\cos(\pi/n)<3.
\]
The main case is \(A<2B\). The two smallest eigenvalues are of order one, even for exponentially large \(B\).

**Theorem.** If \(n\ge128\), \(A<2B\) and \(B\le2^{n/10}\), every nonzero vector of squared length at most \(2B\) is a signed negacyclic shift of an interval of ones of some length \(1\le l\le n-1\). Consequently the squared minimum is
\[
                  2B-(2B-A)(n-1)
\]
and its shell consists of the \(2n\) shifts of the interval of length \(n-1\). The same conclusions hold for all sufficiently large \(n\) if \(B\le2^{cn}\) for any fixed \(c<\log_2(32/9)/16=0.1144\ldots\). The proof gives a rational sufficient test applicable to an individual input.

For \(B=2^{\lfloor n/10\rfloor}\) and the smallest odd \(A\ge2B\cos(\pi/n)+1\), the hypothesis \(A<2B\) holds from \(n=128\) onward. At \(n=128\) this is an exact radical comparison. For \(n\ge256\), use \(2-2\cos(\pi/n)\ge4/n^2\) and \(4B/n^2>3\). At the four smaller degrees \(8,16,32,64\), the diagonals are \(3,5,17,129\), respectively, and \(A>2B\). In that case the minimum is \(A\) on the signed coordinate units: the squared variation of any nonzero antiperiodic integer word is at least two, and the surplus diagonal is positive. Thus this entire specified family has a polynomial-time exact answer despite its exponentially small relative spectral floor at growing degree. In a hidden marked presentation with the specified \(A,B\), twist by the inverse profile to recognize the standard coefficient lattice and obtain a generator with Lenstra–Silverberg. If the two coefficients are unknown, the [determinant-based band chart search](research-audits/original-target-2026-12-05/continuation/TWO_INDEX_BAND_SPECTRAL_FLOOR.md) also applies: its determinant ratio here is at most \(2B^{2/n}\). Keep candidates satisfying and verifying the required profile and numerical certificate.

## Eight residue blocks certify the coefficient height

Write \(q(x)=x^\mathsf{T}Gx\), \(y=(1-J)x\), and \(\delta=2-A/B\). Then
\[
 q(x)/B=\|y\|^2-\delta\|x\|^2.
\]
The eigenvalues of \((1-J)^*(1-J)\) are \(\lambda_k=4\sin^2(k\pi/2n)\), indexed by the odd residues modulo \(2n\). Project \(y\) on the two first modes and write its coefficients
\[
 y_j=Y\cos(\pi j/n+\phi)+e_j,\qquad Y\ge0.
\]
For \(q(x)\le2B\), the spectral gap to the next pair gives
\[
 \|e\|^2\le\frac{2}{1-\lambda_1/\lambda_3}\le E_n,
 \qquad E_n=\frac{2}{1-r_n},\qquad r_n=(3-10/n^2)^{-2}.
\]
Indeed \(\delta<\lambda_1\); the derivative-to-energy ratio on the other modes is at most \(\lambda_3/(\lambda_3-\delta)\). The triple-angle identity gives \(\lambda_1/\lambda_3=(3-\lambda_1)^{-2}\) and \(\lambda_1<\pi^2/n^2<10/n^2\). Also \(E_n\le16/7\) for \(n\ge128\), and \(E_n\to9/4\).

Put \(d=n/8\) and \(s=E_n/8\). Some block \(w=(y_{j+8t})_{0\le t<d}\) has squared residual at most \(s\). On that block the signal remains a single first harmonic of amplitude \(Y\). If \(w=0\), the exact norm of this harmonic gives \(dY^2/2\le s\), hence \(Y\le\sqrt{2E_n/n}\). For any integral coordinate, \((|y_i|-Y)^2\ge |y_i|(1-Y)^2\) when \(|y_i|\ge1\) and \(Y<1\). Thus \(\|y\|_1\le E_n/(1-Y)^2<4\) for \(n\ge128\). The antiperiodic extension from a coefficient of greatest magnitude to its negative takes exactly one period, so \(2\|x\|_\infty\le\|y\|_1\). This forces \(\|x\|_\infty\le1\).

If \(w\ne0\), view it as an integral polynomial of degree less than \(d\) in the field of conductor \(2d\). Its absolute norm is a nonzero integer. At either of its two first embeddings the value has modulus at most \(dY/2+\sqrt{ds}\). At the other \(d-2\) embeddings the pure harmonic evaluates to zero, so their total squared modulus is at most \(ds\) by Parseval. The geometric mean bound gives
\[
 1\le (dY/2+\sqrt{ds})^2
            \left(\frac{ds}{d-2}\right)^{(d-2)/2}.                 \tag{1}
\]
The smallest eigenvalue of \(G\) is at least one, so \(\|x\|^2\le2B\) and the amplitude of its first-mode difference satisfies \(Y\le2\sqrt{B\lambda_1/n}\). By \((u+v)^2\le2u^2+2v^2\), a rational finite test excluding (1) is
\[
 T^2\left(\frac{ds}{d-2}\right)^{d-2}<1,\qquad
 T=\frac{20d^2 B}{n^3}+2ds.                                      \tag{2}
\]
At \(n=128\) test (2) directly with \(B=\lceil2^{128/10}\rceil=7132\); its left side increases in \(B\). For \(n\ge256\), if \(B\le2^{n/10}\), then \(d\ge32\) and \(ds/(d-2)\le32/105<31/100<2^{-5/3}\). Also \(T\le(5/(16n))2^{n/10}+n/14<2^{n/10}/2\). The base-two log of the left side of (2) is strictly below \(n/5-2-5(n/8-2)/3=4/3-n/120<0\). For general \(B\le2^{cn}\), the logarithm is at most \([2c+\log_2(9/32)/8+o(1)]n\). This proves both growth bounds.

It remains to price the integer vectors with digits in \(\{-1,0,1\}\). Since \(0<\delta<10/n^2\), the inequality \(q(x)\le2B\) requires integer squared variation \(\|y\|^2<3\). A nonzero difference word has even coordinate sum modulo two and cannot have norm one. Thus it consists of two unit jumps. A word without zeros would have a jump of size two at a sign change in its antiperiodic extension. Cutting at a zero, the two unit jumps instead enclose a single interval of constant sign, of length \(l<n\). Conversely every such interval costs \(B(2-\delta l)\), strictly decreasing with \(l\).

## What happens at the larger scale

At \(B=2^n\), the amplitude cap used in (2) is too large for this certificate. Inequality (1) still gives a strong obstruction. At any sufficiently large \(n\), every nonbinary vector through \(2B\) satisfies
\[
        Y\ge (32/9-o(1))^{n/32}/\operatorname{poly}(n).
\]
In fact its cheap block cannot vanish, while \(ds/(d-2)\to9/32\). The amplitude of a first harmonic is at most \(2\|y\|_\infty\le4\|x\|_\infty\) by its Fourier coefficient formula. Thus a noninterval competitor needs exponentially large coefficients. This implication does not show that one exists at every degree.

The [rational certificate and independent ternary trellis](../code/experiments/acoustic_first_shell.py) agree on both the squared minimum and the number of shortest vectors at degrees 128, 256, 512, 1024 and 2048 of the smaller scale. The squared minima at the first three are 8065, 65820859 and 4460277563347125. The [exact ordinary Gram replay](../code/experiments/acoustic_first_shell.gp) at the larger scale obtains squared minima 167, 56502 and 3493181114 for \(n=8,16,32\), with respective maximum digit magnitudes 3, 6 and 736. All three beat the binary interval. At \(n=64\), an explicitly checked LLL candidate of peak 46035693 beats it; the replay makes no minimum claim for that dimension.

The [four-block analysis](research-audits/original-target-2026-12-05/continuation/CRITICAL_BAND_QUANTUM_RANGE.md) extends the classical interval formula through the exponent $1/8$. [Relative-norm folding](CRITICAL_BAND_NORM_FOLDING.md) gives exact quantum quasipolynomial search for every fixed exponent below $0.22420665\ldots$ and includes a fixed-rank coupled example. On the scalar family the direct parent list in the four-block analysis now gives zero-error expected quantum quasipolynomial time for $K\le e^{Cn}$ with fixed $C$. The [deterministic subexponential algorithm](research-audits/original-target-2026-12-05/continuation/CRITICAL_BAND_SUBEXPONENTIAL_SVP.md) reaches $B=2^n$ on the protected scalar family.
