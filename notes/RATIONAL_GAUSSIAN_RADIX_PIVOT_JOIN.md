# Close the native check in an acquired rational Gaussian radix

The original native problem uses \(X^n=-1\), a primitive root \(\omega\bmod p\), and ordinary squared coefficient length. Keep the fixed nonzero Gaussian pivot on original sites \(0,m\), where \(n=2m\), with the original two light side caps. The procedure acquires a genuinely fractional Gaussian radix, encodes an unknown Gaussian quotient, and closes it by one forced Gaussian division. No half catalogue, quotient-point list, or principal cofactor enumeration is required. [Fixed Gaussian pivot](FIXED_GAUSSIAN_PIVOT.md) · [Integer Gaussian radix](GAUSSIAN_RADIX_PIVOT_JOIN.md)

## Acquisition and the actual native target

For odd \(k\), write \(Y=X^k\), \(I=Y^m\), and express the physical word in \(m\) packets \(F_j=u_j+Iv_j\) of \(\mathcal A=\mathbb Z[I]\). This is a signed permutation of the original sites. In particular packet zero consists of the two original reserved sites. The cap and the two original arm grades are computed from the original locations of the packet's components.

Set \(\rho=\omega^k\bmod p\). Gaussian Euclid on \(p,I-\rho^m\) gives a generator \(\pi\) of the original evaluation kernel on \(\mathcal A\). Its norm is \(p\), because the evaluation is onto \(\mathbb F_p\) and its kernel is exactly that ideal. Only the two choices of \(k\bmod4\) enter this step.

Search for relatively prime \(a,b\in\mathcal A\) with \(p\nmid |a|^2|b|^2\) and \(a/b=\rho\bmod\pi\). With a numerical norm budget \(A_0\) for each of \(a,b\), enumerate the two Gaussian disks and match the ratios to the stored odd-power orbit. This uses \(O(n+A_0^2)\) bit-polynomial arithmetic trials. Either order of a ratio can be considered because inverses of primitive roots are primitive. Acquiring the right orientation includes checking the image of \(I\) for each candidate. Require \(|a|\ge|b|\) and \(|a|>1\). The transfer applies also to nonreal denominators and equality of the two magnitudes.

Set \(g=a/b\). The original native condition now means exactly
\[
       F(g)=\pi K,\qquad F(X)=\sum_{j<m}F_jX^j,
       \qquad K\in b^{-(m-1)}\mathcal A .
\]
Indeed \(b^{m-1}F(g)\) is a Gaussian integer, and reduction at the original prime is unchanged by that invertible denominator. In the other direction the displayed equation certifies original membership. There is no ideal-contraction or norm-class assumption beyond the original native check.

## Exact digits in the fractional radix

Use the Gaussian half-open remainder tile \(D_a\) modulo \(a\), obtained by rounding the real and imaginary parts of \(z/a\) to the nearest integers with fixed endpoint conventions. It has \(|a|^2\) representatives and every digit has magnitude at most \(|a|/\sqrt2\).

For any \(z\in\mathcal A[1/b]\), choose \(\delta\in D_a\) equal to \(z\bmod a\) in this localization. The choice is well-defined because \(b\) is a unit modulo \(a\). The next quotient is \(Q(z)=(b/a)(z-\delta)\). If \(z\in b^{-t}\mathcal A\) with \(t\ge1\), then \(Q(z)\in b^{-(t-1)}\mathcal A\). If \(z\) is integral, so is its next quotient. This follows by clearing the known \(b^t\) denominator in the defining congruence for \(\delta\) and then dividing its difference by \(a\).

The same step also obeys the archimedean bound
\[
                    |Q(z)|\le\lambda |z|+\frac{|b|}{\sqrt2},
                    \qquad \lambda=|b/a|\le1 .
\]
If \(\lambda<1\), choose a fixed length \(J\ge m-1\) with \(\lambda^J R_K\le1\) for any input-certified radius \(R_K\ge |F(g)/\pi|\) on the cap. Then the last quotient digit is integral and has magnitude at most \(1+|b|/(\sqrt2(1-\lambda))\). If \(\lambda=1\), take \(J=m-1\) and use radius \(R_K+J|b|/\sqrt2\). One may use outward rational bounds or an integer norm-power comparison to select \(J\), as in the replay. For example use \(R_K\ge\sqrt B\sum_{j<m}|g|^j/\sqrt p\).

Thus the unknown original Gaussian quotient has a unique fixed-length expression \(K=\sum_{j<J} k_jg^j+g^Jk_J\) with \(k_j\in D_a\) for \(j<J\) and an integral bounded final value. Uniqueness follows by reducing modulo \(a\), subtracting the first canonical digit and applying the same argument after division by \(g\). A written expansion \(\pi=\sum_{t=0}^d\pi_tg^t\) follows by the identical steps starting at integral \(\pi\). In the strict case a bounded-radius terminal digit always suffices. In the equal case the one-term representation is valid, but its large coefficient can make the carry spaces expensive. Alternative stopping points and the four associates of the Gaussian ideal give additional exact stencil choices, with preflight and all tries charged.

## Exact local division and the forced final quotient

The polynomial difference \(F(X)-(\sum_t\pi_tX^t)(\sum_j k_jX^j)\) vanishes at \(g=a/b\) exactly when it is divisible by \(a-bX\) over the Gaussian integers. For a direct proof of integrality, let \(G\in\mathcal A[X]\) with \(G(g)=0\). Clear the denominator by \(b^{\deg G}\) and reduce modulo \(a\). This forces \(a\mid G(0)\), since \(b\) is invertible modulo \(a\). Subtract \((a-bX)G(0)/a\), divide by \(X\), and repeat. This gives integral carry coefficients with zero external endpoints. Conversely any such multiple vanishes at \(g\).

At each ordinary row \(j<J\) the coefficient equation is
\[
             a h_j=F_j-\sum_t\pi_t k_{j-t}+b h_{j-1},
                    \qquad h_{-1}=0,
\]
with zero outside the input supports. The digit \(\pi_0\) is a unit modulo \(a\), since reduction of the written stencil in the localization gives \(\pi_0=\pi\bmod a\). Thus previous carries and a trial physical packet determine \(k_j\) uniquely in \(D_a\), then give \(h_j\) by exact Gaussian division. Require the original nonzero pivot and check physical energy and original side caps in this same transfer.

No final digit needs to be enumerated. At row \(J\) there are no future physical packets, and \(F_J\) itself is zero unless \(J=m-1\). For \(r\ge0\), let \(R_r=\sum_{t>r}\pi_t k_{J+r-t}\) be the known future contribution from the older live quotient digits. Summing the already enforced rows with weights \(g^j\) gives \(b h_{J-1}g^J\). Hence the terminal equality forces
\[
                        k_J=\frac{b h_{J-1}+F_J-\sum_r R_r g^r}{\pi}.
\]
The algorithm uses one cleared Gaussian division by \(\pi b^d\), checking integrality and the certified terminal bound. The old-tap weights in this division can be precomputed in \(O(d^2)\) bit-polynomial operations. If the test passes, the full polynomial vanishes at \(g\), and the proof of exact division above guarantees integral future carries with the zero endpoint. There is no further suffix propagation. This forced closing formula also applies to the integer Gaussian radix by setting \(b=1\) and \(J\ge m-1\).

## Width and verified selector cost

Before the final row all older quotient digits are regular. For
\(U=\lceil\sqrt B\rceil+\lceil|a|\rceil\sum_t|\pi_t|\), their carry radius is at most \(U/(|a|-|b|)\) in the strict case and \(JU/|a|\) in the equal case. Use an outward integer bound \(C\). For a stencil of degree \(d\), the number of live quotient digits is at most \(\min(d,J)\). Thus the natural transfer has a checked upper bound of order
\[
                          (1+B)^2(1+C)^2\,|a|^{\,2\min(d,J)}
\]
states, with two numerical original side grade counters. It pays \(O(1+B)\) physical Gaussian packets per state and row, plus polynomial bit work including the closing division. Store minimum energy and a backpointer per identical state and grades. Capped sparse propagation is also allowed with charges at every visited row, including refusals. A refusal does not prove an empty shell. The fixed pivot orbit argument provides coverage when a native minimum is within the input cap.

In the strict case \(1-|b/a|\ge 1/(2|a|^2)\), so the regular and terminal digit magnitudes can be bounded by polynomials in the searched norm budget. No radius of order \(\sqrt p\) is forced merely by having a nonreal denominator. The unresolved parameter is the actual simultaneous width of the modulus's quotient taps. The norm divisor constraint \(p\mid |a^m-I b^m|^2\) also means a small finite ratio menu cannot be presumed to cover all hard primes.

## Native finite tests

All tests use an original input LLL ceiling, fixed antipodal pivot and independent primal lower-grade audit. The code fixes the Gaussian orientation and chooses the ratio before knowing any winning word.

| Native input | Acquired norm ratio \(|a|^2/|b|^2\) | Exact minimum | Peak states | Physical trials |
|---|---:|---:|---:|---:|
| \(n=8,p=113,\omega=35\) | \(5/4\) | 5 | 1,386 | 17,768 |
| \(n=16,p=1153,\omega=194\) | \(25/13\) | 4 | 4,716 | 135,056 |
| \(n=8,p=1777,\omega=446\) | \(25/17\) | 9 | 2,524 | 85,520 |
| \(n=8,p=17,\omega=3\), deliberate equal-magnitude test | \(5/5\) | 3 | 108 | 1,520 |
| \(n=32,p=5953,\omega=2840\) | \(13/4\) | 4 | 45,185 | 2,613,805 |

The base at prime 1153 is \((-5)/(-3-2I)\), and at prime 1777 it is \((-5)/(-4+I)\). Both denominators are genuinely nonreal. The caps on Gaussian numerator norm in these acquisitions are below the smallest available Gaussian integer primitive lift on those inputs. The equal-magnitude test uses \((-2+I)/(-2-I)\) and therefore exercises the separate nonsqueezing carry bound. The degree-32 test acquires \((-3-2I)/(-2)\) from 2,208 pair probes. These are finite width measurements of a fixed arithmetic solver, without any claim of inexpensive dense first-shell coverage. [Exact replay](../code/experiments/rational_gaussian_radix_pivot.py)
