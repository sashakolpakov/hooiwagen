# A ball-volume weight for the whole-ideal packing bound

The weight \(W(r)=\exp((4/3)(1-\sqrt{r^n}))\) gives the following squared-length ceilings in the original Darmstadt coefficient metric. The same radial rule was selected at rank 512 and applied at ranks 256 and 1,024. The angular polynomial is dimension specific. The earlier orbit counts apply at the radii in their own table. [Counts of signed orbits](README.md)

| Rank | Seed | Previous radial ceiling | Ball-volume ceiling |
|---:|---:|---:|---:|
| 256 | 0 | 31,224,415 | 31,197,725 |
| 512 | 0 | 59,563,979 | 59,538,486 |
| 512 | 1 | 59,522,967 | 59,497,492 |
| 1,024 | 0 | 115,503,388 | 115,478,643 |
| 1,024 | 1 | 115,494,543 | 115,469,799 |

Run `python3 -B volume_radial.py` with python-flint and assertions enabled. This rebuilds all five organizer HNFs, verifies the positive harmonic expansions and checks the cumulative integrals at all old critical points. The new endpoint integral is enclosed by Gauss–Legendre integration with a complex-disk Taylor remainder on each subinterval. The calculation uses the elementary ball moments to separate each final bound from both neighboring integers. [Parameters](volume_radial.json) · [Offline verifier](volume_radial.py)

The full admissible slope \(\lambda=2\) lowers the four higher-rank ceilings to 59,525,669 and 59,484,683 at rank 512, and 115,466,117 and 115,457,274 at rank 1,024. [Higher-rank quadrature and replay](../whole-four/README.md)

## Moment and angular endpoint

Write \(p=n/4\), \(\lambda=4/3\), so \(W(r)=\exp(\lambda(1-r^{2p}))\). Uniform ball volume makes \(r^n\) uniform on the unit interval. Thus the first moment at parameter \(t\) is \(M(t)=2(e^t-1-t)/t^2\). Write \(H\) for the new angular endpoint, \(P\) for the original covolume and \(F=f(1)/f_0\) for the harmonic ratio. The averaged packing inequality gives the upper bound
\[
\left\lfloor \frac{2(1-H)}{\pi}
 \left((n/2)!\,P F\frac{M(2\lambda)}{M(\lambda)^2}\right)^{2/n}\right\rfloor .
\]
All lengths in the table use this formula.

For a ray of the intersection of two unit balls, set \(u=|\log(r_1/r_2)|\), \(a=\cosh u\), \(d_0^2=2(1-H)\), and let \(d\ge d_0\) be the separation of the centers. Write \(t\) for the cosine of the angle, \(v=(1-t)/(a-t)\), \(z=((1-H)/(1-t))^p\) and \(K=(d/d_0)^{2p}\cosh(pu)\). Up to a positive constant independent of \(t\), the ratio of the weighted ray density to that on the equal-radius ray at \(d_0\) is \(v^n\exp[-2\lambda z(Kv^p-1)]\).

For integer \(p\ge2\), the derivative with respect to \(a\) of \(\cosh(pu)^{1/p}\) is at least \(2^{1-1/p}\). Substituting \(w=e^{-2u}\) gives this factor times \((1+w+\cdots+w^{p-1})/(1+w^p)^{1-1/p}\), whose quotient is at least one. Each tested endpoint satisfies \((2(1-H))^p\ge2\). Integrating from \(a=1\) therefore gives \(\cosh(pu)^{1/p}\ge 1+(a-1)/(1-t)=1/v\) for \(t\le H\). In particular \(Kv^p\ge1\). The logarithmic derivative of the density ratio times \(1-t\) equals
\[
-n(1-v)+2\lambda p z(1-Kv^{p+1})\le0,
\]
using \(z\le1\) and \(2\lambda p\le n\). Integration by parts transfers the equal-radius cumulative sign to every ray. On that reference ray the added exponential factor is positive and decreasing. The verified unweighted cumulative sign therefore persists through the old endpoint. The polynomial is positive beyond its last isolated root, so its weighted cumulative integral is increasing from the old endpoint to the new one. A certified negative integral at \(H\) suffices.
