# Odd-sublevel coercivity for the orbit-min Babai potential

**Status.** These are geometric bounds for the
[actual oscillator candidate](CHARACTER_OSCILLATOR.md).
The continuum sublevel theorem and its uncertainty/coercivity
consequences were independently audited by the architect. They are mathematical
proofs, not Lean formalizations. They do not prove an external character-band
gap or a transport algorithm. The weighted extension below has a separate
primary-source proof.

## Setting

Let \(\Lambda\subset\mathbb R^D\) be a full lattice and
\(\mathbb T=\mathbb R^D/\Lambda\), with its flat physical metric. Let
\(P_1,\ldots,P_m\) be centered orthogonal Gram--Schmidt boxes that are Babai
fundamental domains for \(\Lambda\). Their closed versions are centrally
symmetric and convex; projection \(\pi:P_j\to\mathbb T\) is injective outside
a null set. All statements below ignore the null sets of tie faces.

Write \(r_j(\xi)\in P_j\) for the Babai residual of \(\xi\), and set
\[
T_j(\xi)=\|r_j(\xi)\|^2,\qquad T(\xi)=\min_{j\le m}T_j(\xi),\qquad
\Omega_u=\{\xi:T(\xi)\le u\}.
\]
Thus, exactly up to null sets,
\[
\Omega_u=\bigcup_{j\le m}\pi(C_{j,u}),\qquad
C_{j,u}=P_j\cap B(0,\sqrt u).
\tag{1}
\]
The orbit-min construction in the main research problem has \(m\le4n\).
The argument only requires a finite family of these boxes.

Let \(f\in H^1(\mathbb T;\mathbb C)\) be **odd**:
\(f(-\xi)=-f(\xi)\). This holds in every primitive odd cyclotomic character
sector, because \(J^n=-I\) and \(\chi^n=-1\).

## Sublevel theorem

For every \(u>0\),
\[
\boxed{\displaystyle
\int_{\Omega_u}|f|^2
\le \frac{4mu}{\pi^2}\int_{\Omega_u}\|\nabla f\|^2.}
\tag{2}
\]

**Proof.** The lift \(f\circ\pi\) is odd on the centrally symmetric convex
body \(C_{j,u}\), so its integral there is zero. Its diameter is at most
\(2\sqrt u\). Convex-domain Poincare therefore gives, separately to real
and imaginary parts,
\[
\int_{C_{j,u}}|f\circ\pi|^2
\le\frac{4u}{\pi^2}\int_{C_{j,u}}\|\nabla(f\circ\pi)\|^2.
\]
The convex-domain constant used here is Theorem 3.2 of
[Bebendorf, *A Note on the Poincare Inequality for Convex Domains* (2003)](https://ems.press/content/serial-article-files/35407?nt=1),
which supplies the all-dimensional proof of the diameter-over-pi constant.
Sum over \(j\). The overlap multiplicity
\(k_u(\xi)=\#\{j:\xi\in\pi(C_{j,u})\}\) satisfies
\(1\le k_u\le m\) on \(\Omega_u\). Consequently
\[
\int_{\Omega_u}|f|^2\le\int_{\Omega_u}k_u|f|^2
\le\frac{4u}{\pi^2}\int_{\Omega_u}k_u\|\nabla f\|^2
\le\frac{4mu}{\pi^2}\int_{\Omega_u}\|\nabla f\|^2.
\]
No lower bound on a chart-intersection volume is used. \(\square\)

## Global uncertainty and oscillator coercivity

Put
\[
N_f=\int_{\mathbb T}|f|^2,\qquad
K_f=\frac1{4\pi^2}\int_{\mathbb T}\|\nabla f\|^2,\qquad
V_f=\int_{\mathbb T}T|f|^2.
\]
Splitting at \(\Omega_u\), applying (2) inside and \(T>u\) outside,
gives the homogeneous inequality
\[
\boxed{\displaystyle N_f\le16muK_f+\frac{V_f}{u}\qquad(u>0).}
\tag{3}
\]
For nonzero \(f\), \(K_f>0\), since an odd constant is zero. Applying (2)
and normalizing \(N_f=1\), the distribution function
\(F(u)=\int_{\Omega_u}|f|^2\) satisfies
\(F(u)\le16muK_f\). Integrating **all** these sublevel estimates gives
\[
V_f=\int_0^\infty(1-F(u))\,du
\ge\int_0^{1/(16mK_f)}(1-16muK_f)\,du
=\frac1{32mK_f}.
\]
Restore homogeneity to obtain
\[
\boxed{\displaystyle K_fV_f\ge\frac{N_f^2}{32m}.}
\tag{4}
\]
For every \(\alpha>0\), arithmetic--geometric mean yields
\[
\boxed{\displaystyle
V_f+\alpha K_f\ge\frac{\sqrt\alpha}{2\sqrt{2m}}\,N_f.}
\tag{5}
\]
Equivalently, in the odd sector the continuum physical Hamiltonian
\(H_\alpha=T+\alpha(-\Delta)/(4\pi^2)\) has spectral bottom at least
\(\sqrt\alpha/(2\sqrt{2m})\). This is a lower bound on energies, not a
lower bound on the separation between its first two bands.

For the Fourier projector \(P_{K\le B}^{\mathrm{odd}}\), (2) also gives
the sublevel uncertainty estimate
\[
\|1_{\{T\le u\}}P_{K\le B}^{\mathrm{odd}}\|^2\le16muB.
\tag{6}
\]

## A weighted extension

For every \(\beta>0\),
\[
\boxed{\displaystyle
\int_{\mathbb T}e^{-\beta T}|f|^2
\le\frac m{2\beta}
\int_{\mathbb T}e^{-\beta T}\|\nabla f\|^2.}
\tag{7}
\]
Indeed, the Gaussian measure with density
\(1_{P_j}(x)e^{-\beta\|x\|^2}\) has Poincare constant at most
\(1/(2\beta)\). One primary statement that includes nonsmooth convex
supports is Corollary 8 of
[Barthe--Klartag, *Spectral gaps, symmetries and log-concave perturbations*](https://www.weizmann.ac.il/math/klartag/sites/math.klartag/files/uploads/1907.01823.pdf):
take their log-concave factor to be \(1_{P_j}\) and covariance matrix
\((2\beta)^{-1}I\). Oddness makes the weighted mean of the lifted
function zero. Apply the inequality on every \(P_j\), project and sum.
With \(w_j=e^{-\beta T_j}\) and \(w=e^{-\beta T}=\max_jw_j\), use
\(w\le\sum_jw_j\le mw\) to obtain (7).
This proof differentiates neither the discontinuous Babai costs nor their
minimum, and uses no interface integration by parts.

More generally, layer-cake integration of (2) gives, for \(p>1\) whenever
the displayed integrals are finite,
\[
\int T^{-p}|f|^2
\le\frac{4mp}{\pi^2(p-1)}\int T^{1-p}\|\nabla f\|^2.
\tag{8}
\]

## Exact scope

These continuum inequalities are uniform in box aspect ratios and in input
coefficient height. They explain why tiny intersections between the Babai
charts do not destroy **odd-sector coercivity**. They use oddness and chart
count; they do not yet exploit the multiplicity \(r\) of one cyclotomic
character in the defining linear representation. In particular the m=1
case also holds on arbitrary lattices.

Transferring the estimates to a particular finite Fourier grid requires
the corresponding interpolation/compression control. No finite-grid
estimate is being silently substituted for the continuum integrals.
Neither (2), (5), nor (7) establishes an external low-band gap, preserves
a transported minimum-shell overlap, or bounds total quantum SVP runtime.
