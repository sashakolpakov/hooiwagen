# The equilibrium law at the optimized Laguerre trace cutoff

For a probability law \(\mu\) on \([0,\infty)\) write \(\mathcal E(\mu)=\iint\log|x-y|\,d\mu(x)d\mu(y)\), allowing \(-\infty\). The arithmetic constraints on the normalized Hermitian value \(X=\sigma b/g\) are \(\mathbb E X\le C\) and \(\mathbb E\log X\ge0\). A finite first moment controls all positive logarithmic tails. Define
\[
 c(u)=\sqrt e\,(1+u)^{(1-u)/2}u^{\,u^2/(2(1+u))},
 \quad u=u_*=\arg\max_{v>0}c(v),\quad c_*=c(u),\quad
 \lambda=(1+u)/c_*,\quad y=(1+u)^{-1}.
\]
The maximum is unique, with \(u_*=0.3144808694\ldots\) and \(c_*=1.73361051698\ldots\). [Derivative and certified brackets](research-audits/original-target-2026-12-05/continuation/TRACE_CONSTANT_PARAMETER_AUDIT.md)

Let \(\nu=c_*\,\mathrm{MP}_y\) denote the *law of* \(c_* Z\) for \(Z\) of mean one and Marchenko–Pastur aspect \(y\). The weighted equilibrium estimate gives, for every feasible finite-energy \(\mu\),
\[
 \boxed{\quad \mathcal E(\mu)+D(\mu,\nu)
       \le \lambda(C-c_*)-u\,\mathbb E_\mu\log X
       \le \lambda(C-c_*) ,\quad D(\mu,\nu)=-\mathcal E(\mu-\nu)\ge0.\quad} \tag{1}
\]
Also \(\mathcal E(\nu)=0\), \(\mathbb E_\nu X=c_*\), and \(\mathbb E_\nu\log X=0\). In particular every feasible law at \(C=c_*\), other than \(\nu\), has strictly negative logarithmic energy. Atomic laws already have energy \(-\infty\). The sum in (1) is stated for finite energy to avoid the indeterminate expression \(+\infty-\infty\).

## An upper bound from independent samples and Laguerre polynomials

Use arbitrary parameters \(v,\ell>0\) temporarily. Write \(F_{v,\ell}(\mu)=\mathcal E(\mu)-\ell\,\mathbb E X+v\,\mathbb E\log X\). For a finite first moment and finite logarithmic moment,
\[
 F_{v,\ell}(\mu)\le f(v,\ell)
 =\tfrac12(1+v)^2\log(1+v)-\tfrac12 v^2\log v
        -\tfrac32(1+v)-(1+v)\log\ell.                    \tag{2}
\]
To see this, take \(d=k+1\) independent samples from \(\mu\), let \(a=\lfloor vk\rfloor\), and evaluate the \(d\) polynomials \(\sqrt{j!/(j+a)!}\,L_j^{(a)}(k\ell X)\), \(0\le j\le k\), on them. The absolute determinant is the Vandermonde times \(\prod_{j=0}^k(k\ell)^j/\sqrt{j!(j+a)!}\). The associated Laguerre bound makes each evaluation row norm at most \(\sqrt d\,e^{k\ell X/2}(k\ell X)^{-a/2}\). Hadamard and expectation divided by \(kd/2\) bound \(\mathcal E(\mu)-\ell\mathbb E X+(a/k)\mathbb E\log X\) by
\[
 \frac{\log d}{k}-(1+a/k)\log(k\ell)+
 \frac1{kd}\sum_{j=0}^k\log\big(j!(j+a)!\big).
\]
Stirling's formula leaves \(-(1+v)\log\ell+\int_0^1[t\log t+(t+v)\log(t+v)-2t-v]\,dt=f(v,\ell)\). Negative infinite energy needs no determinant argument. The previous trace calculation supplies the polynomial inequality and the scalar filtration algorithm. [Associated Laguerre evaluation bound](TRACE_BOUND_EXACT_SVP.md#recovering-positive-values-from-a-fractional-ideal)

At \(\ell=(1+v)/c\) one has
\[
       f(v,\ell)+\ell c=(1+v)\log(c/c(v)).                 \tag{3}
\]
In particular \(f(u,\lambda)+\lambda c_*=0\).

## The equilibrium measure and the energy gap

At arbitrary \(v,\ell>0\) set \(a_\pm=(\sqrt{1+v}\pm1)^2/\ell\). The equilibrium candidate \(\xi\) has density \(\ell\sqrt{(a_+-x)(x-a_-)}/(2\pi x)\) on \([a_-,a_+]\). These are the Laguerre equilibrium density and endpoints after a dilation. In the source's convention its shape parameter is \(1+v\) and the variable on their horizontal axis is \(\ell x\). [Cunden, Mezzadri, O’Connell and Simm, §5.2, equation (5.4)](https://maths.ucd.ie/~noconnell/pubs/cmos19.pdf#page=24)

The Cauchy transform, with convention \(G(z)=\int(z-x)^{-1}\,d\xi(x)\), is
\[
 G(z)=\frac{\ell z-v-\ell\sqrt{(z-a_-)(z-a_+)}}{2z},
\]
where the square root is asymptotic to \(z\) at infinity. Its jump gives the density, the singularity at zero is removable, and its expansion starts with \(1/z+(1+v)/(\ell z^2)\). Thus the mass is one and the mean is \((1+v)/\ell\). The function
\[
       \Phi(x)=2\int\log|x-t|\,d\xi(t)-\ell x+v\log x
\]
is constant on the support since \(2\operatorname{Re}G(x+i0)=\ell-v/x\) in its interior. Outside the support its derivative is \(-\ell\sqrt{(x-a_-)(x-a_+)}/x\) with the same branch. It is positive to the left of \(a_-\) and negative to the right of \(a_+\). Hence \(\Phi\) attains its global maximum on the support.

For every finite-energy law \(\mu\) under consideration let \(\sigma=\mu-\xi\). Its total mass is zero and the cross-energy with \(\xi\) is finite. It satisfies
\[
 -\mathcal E(\sigma)=\int_0^\infty |\widehat\sigma(t)|^2\,\frac{dt}{t}\ge0,
 \qquad \widehat\sigma(t)=\int e^{itx}\,d\sigma(x).
\]
Indeed, insert \(e^{-st}\) on the right and use \(\int_0^\infty e^{-st}(1-\cos(rt))dt/t=\tfrac12\log(1+(r/s)^2)\); the mass-zero constants cancel. Let \(s\downarrow0\). The regularized logarithms converge in each of the two self-energies and in the cross-energy by truncation or monotone convergence from the integrable upper bound at \(s=1\). The first moment controls the integral at frequency zero. Equality forces the continuous Fourier transform to vanish, hence \(\sigma=0\).

Expansion of the energy yields
\[
 F_{v,\ell}(\mu)+D(\mu,\xi)-F_{v,\ell}(\xi)
                   =\int\Phi\,d(\mu-\xi)\le0.
\]
In particular \(\xi\) uniquely maximizes the weighted functional. For \(v=u,\ell=\lambda\) it is precisely \(\nu\); inserting (2) and (3) gives (1) without needing the exact value of \(F_{v,\ell}(\xi)\).

## Equality and the word-line test

For completeness the density attains (2). First take \(\ell=1\); write \(\xi_v=\xi\). Let \(J(s)=\int\log(s+x)\,d\xi_v(x)\) and \(t=J'(s)=-G(-s)\), for \(s>0\). Squaring the explicit transform gives \(s=1/t-(1+v)/(1+t)\). Integrating \(dJ/dt=t\,ds/dt\), with \(J(s)-\log s\to0\), gives
\[
 J(s)=-\log t+(1+v)\big(\log(1+t)+(1+t)^{-1}-1\big).
\]
At \(s=0\), \(t=1/v\), whence \(\int\log x\,d\xi_v=(1+v)\log(1+v)-v\log v-1\). For \(v=0\), \(t\to\infty\) and the value is \(-1\). Dilation by \(1/\ell\) subtracts \(\log\ell\) from the logarithmic moment.

Let \(H(v)=F_{v,1}(\xi_v)\). The same transform and potential proof hold at \(v=0\): the density then has an integrable inverse-square-root singularity at zero, its logarithmic potential is continuous there, and the support starts at zero. Thus the equilibrium constant there is \(2\int\log x\,d\xi_0=-2\). Integrating the potential over the equilibrium law, whose mean is one, gives \(\mathcal E(\xi_0)=-1/2\), hence \(H(0)=-3/2\). Comparing the optimizing measures at \(v\) and \(v+h\), \(h>0\), sandwiches \((H(v+h)-H(v))/h\) between their logarithmic moments. Continuity of the displayed moment gives \(H'(v)=(1+v)\log(1+v)-v\log v-1=\partial_v f(v,1)\), including the right derivative at zero. Therefore \(H(v)=f(v,1)\). Dilation gives (2) with equality at \(\xi\) for every \(\ell\).

At \(c=c_*\), differentiate (3) in \(v\) with \(\ell=(1+v)/c_*\) and evaluate at the maximizing \(u\). The right side has zero derivative there, while \(\partial_\ell f=-(1+u)/\lambda=-c_*\) cancels the derivative from \(\ell c_*\). Therefore \(\partial_v f(u,\lambda)=\int\log x\,d\nu=0\). The mean is \(c_*\), so (3) and equality in (2) imply \(\mathcal E(\nu)=0\).

For two independent draws from \(\nu\) the word-line functional is strictly below \(\log2\). The following reproduces an interval enclosure at the optimizer using the audited parameter brackets. For \(\theta\in[0,\pi]\) use \(z=1+y-2\sqrt y\cos\theta\). The law of \(X=c_*z\) has mass \(2\sin^2\theta\,d\theta/(\pi z)\). In increasing angle bins, \(m_i(2\sum_{j<i}m_j+m_i)\) is the probability that the larger draw falls in bin \(i\), including the case of two draws in that bin. Interval arithmetic on each bin therefore bounds the double integral without differentiating its kernel.

~~~python
from flint import arb, ctx

ctx.prec = 96
u = arb("0.31448086940763459019 +/- 0.00000000000000000001")
c = arb("1.73361051698464779156 +/- 0.00000000000000000001")
y = 1 / (1 + u)
width = arb.pi() / 65536
mass_below = arb(0)
answer = arb(0)
for i in range(65536):
    theta = width * (i + arb("0.5 +/- 0.5"))
    z = 1 + y - 2 * y.sqrt() * theta.cos()
    mass = 2 * theta.sin()**2 * width / (arb.pi() * z)
    answer += (c*z).log() * mass * (2*mass_below + mass)
    mass_below += mass
assert answer < arb(2).log()
print(answer)  # [0.688 +/- 2.78e-4]
~~~

In the weak topology for laws of uniformly bounded first moment, the maximum-log functional is upper semicontinuous. Truncate the kernel from below, use weak product convergence, and control its positive tail uniformly by the first moment. Consequently the word-line test covers a neighborhood of this unique zero-energy law with fixed slack. Outside that neighborhood every feasible law at \(c_*\) has negative energy, as required by the complementary scalar test. The estimate concerns a determinant-normalized trace range in rank one. [Algorithmic word-line criterion](PROJECTIVE_RATIO_NORM_DESCENT.md#a-bound-using-only-the-hermitian-values-and-the-parent-determinant)
