# An explicit stability margin above the optimized Laguerre trace constant

For a probability measure $\mu$ on $(0,\infty)$ write
\[
 L(\mu)=\int\log x\,d\mu,\qquad
 E(\mu)=\iint\log|x-y|\,d\mu(x)d\mu(y),\qquad
 M(\mu)=\iint\log\max(x,y)\,d\mu(x)d\mu(y).
\]
Both double integrals use independent draws. At the rational cap
$C=1.733615$, every law of mean at most $C$ with $L(\mu)\ge0$ satisfies
\[
 \boxed{\qquad E(\mu)<-10^{-8}
          \quad\text{or}\quad M(\mu)<\log 2-1/2500.\qquad}       \tag{1}
\]
The maximum of the previous one-parameter trace threshold is between
$1.73361051698$ and $1.73361051699$. Thus this cap exceeds that maximum by more than $4.483\cdot10^{-6}$. The conclusion is a quantitative disjunction for limiting laws. A uniform decoder also requires a finite, effective choice of auxiliary metrics and a transfer from limiting laws to algebraic inputs. [Original parameter optimization](research-audits/original-target-2026-12-05/continuation/TRACE_CONSTANT_PARAMETER_AUDIT.md) · [Exact numerical certificate](../code/experiments/marchenko_pastur_max_log.py)

## Variational estimate

Use the notation
\[
 \ell(u)=\frac{1+(1-u)\log(1+u)+u^2\log(u)/(1+u)}2,\quad
 c_*=\exp(\ell(u_*)),\quad y=(1+u_*)^{-1},\quad
 s=\sqrt y,\quad \lambda=(1+u_*)/c_* ,
\]
where $u_*$ maximizes $\ell$ on $(0,\infty)$. Let $\rho$ be the law of
$x=c_*(1+y-2s\cos\theta)$ with measure
$2\sin^2\theta\,d\theta/[\pi(1+y-2s\cos\theta)]$ on $[0,\pi]$.
It has mean $c_*$. For any law in the hypotheses with $E(\mu)>-\infty$, put
$\sigma=\mu-\rho$ and $D=-\iint\log|x-y|\,d\sigma(x)d\sigma(y)$. We will use
\[
             D+E(\mu)\ \le\ \lambda(C-c_*).                     \tag{2}
\]
Here is a direct verification of the variational identity and its constant. For this paragraph put $u=u_*$ and $c=c_*$. The Poisson kernel expansion on the circle gives
\[
 m_1=\int\cos\theta\,d\rho=s/2,\qquad
 m_j=\int\cos(j\theta)\,d\rho=-(1-y)s^{j-2}/2\quad(j\ge2).
\]
Indeed the density in $\theta$ is $(1-\cos2\theta)/[\pi(1-2s\cos\theta+s^2)]$.
The Fourier series of $\log|2\sin(t/2)|$ then gives, on the support,
\[
 U(x_\theta):=\int\log|x_\theta-z|\,d\rho(z)
       =\log(cs)-2\sum_{j\ge1}m_j\cos(j\theta)/j .
\]
The initial kernel expansion can be Abel-regularized. The logarithmic singularities are integrable against the bounded angular density and the integrated series converges absolutely. Also
$\log x_\theta=\log c-2\sum_{j\ge1}s^j\cos(j\theta)/j$.
Consequently $2U(x)-\lambda x+u\log x$ is constant on the support, by cancellation of all positive Fourier modes. Outside the support this function has strictly negative second derivative. Its derivative approaches zero at either endpoint: the density in the $x$ variable vanishes there as the square root of the distance, so the one-sided derivatives of $U$ agree. For example, at the left endpoint the difference quotient on the interior strip of length $2h$ has integral $O(\sqrt h)$ after scaling by $h$. On the rest it is dominated by twice the reciprocal distance to the endpoint, an integrable function. The exterior derivative has the same limit. Thus the potential is bounded above by its support value everywhere on the positive line.

Integrating the two series also gives
\[
 \begin{split}
 L(\rho)&=\log c-1-u\log(1-y),\\
 E(\rho)&=\log(cs)-y/2+(u^2/2)\bigl(\log(1-y)+y\bigr).
 \end{split}
\]
In particular $E(\rho)+uL(\rho)=0$ by the formula for $\ell(u)$. This cancellation holds for every $u>0$ at $c=\exp(\ell(u))$. Integrating the potential inequality against $\mu-\rho$ now gives
\[
 D+E(\mu)\le E(\rho)+\lambda\left(\int x\,d\mu-c\right)
                         -u\bigl(L(\mu)-L(\rho)\bigr)
              \le\lambda(C-c).
\]
Finite mean controls positive logarithmic tails. The cross energy with $\rho$ is finite because its density is bounded and compactly supported away from zero.

## Radial symmetrization and the exterior potential

Write $u=u_*$ and let $Q(x)=q-2U(x)+\lambda x-u\log x$, where $q$ is the constant value of $2U(x)-\lambda x+u\log x$ on the support of $\rho$. Thus $Q=0$ there and $Q\ge0$ elsewhere. Retaining the remainder in (2) gives the identity
\[
 D+E(\mu)+\int Q\,d\mu
    =\lambda\left(\int x\,d\mu-c_*\right)-uL(\mu).
                                                               \tag{3}
\]
This follows by expanding $D$ and using $q=2E(\rho)-\lambda c_*+uL(\rho)$ and $E(\rho)+uL(\rho)=0$.

Let $a=c_*(1-s)^2$ and $b=c_*(1+s)^2$ be the support endpoints. For $x>b$,
\[
 Q'(x)=\lambda\,\frac{\sqrt{(x-a)(x-b)}}x .
\]
To verify this, put $p=x-c_*(1+y)$ and $q_1=2c_*s$. Partial fractions in $d=1+y-2s\cos\theta$ give $[d(x-c_*d)]^{-1}=[d^{-1}+c_*(x-c_*d)^{-1}]/x$.
Using $\int_0^\pi\sin^2\theta/(p+q_1\cos\theta)\,d\theta=\pi(p-\sqrt{p^2-q_1^2})/q_1^2$ gives $2xU'(x)=\lambda x-u-\lambda\sqrt{(x-a)(x-b)}$. The numerical enclosures $b<6.2$ and $\lambda>0.75$ therefore imply $Q'(x)\ge\lambda(x-b)/x>2/x$ for $x\ge9$. In particular
\[
                    2\log^+(x/9)\le Q(x).
\]

On positive radii write $K(x,y)=\log\max(x,y)$. Distributing each radius uniformly over its circle in the complex plane turns the logarithmic kernel into $K$ by the circle mean of $\log|x-ye^{it}|$. On signed measures of mass zero put $\langle\alpha,\beta\rangle_{\rm rad}=-\iint K\,d\alpha\,d\beta$. This form is positive semidefinite. Indeed, in log-radius variables the linear terms in $\max(v,w)=(v+w+|v-w|)/2$ cancel. The resulting inner product is the integral of the product of the two cumulative signed distributions, as follows by writing $|v-w|$ as the integral of squared differences of threshold indicators. Finite absolute logarithmic moment suffices here.

Moreover $D_{\rm rad}=\langle\sigma,\sigma\rangle_{\rm rad}\le D$. For a direct proof on the line put $v=\log x,w=\log y$ and expand
\[
 K(x,y)-\log|x-y|=-\log(1-e^{-|v-w|})
                  =\sum_{j\ge1}e^{-j|v-w|}/j .
\]
Each term has nonnegative quadratic form, since the Fourier transform of $e^{-j|v|}$ is $2j/(j^2+t^2)$. The series is integrable against $(\mu+\rho)^{\otimes2}$ when $E(\mu)$ is finite, by the absolute logarithmic moment and energy bounds above. Integration against $\sigma^{\otimes2}$ gives $D-D_{\rm rad}\ge0$.

For any $R>b$ the mass-zero test $\eta=\rho-\delta_R$, where $\delta_R$ is unit mass at radius $R$, satisfies $\langle\eta,\eta\rangle_{\rm rad}=\log R-M(\rho)$. Expansion and radial Cauchy--Schwarz give
\[
 \begin{split}
 M(\mu)&=M(\rho)-2\langle\sigma,\eta\rangle_{\rm rad}-D_{\rm rad}
                   +2\int\log^+(x/R)\,d\mu(x)\\
 &\le M(\rho)+2\sqrt{D\bigl(\log R-M(\rho)\bigr)}
                   +2\int\log^+(x/R)\,d\mu(x).
 \end{split}                                                     \tag{4}
\]
At $R=9$, the final term is at most $\int Q\,d\mu$. If $E(\mu)\ge-10^{-8}$, (3) gives $D+\int Q\,d\mu\le S=\lambda(C-c_*)+10^{-8}$. Thus
\[
 M(\mu)\le M(\rho)+2\sqrt{S\bigl(\log9-M(\rho)\bigr)}+S.
                                                               \tag{5}
\]
With $0.6879<M(\rho)<0.6881$, $\lambda<0.76$, and $c_*>1.73361051698$, the right hand side is below $\log2-1/2500$ at $C=1.733615$. If $E(\mu)=-\infty$ the first alternative holds directly. This proves (1).

There is also a bound without evaluating the exterior potential. For $R=4096$ the last term in (4) is at most $2C/(eR)$ by $\log^+t\le t/e$. At $C=1.733611$, $E(\mu)\ge-10^{-8}$ gives $D<5\cdot10^{-7}$ by (2), and this version of (4) gives $M(\mu)<\log2-1/1250$.

## An independent Fourier estimate at a smaller cap

The interval certificate below gives $\operatorname{supp}\rho\subset[a,7]$ with $a=1/50$, and $M(\rho)<0.6881$. Set $R=2000$, let $P(x)=\min(R,\max(a,x))$, and write $K(x,y)=\log\max(P(x),P(y))$. The clipped kernel has nonpositive quadratic form on mass-zero measures. Indeed in variables $v=\log P(x),w=\log P(y)$ it is $(v+w+|v-w|)/2$. For a signed measure $\sigma$ of mass zero the resulting quadratic form is $-\int F(t)^2dt$, where $F$ is the cumulative distribution function of the pushforward signed measure. This follows by writing $|v-w|$ as the integral of the squared difference of two threshold indicators.

Define the compactly supported even function on the real line
\[
 \varphi(x)=\int K(|x|,z)\,d\rho(z)-\log R .
\]
The linearized kernel estimate is $\iint K\,d\mu\,d\mu\le M(\rho)+2\int\varphi\,d\sigma$. For $0<x<R$ one has $|\varphi(x)|\le\log(R/x)$, and the derivative on $(a,R)$ equals $\rho((0,x])/x$. The derivative vanishes off the two intervals determined by evenness. Therefore
\[
                  \|\varphi\|_2\le2\sqrt R,\qquad
                  \|\varphi'\|_2\le\sqrt{2/a}=10 .
\]
With $\widehat f(t)=\int e^{-itx}f(x)\,dx$, the logarithmic energy of a mass-zero measure is $D=\int_0^\infty|\widehat\sigma(t)|^2\,dt/t$. This follows by inserting $e^{-\epsilon t}$ in the Fourier integral and using the kernel $-\tfrac12\log(\epsilon^2+(x-y)^2)$, up to an additive constant that integrates to zero. Finite first moment controls the integral at zero and the finite energies justify the limit on the measure side. Fourier inversion, Cauchy--Schwarz and Plancherel yield
\[
 \left|\int\varphi\,d\sigma\right|
 \le \frac{\sqrt D}{\pi}
       \left(\int_0^\infty t|\widehat\varphi(t)|^2dt\right)^{1/2}
 \le \sqrt{\|\varphi\|_2\,\|\varphi'\|_2/\pi}\,\sqrt D .
\]
In particular twice this bound is less than $34\sqrt D$ for $D>0$. Clipping at $a$ increases the kernel. Restoring the upper tail costs at most $2\int\log^+(x/R)\,d\mu\le2C/(eR)$, since $\log^+z\le z/e$. This proves
\[
                     M(\mu)\le0.6881+34\sqrt D+\frac{2C}{eR}.    \tag{6}
\]
For the smaller cap $C=1.7336105175$, if $E(\mu)\ge-10^{-9}$, equation (2) and $\lambda<1$ give $D<1.52\cdot10^{-9}$. The right side of (6), even on replacing $2C$ by $4$, is below $\log 2-1/500$.

## Reproducing the constants

The Arb replay checks opposite signs of $\ell'$ at the rationals
$0.31448086940763459$ and $0.31448086940763460$. Uniqueness follows from $\ell''(u)=\log u/(1+u)^3$ and the endpoint derivatives. The code bounds $c_*$ and the support endpoints on the full interval rather than substituting its midpoint.

Partition $[0,\pi]$ into $2^{19}$ equal cells. For each cell $j$, evaluate the density times the width in ball arithmetic to enclose its true mass $p_j$. The increasing function $x_\theta$ places the maximum of two independent draws in cell $j$ with probability $p_j(p_j+2\sum_{i<j}p_i)$. Multiply this interval by the enclosure of $\log x_\theta$ on the same cell and sum. This gives $0.6879719657<M(\rho)<0.6880398527$. The replay uses 100-bit outward-rounded arithmetic and verifies the stated bounds in (4), (5) and (6). [Run the certificate with python-flint](../code/experiments/marchenko_pastur_max_log.py)
