This is an independently audited mathematical proof of a polynomial-size,
polynomial-bit odd-covector pool for promised primitive instances. The
uniform strip estimate, constants and VC argument passed three independent
reviews. The [sampler bridge](GAUSSIAN_POOL_SAMPLER.md) constructs the pool
in quasipolynomial quantum time at fixed ring rank and has also passed
independent review. These are mathematical proofs, not new Lean theorems
or a full exact-SVP algorithm. Quantitative SOS degree, conditioning and
certificate-finding bounds remain open.

Let \(L\) be the input integral Euclidean lattice of dimension \(D\ge2\),
\(K=(1-J)L\), \(C=\delta+K\ne K\), with \(2L\subseteq K\),
and \(\lambda_1(K)^2>B\ge1\). Assume explicitly
\(\lambda_1(L)^2>B/2\). For the ring application this follows from
quarter-turn shortening when \(n\ge2\); the conductor-two case
\(n=1\) has fixed integer dimension at fixed rank and is handled
classically in the main reduction. Set

\[
M=K+\mathbb Z\delta=K\sqcup C,
\qquad
\mathcal D_C=\{\ell\in L^*:\ell(K)\subseteq2\mathbb Z,
                                      \ell(\delta)\text{ odd}\}.
\]

For any \(\ell_0\in\mathcal D_C\),
\(\mathcal D_C=\ell_0+2M^*\). Indeed the difference is even on
\(M\), and \(2M^*\subseteq L^*\) since \(2L\subseteq M\).
Thus this is one shifted dual lattice, not a mixture requiring separate
normalization of its parity classes. It is symmetric under negation.

Write \(\rho_s(y)=e^{-\pi\|y\|^2/s^2}\), and let
\(\ell\sim D_{\mathcal D_C,s}\). Put

\[
a=2^{30}(D+1)^8,\qquad s=a/\sqrt B,
\qquad p_*=[10^6a(1+\sqrt{\log a})]^{-1}.
\tag{1}
\]

The uniform-strip conclusion is: if \(C\cap\{q\le B\}\)
is empty, then every real \(x\) with \(q(x)\le B\) satisfies

\[
\boxed{\Pr[|\ell(x)|<1]\ge p_*.}
\tag{2}
\]

All bounds use the physical Euclidean norm, so arbitrary integral
bases and nonfree modules remain in scope. Fixed ring rank is not
needed for this geometric probability statement; it can matter in
implementing its sampler and the remaining SOS optimization.

**Voronoi comparison.** Let \(\Gamma+c\) have dimension \(d\ge1\)
and covering radius at most \(R\), uniformly over its shifts. Let
\(Y\) be the continuous Gaussian with density
\(f_s(y)=s^{-d}e^{-\pi\|y\|^2/s^2}\), and round it to the nearest
point of \(\Gamma+c\). If \(t=R\sqrt d/s\le1/100\), the rounded
law and \(D_{\Gamma+c,s}\) differ in total variation by at most
\(5t\). Their partition normalization also satisfies

\[
\left|\frac{\det\Gamma}{s^d}\rho_s(\Gamma+c)-1\right|\le5t.
\tag{3}
\]

For proof, let \(T(y)\) be nearest-coset rounding and
\(g(y)=f_s(T(y))\), constant on its Voronoi cells, whose common
volume is \(\det\Gamma\). Then \(g/\int g\) induces the discrete
Gaussian, whereas \(f_s\) induces the rounded continuous Gaussian.
The total-variation distance is at most \(\|g-f_s\|_1\). Pointwise,

\[
|g(y)-f_s(y)|\le f_s(y)
\left(e^{(2\pi R\|y\|+\pi R^2)/s^2}-1\right).
\]

Choose \(\eta=R/(s\sqrt d)\le1/2\). Young's inequality and exact
Gaussian integration give

\[
\|g-f_s\|_1
\le e^{\pi R^2/s^2+\pi R^2/(\eta s^2)}(1-\eta)^{-d/2}-1
\le e^{(\pi+1)t+\pi t^2}-1\le5t.
\]

Also \(|\int g-1|\le\|g-f_s\|_1\), proving (3). Maximal
coupling of the rounded lattice-point indices gives a coupling
\((X,Y)\), with \(X\) discrete Gaussian, satisfying
\(\|X-Y\|\le R\) except with probability \(5t\). No efficient
nearest-point algorithm is assumed: rounding is used only in this
measure argument. Dimension zero is immediate.

We use the standard Euclidean transference bound
\(\mu(\Gamma)\lambda_1(\Gamma^*)\le d/2\), from
[Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125).
Only a polynomial bound would be needed below.

**A positive Fourier minorant.** Define

\[
\psi(t)=(1-t^2)(\sin t/t)^4,\qquad\psi(0)=1.
\]

Then \(\psi\le1_{(-1,1)}\). For Fourier convention
\(\widehat f(\xi)=\int f(t)e^{-2\pi i\xi t}\,dt\), put

\[
\mathcal B(z)=
\begin{cases}
(4-6z^2+3|z|^3)/6,&|z|\le1,\\
(2-|z|)^3/6,&1\le|z|\le2,\\
0,&|z|>2.
\end{cases}
\]

The fourfold convolution of the unit interval gives

\[
\widehat\psi(\xi)
=\pi\left(\mathcal B(\pi\xi)+\frac14\mathcal B''(\pi\xi)\right)
\ge0,\qquad
\operatorname{supp}\widehat\psi\subseteq[-2/\pi,2/\pi].
\tag{4}
\]

For \(0\le z\le1\), the bracket is
\((2+9z-12z^2+6z^3)/12\), increasing from \(1/6\); for
\(1\le z\le2\), it is
\((2-z)(2(2-z)^2+3)/12\). Thus (4) and
\(\widehat\psi\ge\pi/6\) on \(|\xi|\le1/\pi\) are explicit
polynomial identities. Also \(\int\widehat\psi=\psi(0)=1\).

**Poisson formula.** For \(v\in M\), set
\(\chi(v)=(-1)^{\ell_0(v)}\): this is plus on \(K\) and minus
on \(C\). Poisson summation yields

\[
\mathbb E\psi(\ell(x))=
\frac{\displaystyle\int\widehat\psi(\xi)
 \sum_{v\in M}\chi(v)
 e^{-\pi s^2\|v/2-\xi x\|^2}\,d\xi}
 {\displaystyle\sum_{v\in M}\chi(v)e^{-\pi s^2\|v\|^2/4}}.
\tag{5}
\]

The denominator is positive, since it is a positive multiple of the
Gaussian partition function. To bound it above, let
\(d_0=\sqrt{B/2}<\lambda_1(M)\). Balls of radius \(d_0/2\)
about distinct lattice points are disjoint, so the number of points in
the shell \(jd_0\le\|v\|<(j+1)d_0\) is at most
\((2j+3)^D\). For \(j\ge1\), \(2j+3\le5^j\), and hence

\[
\sum_{v\in M\setminus\{0\}}e^{-\pi s^2\|v\|^2/4}
\le\sum_{j\ge1}(2j+3)^D e^{-\pi a^2j^2/8}
\le2e^{-\pi a^2/16}<1/2.
\]

Dropping the character signs therefore bounds the denominator by
\(3/2<2\). In a NO instance there is
the stronger bound \(\lambda_1(M)^2>B\), since \(M=K\sqcup C\).
The numerator's zero-vector term is at least

\[
\int_{|\xi|\le1/(\pi a)}\frac\pi6
 e^{-\pi s^2\xi^2\|x\|^2}\,d\xi
\ge\frac{e^{-1/\pi}}{3a}>\frac1{6a}.
\tag{6}
\]

All other \(K\)-terms are nonnegative. It remains to control the
negative \(C\)-terms, or handle a nearby negative period directly.

**Far case.** Set \(\Delta=4\sqrt{\log a}/s\), and suppose

\[
\operatorname{dist}\left(C,\{2\xi x:|\xi|\le2/\pi\}\right)
\ge\Delta.
\]

For every center \(z\), at most one point of \(C\) lies within
\(\sqrt B/2\): distinct points differ by a nonzero point of \(K\).
Packing the remaining annuli gives, whenever
\(\operatorname{dist}(C,z)\ge\Delta\),

\[
\sum_{v\in C}e^{-\pi(s/2)^2\|v-z\|^2}
\le e^{-\pi s^2\Delta^2/4}
   +\sum_{j\ge1}(j+2)^D e^{-\pi a^2j^2/16}
\le a^{-4\pi}+2e^{-\pi a^2/32}.
\tag{7}
\]

The last inequality follows from \(j+2\le3^j\) and (1). Since
\(\widehat\psi\ge0\) has integral one, (7) bounds all negative
terms in (5) by less than \(1/(12a)\). Equations (5)--(6) imply
\(\Pr[|\ell(x)|<1]\ge1/(24a)\), stronger than (2).

**Near case.** Otherwise some \(v\in C\) lies within \(\Delta\)
of that segment. Since \(\|x\|\le\sqrt B\),

\[
B< m=\|v\|^2
\le(4/\pi+4\sqrt{\log a}/a)^2B<1.69B.
\tag{8}
\]

This \(v\) is primitive in \(M\): dividing a nonprimitive vector
by an integer at least two would give a nonzero \(M\)-vector of
squared norm below \(B\). Choose its sign so that

\[
x=t v+w,\qquad w\perp v,\quad0\le t<1,
\quad\|w\|\le2\Delta.
\tag{9}
\]

For any nonzero projected vector in \(P_{v^\perp}M\), subtract
the nearest integer multiple of \(v\). The resulting nonzero
\(M\)-vector has squared norm at most \(m/4\) plus the projected
squared norm. Hence

\[
\lambda_1(P_{v^\perp}M)^2>B-m/4>B/2.
\]

The lattice
\(\Gamma_v=2(M^*\cap v^\perp)\) has dual
\(\tfrac12P_{v^\perp}M\); transference bounds its covering radius
by \(R_v\le4D/\sqrt B\). Its dimension is \(d=D-1\).

Primitivity makes \(\ell(v)\) range over all odd integers in
\(\mathcal D_C\). The fiber at \(j\) has orthogonal component
in a coset of \(\Gamma_v\), with Gaussian weight
\(e^{-\pi j^2/(s^2m)}\rho_s(\Gamma_v+c_j)\). Equation (3) is
uniform in \(c_j\), and
\(\sum_{j\in\mathbb Z}e^{-\pi j^2/u^2}\le1+u\). Using
\(a\le s\sqrt m\le1.3a\) therefore gives

\[
\Pr[\ell(v)=1]\ge\frac1{100a}.
\tag{10}
\]

Conditional on that fiber, couple its orthogonal Gaussian \(X\)
to a continuous Gaussian \(Y\) by the Voronoi lemma. The failure
probability is at most
\(5R_v\sqrt d/s\le20D^{3/2}/a\); otherwise
\(\|X-Y\|\le R_v\). If \(w=0\), the entire fiber succeeds
by \(0\le t<1\). If \(w\ne0\), then

\[
Z=\langle Y,w\rangle\sim N(0,\sigma_w^2),\qquad
\sigma_w=\frac{s\|w\|}{\sqrt{2\pi}}
\le4\sqrt{\log a}.
\]

Put \(b=\min(1/2,\sigma_w/2)\). Elementary Gaussian integration
gives \(\Pr[-b<Z<-b/2]\ge1/[20(1+\sigma_w)]\).
The rounding error is at most
\(R_v\|w\|=(R_v/s)\sqrt{2\pi}\sigma_w\le b/4\), by (1).
On this event

\[
-1<t-5b/4<\ell(x)<t-b/4<1.
\]

Subtracting the coupling failure leaves conditional success at least
\(1/[200(1+\sqrt{\log a})]\). Together with (10), this is
stronger than (2). Crucially, this argument never divides by the
possibly tiny margin \(1-t\).

**Finite pool.** On the covector probability space consider ranges
\(R_x=\{\ell:|\ell(x)|<1\}\). Each is an intersection of two
halfspaces, so the VC dimension is \(O(D)\). The standard
[epsilon-net theorem](https://doi.org/10.1007/BF02187876) implies that

\[
N=O\left(\frac D{p_*}\log\frac1{p_*}
       +\frac1{p_*}\log\frac1\delta\right)
\tag{11}
\]

independent samples hit every range of measure at least \(p_*\)
with probability at least \(1-\delta\). This is polynomial in
\(D\) and \(\log(1/\delta)\). In a NO instance (2) ensures that
the resulting pool excludes **every real point** in \(\{q\le B\}\).
In a YES instance every integral \(v\in C\) automatically satisfies
all sampled odd inequalities; sampling never excludes such a point.
No metric net or energy-margin factor depending on numerical \(B\)
is required.

There is also a polynomial coefficient-bit bound. For
\(\Lambda=2M^*\), one has \(\Lambda^*=\tfrac12M\), so
transference and \(\lambda_1(M)>\sqrt{B/2}\) give

\[
\mu(\Lambda)\le\frac{D}{2\lambda_1(\Lambda^*)}
=\frac D{\lambda_1(M)}
<\frac{\sqrt2D}{\sqrt B}<\frac{2D}{\sqrt B}.
\]

Thus (3) applies uniformly to **every** shift of \(\Lambda\), with
error at most \(10D^{3/2}/a<1/3\). The ratio of any two shifted
partition functions is consequently at most two. Completing the square
then gives, for every physical vector \(u\),

\[
\mathbb E e^{\langle u,\ell\rangle}
\le2e^{s^2\|u\|^2/(4\pi)}.
\]

For the input basis vector \(b_j\),
\(\ell_j=\ell(b_j)\in\mathbb Z\), so
\(\Pr[|\ell_j|>s\sqrt{G_{jj}}T]\le4e^{-\pi T^2}\).
A union bound over \(ND\) coefficients gives polynomial bit length
in the input and \(\log(N/\delta)\), since \(B\ge1\) and
\(a\) is polynomial in \(D\). Thus arbitrarily skew input bases
do not create an uncounted coefficient-height assumption.

This closes the quantitative finite-pool size and height obligation in
[TENSOR_CERTIFICATE_ROUTE.md](TENSOR_CERTIFICATE_ROUTE.md). The
[independently reviewed sampler bridge](GAUSSIAN_POOL_SAMPLER.md)
matches the released shifted-Gaussian theorem's targets and widths and
uses one draw followed by a coefficient cutoff with fallback; its
statistical error is explicitly controlled. Consequently the finite
pool is constructible in quasipolynomial quantum time at fixed rank.
This does **not** prove a low-degree SOS certificate, an SDP
conditioning/bit bound, or a quasipolynomial algorithm for solving the
resulting real polynomial feasibility problem. Those are the remaining
quantitative obligations, and the full exact-SVP target remains open.
