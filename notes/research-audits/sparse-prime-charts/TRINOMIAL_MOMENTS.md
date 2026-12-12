# Eight moments force the trinomial norm below the chart threshold

Let $n$ be dyadic and $f=1+s\zeta^a+t\zeta^b$ with $s,t\in\{-1,1\}$ and $0<a<b<n$, where $\zeta$ has order $2n$. If
$$
 ua+vb\not\equiv0\pmod n
 \quad\text{whenever }0<\max(|u|,|v|,|u+v|)\le8,
$$
then $|Nf|^{2/n}<1.992$. Only $O(n)$ ordered support pairs modulo $n$ fail this condition. A fixed nonzero $(u,v)$ has $n\gcd(n,u,v)$ solutions. The bound includes every sign choice.

On the two-dimensional unit torus put $T=|1+U+V|^2$. Its moments are
$$m_j=\operatorname{CT} T^j=\sum_{i=0}^j\binom ji^2\binom{2i}i.$$
Indeed the constant term is the sum of squares of the multinomial coefficients of $(1+U+V)^j$. The exponent pairs of $T^j$ obey $\max(|u|,|v|,|u+v|)\le j$. The average of $\zeta^{k(ua+vb)}$ over odd $k\bmod 2n$ is zero unless $n\mid ua+vb$. The written condition therefore identifies the first eight moments of the positive conjugate values $|f(\zeta^k)|^2$ with $m_j$. The signs only change coefficients at nonzero frequencies.

Use the degree-eight Hermite interpolant $H$ of $\log z$ on $(0,9]$, with values and first derivatives at $1/2,2,9/2,8$ and the value at $9$. The interpolation remainder is the positive ninth derivative of the logarithm at some intermediate point divided by $9!$, multiplied by $(z-9)\prod_{a\in\{1/2,2,9/2,8\}}(z-a)^2$. Thus $\log z\le H(z)$. The average of $H$ is determined by the first eight moments. Exact interpolation gives
$$
 \operatorname{CT} H(T)=\frac{62606149}{334553625}\log2+
 \frac{2218711}{4956350}\log3+\frac{608033}{8996400}<\log(1.992).
$$
This proves the norm bound. The replay obtains the coefficients by solving the nine rational monomial quadrature equations for the five values and four derivatives, then encloses the logarithms using the rational atanh series. [Exact certificate](../../../code/research-audits/sparse-prime-charts/trinomial_gate.py)

Seven moment identities and the support interval $[0,9]$ do not alone force a geometric mean below two. At the eight nodes $(60,61,247,248,567,568,828,829)/100$, the unique rational weights matching $m_0,\ldots,m_7$ are all positive, and their weighted geometric mean exceeds $2.005$. The executable checks all equations, positivity and the strict logarithmic inequality. This comparison measure concerns the moment information alone.

For the ordinary truncated logarithm, put $S_k=\sum_{j=1}^k \operatorname{CT}(1-T/9)^j/j$. The pointwise series gives $\log T\le\log9-\sum_{j=1}^k(1-T/9)^j/j$. The exact moment calculation certifies that $36$ is the first order with $9\exp(-S_k)<2$. Orders $36,40,41$ give bounds $1.99993,1.991,1.99$, respectively. A degree-nine Hermite interpolant also gives $1.985$ using double nodes $1/2,2,4,6,8$.

The replay directly checks the specialized moments and computes the norm by an independent exact integer resultant. All four signs at $(n,a,b)=(128,1,28)$ pass the eight-frequency test, giving geometric means between $1.907$ and $1.913$. At $(512,1,2)$ the failing signed example $1+X-X^2$ has geometric mean between $2.618$ and $2.619$. The bound distinguishes actual trinomial behavior even at finite degrees.
