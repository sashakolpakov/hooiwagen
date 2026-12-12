# A rational interval certificate in every dyadic degree

Let $n\ge2$ be a power of two, let $J$ be the negacyclic shift on $\mathbb Z^n$, and put $G=AI-B(J+J^{\mathsf T})$ with rational $B>0$ and $2\cos(\pi/n)<a=A/B<2$. Define $\Psi_n(X)=2T_{n/2}(X/2)$, where $T_j$ is the Chebyshev polynomial. The following test uses rational arithmetic, including at $n=2,4$:

$$
\Psi_n(a)>0,\qquad \Psi_n(a)^4>2^{\,4-n/2}.
$$

**Theorem.** If the test passes, the complete nonzero ball $x^{\mathsf T}Gx\le2B$ consists of the signed negacyclic rotations of intervals of ones of lengths $1,\ldots,n-1$. The squared minimum is $2B+(A-2B)(n-1)$ and exactly $2n$ vectors attain it. The test is sufficient and makes no assertion on failure. This extends the [earlier finite certificate](CRITICAL_BAND_EXACT_FOLD_AUDIT.md#a-finite-rational-certificate-for-the-complete-interval-ball) to every dyadic degree.

Write $D=I-J$, $y=Dx$, $\theta=2-a$, and $\lambda_j=2-2\cos(\pi j/n)$. The physical difference words are $D\mathbb Z^n$. Their coefficient sum is even and $D$ is invertible over $\mathbb Q$. Thus $t=\|y\|^2$ is a positive even integer for $x\ne0$. Moreover

$$
q(x)/B=t-\theta\|x\|^2,\qquad \|x\|_\infty\le\tfrac12\|y\|_1\le t/2,
$$

because $D^{-1}=(I+J+\cdots+J^{n-1})/2$. If $t=2$, $y$ has two signed unit entries at distinct sites. Up to signed rotation it has the form $(I-J^k)e_0$ for $0<k<2n$, $k\ne n$. Dividing by $D$ gives a proper interval, allowing cancellation when $k>n$. Conversely every signed rotation of an interval of length $1\le k<n$ has $t=2$, and its squared cost is $2B+(A-2B)k$. This decreases strictly with $k$ and is always below $2B$. The longest interval has $n$ distinct locations of its one zero and two signs, giving $2n$ minimizers. The interval conclusion concerns the original word $x$. Its difference $y$ generally consists of two separated jumps.

## Degrees at least 32

Set $d=n/4$. In the cyclotomic power basis put $h=(a-\zeta-\zeta^{-1})/(2-\zeta-\zeta^{-1})$. Its eigenvalues are $h_j=1-\theta/\lambda_j\in(0,1)$ at the odd Fourier indices, and $q_h(y)=q(x)/B$. The relative norm $W=N_{K_n/K_d}(h)$ is the product of the four eigenvalues over each shorter-field embedding. This product is no larger than each factor, so the four interleaved blocks satisfy $\sum_b q_W(y_b)\le q_h(y)$. Each nonzero integral block $z$ has $q_W(z)\ge g_W$ by arithmetic-geometric mean and $|N_{K_d/\mathbb Q}(z)|\ge1$. The determinant identity gives $g_W=(\Psi_n(a)/2)^{8/n}$. Indeed $\det h=\Psi_n(a)^2/4$ by the paired embeddings and $\Psi_n(2)=2$. The norm to $K_d$ has the same absolute determinant. The rational test above gives $g_W>1/2$. Thus at least one block of every word through the cap is zero. [Relative-norm identity](CRITICAL_BAND_EXACT_FOLD_AUDIT.md#the-exact-child-remains-in-the-same-rational-family)

Let $f$ be the orthogonal projection of $y$ onto the first Fourier pair, and put $e=y-f$. The cap gives

$$
\|e\|^2\le C_n=2/(1-\lambda_1/\lambda_3)\le16/7 .
$$

Indeed $\theta<\lambda_1$ and all nonfirst eigenvalues of $h$ are at least $1-\lambda_1/\lambda_3$. The triple-angle identity gives $\lambda_3/\lambda_1=(3-4\sin^2(\pi/(2n)))^2>8$ for $n\ge8$. Every interleaved block contains exactly one quarter of $\|f\|^2$, since its restricted first harmonic is an orthogonal Fourier pair. On a zero block $f_b=-e_b$, hence $\|f\|^2\le4C_n$ and $t\le5C_n<12$. Evenness now gives $t\le10$.

The unitary Fourier transform gives $\|f\|^2=2|\widehat y_1|^2\le2\|y\|_1^2/n\le2t^2/n$. If $4\le t\le10$ and $n\ge32$, concavity on this interval yields

$$
\|e\|^2\ge t-2t^2/n\ge
\min\{4-32/32,\ 10-200/32\}=3>16/7 .
$$

Therefore $t=2$.

## Exact small-degree checks

On $[\beta_1,2]$, where $\beta_1=2\cos(\pi/n)$ is its largest root, $\Psi_n$ is strictly increasing. All the polynomial evaluations below follow by iterating $F_1(z)=z$, $F_{2j}(z)=F_j(z)^2-2$, up to $\Psi_n=F_{n/2}$. To verify an upper bound $\beta_1<b<2$, it suffices to have $\Psi_n(b)>0$ and $b$ larger than the second root $\beta_3$. At $n=8,16$ we have $\beta_3\le2-36/n^2$ by the linear lower bound on sine.

* **Degree 16.** The gate gives $\Psi_{16}(a)>1/2$. We have
  $$
  \Psi_{16}(71/36)=1318771165249/2821109907456<1/2,\quad
  \Psi_{16}(53/27)=16271184799/282429536481>0.
  $$
  The first comparison and monotonicity, or $71/36<\beta_1$ directly, give $\theta<1/36$. The second gives $\beta_1<53/27$ and so $\lambda_1>1/27$. Therefore $q(x)/B\ge(1-\theta/\lambda_1)t>t/4$, and the cap implies $t<8$. For $t=4,6$ the bound $\|x\|_\infty\le t/2$ gives $q(x)/B> t-t^2/9$, whose right-hand side is respectively $20/9$ and $2$. Thus only $t=2$ remains.
* **Degree 8.** The gate gives $\Psi_8(a)>1$. The evaluations $\Psi_8(27/14)=36737/38416<1$ and $\Psi_8(37/20)=3761/160000>0$ give $\theta<1/14$ and $\lambda_1>3/20$. Hence $\theta/\lambda_1<10/21<1/2$. No $t\ge4$ can meet the cap.
* **Degree 4.** Here $\Psi_4(X)=X^2-2$ and the gate gives $\Psi_4(a)>\sqrt2$. Since $\Psi_4(11/6)=49/36<\sqrt2$, we have $\theta<1/6$. Also $\lambda_1=2-\sqrt2>1/2$, hence $\theta/\lambda_1<1/2$. Again $t\ge4$ is excluded.
* **Degree 2.** We have $J+J^{\mathsf T}=0$, $\Psi_2(a)=a$, and $a^4>8$ implies $1<a<2$. The ball of $A\|x\|^2$ through $2B$ consists of zero and the four signed coordinate units, all of interval length one.
