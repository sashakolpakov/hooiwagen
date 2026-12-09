# A prescribed rational gap on two coefficient tracks

Alexander Kolpakov

Let \(I\) be a unary marked lattice of dyadic degree \(m\ge2\), with integral positive squared norm \(q\) and a written incumbent of grade \(U\). For any rational \(0<\epsilon<\min(1,1/U)\), unrestricted shortest-vector search reduces to at most \(m/2\) searches in degree \(N=4m\) of the form
\[
  y-H_jx=Q/\pi\pmod {QR_N},\qquad
  R_N=\mathbb Z[S],\quad S=\zeta_{2N},\quad \pi=1-S .
\]
Both tracks have the ordinary squared coefficient norm. The modulus \(Q\) is dyadic, each \(H_j\) is a unit, and all \(H_j\) have the same reduction modulo \(Q/2\). On at least one query the true nonzero homogeneous minimum \(\kappa\) and true affine minimum \(\nu\) satisfy **exactly** \(\kappa/\nu=1+\epsilon\). The oracle may return any result on other queries. The reduction has quantum polynomial bit overhead, including factorization, in the input and the binary encoding of \(\epsilon\). The construction for its special sequence of rational gaps additionally fixes many low digits of the multiplier. [Two-track construction with stronger multiplier control](TWO_TRACK_LAST_BIT_THIN_GAP.md) · [Four-block filter and reverse reduction](EXACT_THIN_GAP_RAMIFIED_SEARCH.md)

## Choosing the quaternion

Write \(\epsilon=p/v\) in lowest terms, \(k=v-p\), \(l=v+p\), and \(M=2(v^2+2vp-p^2)\). Put \(G=S+S^{-1}-1\), a self-adjoint multiplier of operator norm at most three. The real field degree of \(G\) is \(N/2\ge4\). Thus
\[
 L=\left|N_{\mathbb Q(S)/\mathbb Q}\big((l-kG)^2-M\big)\right|>0.
\]
Its bit length is polynomial by a resultant bound. We construct a rational quaternion \(B=(u,b_1,b_2,b_3)\), writing \(\theta=|B|^2\), such that
\[
 |kB+l e_0|^2=M,\qquad |u|\le\epsilon/100 .
 \tag{1}
\]

First find an integral quaternion \(w\) of norm \(M\) whose four coordinates have no common odd prime divisor. Factor \(M\). For each odd prime \(P\mid M\), find four integer squares summing to \(P\), and permute a nonzero coordinate into the real slot of the resulting quaternion \(w_P\). Its trace is nonzero modulo \(P\), since \(2\sqrt P<P\) for \(P\ge5\), and the real coordinate at \(P=3\) has magnitude one. The quadratic equation of \(w_P\) gives \(w_P^a=(\operatorname{tr} w_P)^{a-1}w_P\ne0\bmod P\) for \(a\ge1\). Multiply these prime powers. Factors from other primes are invertible modulo \(P\), so the product stays primitive there. If \(p,v\) have opposite parity, \(v_2(M)=1\); use \(1+i\) for that factor. Exactly two coordinates of \(w\) are then odd, and we permute them into different pairs \((w_0,w_1),(w_2,w_3)\). If \(p,v\) are both odd, \(v_2(M)=2\); use \(1+i+j+k_{\mathbb H}\) for the norm-four factor. Its product with an odd-norm integral quaternion still has all four coordinates odd, by reduction modulo two. Here \(i,j,k_{\mathbb H}\) denote quaternion units. Four-square preparation has unconditional expected polynomial bit cost. [Pollack and Treviño, *Finding the four squares in Lagrange’s theorem*](https://pollack.uga.edu/finding4squares.pdf)

Left-multiply \(w\) by a rational unit quaternion \(r\) using stereographic parameters \(z\in\mathbb Q^3\):
\[
 r(z)=\frac{(1-|z|^2,\,2z_1,\,2z_2,\,2z_3)}{1+|z|^2}.
\]
At an odd prime dividing \(L\), take \(z=0\) if \(w\) has a nonzero imaginary entry in that residue field. Otherwise take \(z=(1,0,0)\), so \(r=i\) moves its nonzero real entry to an imaginary one. Both local denominators are units. Take \(z=0\bmod2\), preserving the coordinate parities of \(w\).

At the real place choose \(w_\infty=(l,\ \pm\sqrt{M-l^2},0,0)\), where \(M-l^2=(v-p)(v+3p)>0\). A sign change on \(w\) and a choice of the displayed sign ensure \(w_0\ge0\) and \(\langle w_\infty,w\rangle\ge0\). The unit \(w_\infty\bar w/M\) then has nonnegative real part and inverse stereographic parameters of norm at most one. Take a common denominator for \(z\) congruent to one modulo twice the odd radical of \(L\). In each prescribed residue class choose a nearest numerator to the desired real value times that denominator. Increasing the denominator makes the archimedean error at most \(k\epsilon/(1000\sqrt M)\) per coordinate. On this bounded region the stereographic map has differential norm at most two, so \(B=(r(z)w-l e_0)/k\) satisfies (1). The denominator needs \(O(\log(2L)+\log(M+2)+\log(1/\epsilon))\) bits. CRT, square-root approximation with guard bits, and exact verification of (1) all have polynomial bit cost.

## Integral coefficients at every prime

Use \(i=S^{N/2}\) for the Gaussian unit and write \(B=(c_0,c_1,c_2,c_3)/d\) with positive integer \(d\) and \(\gcd(d,c_0,c_1,c_2,c_3)=1\). Put
\[
 A=dG+c_0+i c_1,\quad Z=c_2+i c_3,\qquad
 T=\begin{pmatrix}A&-\bar Z\\Z&\bar A\end{pmatrix}.
\]
The matrix satisfies \(T^*T=d^2(G^2+2uG+\theta)I_2\). At an odd upstairs prime of residue characteristic \(P\mid d\), the vanishing of all four entries would force \(c_0,c_1,c_2,c_3=0\bmod P\), by adding and subtracting the two conjugate entries in each pair. At \(P\nmid d\), the same vanishing would force \(B=(-G,0,0,0)\) in the residue field. Equation (1) gives \(P\mid L\), whereas \(kB+l e_0=r(z)w\) has a nonzero imaginary entry at every such prime. Thus \(T\) is nonzero modulo every odd prime, including those at which its determinant vanishes.

For opposite parity \(p,v\), both \(k,l\) and the denominator of \(r(z)\) are odd. Since \(G=1\bmod\pi\), the chosen coordinate parities make all four entries of \(T\) equal to one modulo \(\pi\). For odd \(p,v\), the cleared coordinates of \(r(z)w\) are all odd and \(k,l\) are even. Thus \(d\) is even and all \(c_i\) odd. Divide **the whole matrix** by \(1+i\). It remains integral, because \(dG\) is even and each odd Gaussian pair is divisible by \(1+i\) exactly once. Every divided entry is a unit at \(\pi\). In both cases denote the resulting matrix by \(T_0\); its reduction at \(\pi\) is the all-ones matrix. Its squared norm multiplier is \(\gamma(G^2+2uG+\theta)\), where \(\gamma=d^2\) or \(d^2/2\) respectively.

Recover the unary source as an integral ideal \(I\subset R_m=\mathbb Z[S^4]\) coprime to two, transporting its metric \(q(z)=\operatorname{av}(\alpha z\bar z)\). One divides out its dyadic ideal power and adjusts the totally positive \(\alpha\). Obtain \(e\) with \((1,e)=I^{-1}\). We will choose \(h\in R_m,\ D\in e+R_m\) and use the source column \((1+hD,D)\), which still generates \(I^{-1}\). [Ideal coordinates and membership generators](../../EXACT_TWO_TRACK_METRIC.md)

At each odd base prime \(\mathfrak q\) below a divisor of \(\det T_0\), there are at most four primes upstairs. Each reduced matrix eliminates at most one projective direction over the base residue field, since the matrix is nonzero upstairs. The base residue field has order at least \(2m+1\ge5\), by the order of its primitive \(2m\)-th root. If \(\mathfrak q\mid I\), \(D\) has the full pole specified by \(I^{-1}\); after local scaling the direction is \([h:1]\). Otherwise prescribe \(D=1\bmod\mathfrak q\), giving \([h+1:1]\). Test five distinct field elements for \(h\) and choose one passing all upstairs tests. Use CRT for \(h\). At two prescribe \(D=0\bmod\pi_m\), with \(\pi_m=1-S^4\). These residue constraints on \(D\in e+R_m\) are consistent since \(e\) is integral at the primes where a value is prescribed. Ordinary ideal arithmetic computes the coset. The required sites can be found by factoring the rational norm of the determinant and factoring cyclotomic polynomials over finite fields. All operands have polynomial bit length, and only polynomially many sites occur. Quantum integer factoring and classical randomized finite-field factoring suffice.

Choose \(0<\eta<(1-\epsilon U)/(1+(2+\epsilon)U)\). In the prescribed coset choose \(D\) and a power of two \(C\) so
\[
 (1-\eta)C^2q(z)\ \le\ q_D(z):=\|(1+hD)z\|_0^2+\|Dz\|_0^2
 \ \le\ (1+\eta)C^2q(z).
\]
One may translate \(D\) by a rational integer multiple of \(R_m\) retaining every residue, for instance twice the absolute determinant norm. Prescribe \(D\) near \(C\sqrt{\sigma\alpha/(1+|\sigma h|^2)}\) at each embedding and round coefficients in that translate by inverse Fourier interpolation. Its embedding error is bounded by \(m\) times the translate modulus. The resulting two-vector error is at most one plus that bound times \(\sqrt{1+|\sigma h|^2}\). Taking \(C\min_\sigma\sqrt{\sigma\alpha}\) larger than this error times \(8/\eta\) suffices. Integral norm bounds and the written coefficient heights give polynomial-bit positive lower bounds for the minimum. Rational Gram comparisons verify the final inequalities. The precision includes \(\log(1/(1-\epsilon U))\).

Write \((a,b)^{\mathsf T}=T_0(1+hD,D)^{\mathsf T}\), \(I'=IR_N\). At each bad odd prime the chosen normalized column survives; at all other odd primes the matrix is invertible. At two the input reduces to \((1,0)\), producing two units. Consequently \((a,b)=(I')^{-1}\). The integral points of the field line \((az,bz)\) are exactly those with \(z\in I'\). The norm of this pair is exactly \(\gamma\) times the quadratic energy below.

## The two grades and the common lower modulus

Write \(I'=\bigoplus_{i=0}^3 S^i I\) and \(\widehat q(z)=\sum_i q_D(z_i)\). Put \(F=SG=1-S+S^2\). The normalized line energy is
\[
 E(z)=\theta\widehat q(z)+\widehat q(Fz)+2u\langle z,Gz\rangle_{\widehat q}.
\]
Let \(j_*\) be the greatest valuation in \(I\) of any original shortest word. It is less than \(m/2\), since \(\pi_m^{m/2}I=(1+i)I\) and multiplication by \(1+i\) doubles squared norm. In the block ideal \(\pi_m^{j_*}I\), let \(\rho\) be the least rounded grade \(q_D\) among those original minima. Each original nonwinner costs at least \((1-\eta)C^2(\mu+1)>(1+\epsilon)\rho\). Therefore \(\rho\) is the actual block minimum there. The restriction \(z\in\pi^{4j_*}I'\) imposes exactly this same block ideal on all four coordinates, as \(\pi_m R_N=\pi^4R_N\).

A singleton costs \(C_0=3-2u+\theta\) times its block grade. An adjacent equal pair \((1+S)w\) costs \(C_1=2+2\theta\) times the same grade: \(F(1+S)=1+S^3\) and \(G(1+S)=S^{-1}+S^2\) gives zero cross term. Equation (1) gives \(C_1/C_0=1+\epsilon\), \(\theta-1>18|u|\) and \(12|u|<1\). For the inequalities use \((1-\epsilon)(\theta-1)=4\epsilon-2(1+\epsilon)u\).

With at least three occupied input blocks, invertibility of \(F\) gives a nonzero output and \(\|G\|\le3\) gives \(E(z)\ge(3\theta+1-18|u|)\rho>C_1\rho\). With two occupied inputs and at least three outputs the analogous bound is \((2\theta+3-12|u|)\rho>C_1\rho\). Adjacent inputs \(w,w'\), rotated to positions zero and one, give \(F\)-outputs \((w,w'-w,w-w',w')\), so two outputs require equality. Opposite inputs give \((w+S^4w',-w,w+w',-w')\), and two outputs would force \(S^4w=w\). Thus every minimizing donor is an adjacent equal pair. In the deeper layer \(\pi^{4j_*+1}I'\), each singleton is an original nonwinner, while \((1+S)w\) for a singleton winner has precisely that depth. The two true grades are \(\gamma C_0\rho\) and \(\gamma C_1\rho\).

Finally let \(d_I=[R_m:I]\), which is odd, so \(d_Ia,d_Ib\) are integral and \(d_Ia\) is a dyadic unit. Take \(B_*=\gamma C_1(1+\eta)C^2U\) and a common dyadic \(Q\) with \(Q/2>(\|d_Ia\|_1+\|d_Ib\|_1)\lceil\sqrt{B_*}\rceil\). Put
\[
 H_j=(d_Ib)/(d_Ia)+Q/\pi^{4j+1}\pmod Q,\qquad 0\le j<m/2 .
\]
Choose \(Q\ge4\). Each correction belongs to \((Q/2)R_N\), since \(4j+1<N\). Through \(B_*\), each homogeneous or prescribed affine word satisfies the exact line equation \((d_Ia)y-(d_Ib)x=0\), by coefficient divisibility and the strict bound. On the line the affine equation says \(v_\pi(z)=4j\) and its kernel says \(v_\pi(z)\ge4j+1\), since \(a\) is a local unit and each successive dyadic quotient has two elements. At \(j=j_*\) the cap contains both calculated minima. Verify each proposed answer by the cap, row, line, ideal membership and original block grades; retain the smallest verified original word. All queries and failed verifications have polynomial bit cost apart from the stated search oracle. The rational approximations can be certified, and the preparatory randomized routines can be clocked and amplified to bounded error. This gives arbitrarily prescribed thin ratios without scanning their numerical reciprocals.
