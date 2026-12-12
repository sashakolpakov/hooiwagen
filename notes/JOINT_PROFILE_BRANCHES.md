# Integral profiles and exact local norms at linear prefix depth

Let $n$ be a sufficiently large power of two, $R=\mathbb Z[\zeta_{2n}]$, $\pi=1-\zeta_{2n}$, and $K^+$ the maximal real subfield. Use the coefficient squared norm $q$. Let $2^{n/4}\le p<2^{1+n/4}$ be completely split, and put $P=(p,\zeta-\omega)$ for a root $\omega$ of order $2n$ modulo $p$. Set

$$
E=n/64,\qquad d=n/1024,\qquad L=n/d=1024,\qquad \ell=n/2-1,\qquad \epsilon=1/(512L).
$$

Consider any of the $2^{d-2}$ tags of valuation exactly one in $P/\pi^dP$. For each tag there are at least $\exp((1/4-o(1))n\log n)$ distinct integral profiles

$$
h=E+\sum_{k=1}^{\ell}c_k(\zeta^k+\zeta^{-k})
$$

with all the following properties.

* The profile belongs to the actual affine integer span of the branch profiles, sliced at energy $E$. It has $|\tau h-E|\le\epsilon E$ at every embedding and $\|c\|_1\le {E\choose2}$.
* At the dyadic place $h=x_2\bar x_2$ exactly, for an integral local vector with the prescribed tag. At $p$ it is also an exact norm $h=x_p\bar x_p$ with $x_p\in P\otimes\mathbb Z_p$.
* In every full isometric overideal of $P$ there is a distribution on points of the prescribed tag and exact energy $E$ with mean zero and physical second-moment matrix $M_h/n$. Here $M_h$ is coefficient multiplication by $h$. The same $h$ works for all overideals, including the two flat cubes whose intersection is $P$.

For the native primes with $\mu(P)>E$, none of these profiles on the shell has a global witness. The statement concerns local norms at $2$ and $p$ and separate chart distributions. The points used by different charts can differ. [Native primes with linear minimum and the profile lattice](PROFILE_REALIZABILITY.md)

## The branch lattice and the two local norms

Since $[R:P]=p$ is odd, $P/\pi^dP$ identifies with $R/\pi^dR=\mathbb F_2[X]/(X^d+1)$. A tag prescribes a parity $r_t$ in each group of coefficient positions $t\bmod d$. Multiplicity exactly one at $\pi$ is the difference between the subgroups $(\pi)$ and $(\pi^2)$ in this quotient, giving $2^{d-2}$ tags. Such a tag has an even number of odd groups. An ordinary integral word $z$ in it with $q(z)=E$ can be built as follows. Give each even group energy 16. Give half of the odd groups energy 15 and the other half energy 17. Four squares realize every assigned energy within its $L$ positions, and its parity is the sum of the coefficients modulo two.

Choose $f_0\in P$ congruent to $z$ modulo $16R$ by CRT. It retains the tag and $q(f_0)\equiv E\bmod16$. Put $h_0=f_0\bar f_0$ and $T^+=(P\bar P)\cap K^+$. The global integer span of $y\bar y$ for $y\in P$ is $T^+$. Indeed it contains $p^2R^+$ by taking $y=p$ and $y=p(1+\zeta^k)$ and subtracting diagonal terms. Modulo $p^2$ the $n$ lifted roots split, in conjugate pairs. A real element of $P\bar P$ has equal values on each pair, divisible by $p$ on the prescribed pair. Assign that value to one coordinate of $y$, choosing the prescribed root on its pair, and assign 1 to the other coordinate. CRT then gives the required norm modulo $p^2$.

For every $y\in P$, both $f_0\pm2y$ are in the same tag as $f_0$. Their norm profiles minus twice $h_0$ sum to $8y\bar y$. The affine branch span thus contains $h_0+16T^+$. With $s_k=\omega^k+\omega^{-k}$, membership in $T^+$ is the single congruence $h(\omega)=0\bmod p$. The constant-coefficient map $T^+\to\mathbb Z$ is onto, since $s_1\ne0\bmod p$. Hence $h_0+16T^+$ meets the exact energy slice $E$. Its $c$-coordinates there are a translate of $16H$, where $H=\ker(s\cdot-:\mathbb Z^\ell\to\mathbb F_p)$.

For every $h$ in this translate, $v_\pi(h_0)=2$ and $v_\pi(h-h_0)\ge4n$, using $v_\pi(2)=n$. In the dyadic completion of $K^+$, the ratio $t=h/h_0$ belongs to $1+8\mathcal O_{K^+,2}$ since $4n-2\ge3n$. Solve $u+2u^2=(t-1)/8$ by Hensel's lemma. Reduction to the residue field gives a root, and $1+4u$ is a unit derivative. Then $v=1+4u$ satisfies $v^2=t$. The dyadic vector $x_2=f_0v$ has exact norm $h$ and still represents the original tag, since $4f_0u\in\pi^dR_2$ and $P_2=R_2$. At $p$ use the same conjugate-pair construction on the full split algebra $\mathbb Z_p^n$, assigning the coordinate of $h$ and 1 to the two partners. This gives $x_p\in P_p$ of exact norm $h$ for the very same profile. No conditions at other finite places are used.

## The number of profiles in the translate

The native dual estimate gives $\operatorname{nd}_{\min}(H^*)\ge \sqrt2(p^{-2/n}/2)^2$, bounded below by a positive absolute constant in the specified interval. Thus $(16H)^*=H^*/16$ also satisfies a constant lower bound. For $\sigma=\epsilon E/(10\sqrt{n\log n})$, eventually larger than the reverse-Minkowski threshold $O(\log n)$, Poisson summation bounds the Gaussian mass of every real translate of $16H$ between $\sigma^\ell/(2\cdot16^\ell p)$ and $3\sigma^\ell/(2\cdot16^\ell p)$. Completing the square on the required translate bounds the probability of $|\langle v,c\rangle|>u$ by $6\exp(-\pi u^2/(\sigma^2\|v\|^2))$. Each embedding deviation $\tau h-E$ uses a row of norm at most $2\sqrt\ell$. A union bound at $u=\epsilon E$ leaves at least half the mass. Each individual Gaussian weight is at most one, giving at least $\sigma^\ell/(4\cdot16^\ell p)$ profiles, with the claimed logarithmic asymptotic. Parseval gives $2\sum c_k^2\le(\epsilon E)^2$ for these profiles, hence $\|c\|_1\le\epsilon E\sqrt{\ell/2}\le {E\choose2}$ eventually. [Dual estimate and Gaussian mass proof](PROFILE_REALIZABILITY.md)

## Exact shell distributions in every chart

Use the odd-index intermediate cube $bR$ of a full overideal, with $P\subset bR\subseteq E_{\rm chart}$ and $b\bar b=1/a$ for an odd positive integer $a$. For completeness, write the full chart as $b'\pi^eR$ with $b'\bar b'=c'\in\mathbb Q_{>0}$, and set $b=b'(1+i)^{-v_2(c')}$. This sets its dyadic valuation to zero while preserving all odd valuations. At every odd rational prime one can choose a prime $Q$ such that neither $Q$ nor $\bar Q$ equals $P$, using complete splitting at $p$. Containment of $P$ in $bR$ gives $v_Q(b\bar b)\le0$. Thus $(b\bar b)^{-1}$ is indeed an odd integer. The odd-index inclusion identifies the original tag with one in $bR/\pi^d bR$. Divide by $b$ and call its group parities $r_t$. Their total parity is still zero. [Full overideal normalization and tags](SYMMETRIC_INTERSECTION_SEARCH.md#common-moments-on-the-exact-native-energy-shell)

Put $A=aE/d=16a$. Give each even group squared norm $A$. From the odd groups choose a uniform half to receive $A+1$ and give the rest $A-1$. Each group's expected squared norm is $A$, all outcomes have total $aE$, and the assignments are exchangeable within either parity type. For every assigned energy $N$, reserve two entries of magnitude $t=\lfloor\sqrt{N/2}\rfloor$, represent $N-2t^2$ by four additional squares, and fill unused positions by zeros. Fix one such pattern per energy and independently permute positions uniformly within each group. Let $Y_i$ be the resulting nonnegative magnitudes. Then $\mathbb E Y_i^2=A/L$.

Write $m_{ij}=\mathbb E(Y_iY_j)$ for $i\ne j$. Since $N\ge A-1$ and $t^2\ge N/8$, the two reserved entries give $m_{ij}\ge 2(A-1)/(8L(L-1))\ge A/(8L^2)$ within a group. Between groups the conditional means from the two reserved entries give $m_{ij}\ge4(A-1)/(8L^2)$, without assuming independence of their energies. Each $m_{ij}$ is constant on its category, determined by whether the groups coincide and their two parity types.

Let $Z=a(M_h-EI_n)/n$. It has zero diagonal and $\|Z\|_{\rm op}\le a\epsilon E/n$, since the Fourier embedding basis diagonalizes multiplication by $h$. Define a real symmetric matrix $K$ with diagonal zero and $K_{ij}=Z_{ij}/m_{ij}$ off the diagonal. To bound its norm, pinch $Z$ to its diagonal group blocks. This pinching and projection onto either parity type have operator norm at most one. The two same-group parity categories each cost at most $\|Z\|$, the two same-parity categories on distinct groups each cost at most $2\|Z\|$, and the cross-parity category costs at most $2\|Z\|$. Multiplying each category by its constant reciprocal gives

$$
\|K\|_{\rm op}\le (8L^2/A)\,8\|Z\|_{\rm op}\le64L\epsilon=1/8.
$$

The matrix $I+\sin^\circ(\pi K/2)$ is a positive definite correlation matrix, with the sine taken entrywise. Each Schur power $K^{\circ k}$ is a compression of $K^{\otimes k}$ to the diagonal tensor indices, so the sine term has operator norm at most $\sinh(\pi/16)<1$. Take the coordinate signs of a centered Gaussian with this correlation matrix, independently of $Y$. For a pair of standardized Gaussian coordinates of correlation $\rho$, rotational symmetry in their plane gives sign correlation $2\arcsin(\rho)/\pi$. Thus these signs have mean zero and off-diagonal correlations $K_{ij}$ exactly. The signed integer word has second-moment matrix $aM_h/n$. Its group parities and total squared energy are unchanged.

Multiplication by $b$ carries the word into the original physical coordinates and gives energy exactly $E$. Coefficient multiplication by $b$ commutes with $M_h$ and has squared similarity ratio $1/a$, so the resulting second-moment matrix is $M_h/n$. This gives the asserted separate distributions for all charts. The argument establishes existence and counts the false candidates. It does not assume an efficient sampler or a common global point.
