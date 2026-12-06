# An integral quartic Hermitian formulation of the native minimum

Let $n\ge4$ be a power of two, let $R=\mathbb Z[\zeta_{2n}]$, and let $\omega\in\mathbb F_p$ have order $2n$. Give $R$ its squared coefficient norm $q$. Put $P=\ker(f\mapsto f(\omega))$ and $\mu=\min_{0\ne f\in P}q(f)$. The construction works for every such split prime.

Put $d=n/4$, $\xi=\zeta_{2n}^d$, $F=\mathbb Q(\xi)$, $S=\mathbb Z[\xi]$, and $\langle a\rangle=\operatorname{Tr}_{F/\mathbb Q}(a)/4$. A dagger denotes complex conjugate transpose. In the decomposition
$$
 f=\sum_{j=0}^{d-1}\zeta_{2n}^j z_j,\qquad z_j\in S,
 \qquad q(f)=\langle z^\dagger z\rangle ,
$$
the four power-basis coefficients of each $z_j$ occupy distinct physical positions. Let $W$ be an $S$-basis matrix of $P$ in these coordinates and put $G=W^\dagger W$. Then
$$
 \mu=\min_{\substack{0\ne Y=Y^\dagger\in M_d(S)\\Y\succeq0\ \text{at both complex places}}}
       T(Y),\qquad T(Y)=\langle\operatorname{tr}(GY)\rangle .                 \tag{1}
$$
Every minimizing $Y$ supplies a shortest physical word by an exact lattice computation in at most eight real dimensions. Each diagonal entry in $\mathbb Z[\sqrt2]$ takes two integers and each upper off-diagonal entry in $S$ takes four. Equation (1) therefore has $2d^2=n^2/8$ integer variables. The original real symmetric matrix formulation has $n(n+1)/2$.

## Constructing the native module basis

Compute the index-$p$ lattice $\mathfrak p=\ker(S\to\mathbb F_p,\ \xi\mapsto\omega^d)$ in the four coefficient coordinates. Its covolume is $p$. Exact four-dimensional SVP gives $0\ne a\in\mathfrak p$ with $\langle a\bar a\rangle\le\sqrt{2p}$, by $\gamma_4=\sqrt2$. Arithmetic-geometric mean on the four absolute values gives $|N_{F/\mathbb Q}a|\le\langle a\bar a\rangle^2\le2p$. This norm is a positive multiple of $p$. If it equals $p$, take $\pi=a$. If it equals $2p$, take $\pi=a/(1-\xi)$. Here $(1-\xi)$ is the unique prime over $2$, of norm $2$, as follows by factoring $X^4+1=(X+1)^4\bmod 2$ and evaluating at $1$. Division preserves membership in the odd prime $\mathfrak p$. In either case $(\pi)=\mathfrak p$ by the equality of indices.

Choose integers $c_j\equiv\omega^j\bmod p$ for $1\le j<d$. Take the columns of $W$ to be $\pi e_0$ and $e_j-c_j e_0$ for $1\le j<d$. For any $z\in P$, subtracting its indicated multiples of the last $d-1$ columns leaves an element of $\mathfrak p e_0$. This proves the basis claim and makes $W$ computable with polynomial bit cost. In particular the search variables in (1) already use the native module for every $p$.

## The image and its determinant

The ring $S$ is a PID. For a direct proof of norm-Euclidean division, round the four power-basis coefficients of an element of $F$ to their nearest integers. Its residual has coefficient energy less than $1$ unless all four coefficients were half-integers. In the strict case its absolute norm is less than $1$ by arithmetic-geometric mean. In the tie case choose every residual coefficient to be $+1/2$. The residual is $(1+\xi+\xi^2+\xi^3)/2=1/(1-\xi)$, of absolute norm $1/2$.

Given a nonzero eligible $Y$, let $k=\operatorname{rank}_F Y$ and take the columns of $U$ to be an $S$-basis of $(\operatorname{im}_F Y)\cap S^d$. This saturated module is a direct summand over the PID, so $U$ has an integral left inverse $V$. Then
$$
 Y=UAU^\dagger,\qquad A=VYV^\dagger,\qquad H=U^\dagger G U.
$$
Indeed $UVY=Y$, and its adjoint gives the equality on the right as well. Both $A$ and $H$ are positive definite at both places, and $\det A$ is a nonzero algebraic integer. The physical lattice $\Lambda=WUS^k$ lies in $P$ and has real dimension $4k$.

In the normalized trace metric the coefficient power basis of $S$ is orthonormal. At each of the two complex places, changing the identity metric to $H_\sigma$ multiplies real covolume by $\det H_\sigma$. Hence
$$
 \operatorname{covol}(\Lambda)=N_{F/\mathbb Q}(\det H)^{1/2}.
$$
At each place the trace of $H_\sigma A_\sigma$ is the sum of the $k$ positive eigenvalues of $H_\sigma^{1/2}A_\sigma H_\sigma^{1/2}$. Applying arithmetic-geometric mean over the eigenvalues at all four embeddings gives
$$
 T(Y)\ \ge\
 k\,\operatorname{covol}(\Lambda)^{2/(4k)}
        N_{F/\mathbb Q}(\det A)^{1/(4k)}.                         \tag{2}
$$

## The rank bound and extraction

Write $\mu_\Lambda$ for the squared minimum of $\Lambda$, so $\mu_\Lambda\ge\mu$. The Hermite inequality in dimension $D$ reads $\mu_\Lambda\le\gamma_D\operatorname{covol}(\Lambda)^{2/D}$. The sharp cases used below are $\gamma_4=\sqrt2$ and $\gamma_8=2$, attained by $D_4$ and $E_8$. [Watson's verification of the sharp inequalities through dimension eight](https://doi.org/10.1017/S030500410004041X)

For $k\ge3$ we have $\gamma_{4k}<k$. To verify the bound, consider any $D$-dimensional lattice of squared minimum $m$ and the function $b(x)=\max(0,1-2\|x\|^2/m)$. Among the $\ell$ points of a lattice translate where $b$ is positive, pairwise separation and the identity $\sum_{i<j}\|x_i-x_j\|^2=\ell\sum_i\|x_i\|^2-\|\sum_i x_i\|^2$ give $\sum_i b(x_i)\le1$. Integrating over a fundamental region yields $\int b\le\operatorname{covol}$. Radial integration gives
$$
 \int b=\frac{2}{D+2}\frac{\pi^{D/2}}{\Gamma(1+D/2)}(m/2)^{D/2},
 \qquad \gamma_D\le\frac2\pi\,\Gamma(2+D/2)^{2/D}.
$$
For $D=4k$ it suffices that $R_k=(\pi k/2)^{2k}/(2k+1)!>1$. This holds at $k=3$ already with $\pi>3$. Its successive ratio is $(\pi^2/8)((k+1)/(2k+3))(1+1/k)^{2k}>1$ for $k\ge3$ by Bernoulli's inequality. Thus (2) gives $T(Y)>\mu_\Lambda$ whenever $k\ge3$.

For $k=2$, (2) and $\gamma_8=2$ give $T(Y)\ge\mu_\Lambda$. Even at equality the eight-dimensional lattice $\Lambda$ contains a nonzero physical word of cost at most $T(Y)$.

For $k=1$, write $A=(\alpha)$. Then $\alpha\in\mathbb Z[\sqrt2]$ is totally positive. If its real quadratic norm is at least $2$, then $N_{F/\mathbb Q}(\alpha)^{1/4}\ge\sqrt2$. Now (2) and $\gamma_4=\sqrt2$ again give $T(Y)\ge\mu_\Lambda$. If its real quadratic norm is $1$, then $\alpha$ is the square of a real unit. Indeed, multiply by an even power of $1+\sqrt2$ so its first real value $t$ lies in $[1,3+2\sqrt2)$. The other value is $1/t$. Its $\sqrt2$-coefficient $(t-1/t)/(2\sqrt2)$ is an integer in $[0,2)$. A coefficient of $1$ would require an integer constant coefficient squaring to $3$. Thus the scaled unit is $1$, and $\alpha=\epsilon^2$ with $\epsilon\in S^\times$ real. The physical vector $WU\epsilon$ has cost $T(Y)$.

Consequently every eligible $Y$ has $T(Y)\ge\mu$. Conversely, for a shortest word $Wz$ the matrix $Y=zz^\dagger$ is eligible and has $T(Y)=q(Wz)=\mu$, proving (1). At this value $k\le2$. To extract a word, expand the action of $Y$ in integer coefficient coordinates, compute the saturation of its rational image in $\mathbb Z^{4d}$ by Smith or Hermite normal form, and apply $W$ to this basis. This gives a $\mathbb Z$-basis of the same $\Lambda$ used in (2), without having to compute $U$ over $S$. Exact SVP on its rational Gram matrix in real dimension $4k\le8$ gives a shortest word of $P$. Check the original evaluation and energy directly. Basis construction and extraction take polynomial bit time in the input and supplied matrix.

When \(\mu\) is odd, every minimizing \(Y\) is itself an integral outer product over \(S\). Indeed field rank two at the minimum requires equality in (2) and in the Hermite bound. Equality in the arithmetic-geometric mean across all embeddings and eigenvalues gives \(HA=(\mu/2)I\). The entries of \(HA\) are algebraic integers, forcing \(\mu\) even. In the remaining rank-one case with nonunit \(\alpha\), equality requires \(N_{F^+/\mathbb Q}\alpha=2\) and \(H\alpha=\mu\). Taking real quadratic norms again makes \(\mu\) even. Thus in the odd case \(\alpha\) must be a square of a unit, as above.

## What the search still costs

Both semidefinite inequalities have size $d$ and entries in the fixed field $F$. The nonzero condition on eligible integral matrices can be written $\langle\operatorname{tr}Y\rangle\ge1$, since this normalized trace is a positive integer. For $T(Y)\le B$, positivity at both places gives $Y_\sigma\preceq 2B\,G_\sigma^{-1}$. The displayed $W$ and its inverse have polynomial-bit entries in $F$. These bounds at both embeddings give a polynomial bit bound on the integral coordinates of $Y$. The search still has $n^2/8$ integer variables.

The real relaxation can pass at a smaller energy even with integral normalized trace. For $n=4$, $p=17$, $\omega=2$, a basis is $W=(2-\xi)$, with $G=5-2\sqrt2$. The relaxed scalar $Y=1+\sqrt2/2$ is strictly positive at both places, has $\langle Y\rangle=1$, and gives $T(Y)=3$. The actual minimum is $5$. For energy through $4$ every nonzero word either has a single coefficient $\pm2$ or has digits in $\{0,\pm1\}$. In the latter case the nonzero digit of greatest binary place dominates the smaller places, and the absolute value of the integer evaluation at $2$ is at most $15$. Neither case vanishes modulo $17$. The word $2-\xi$ attains $5$. Thus deciding the integral feasibility problem remains part of obtaining a uniform running time.

## One more field step with a modular rank test

At the octic field \(E=\mathbb Q(\zeta_{16})\) the analogous integer Hermitian problem becomes exact on adjoining a rank-at-most-one test at one auxiliary prime. The split-prime version uses \(97\). The gate is on the unknown matrix in an integral native module basis, and every true outer product passes. [Octic theorem, scalar norm argument and worked example](OCTIC_HERMITIAN_RANK_GATE.md)

One can instead work at a single prime above \(3\), whose residue field is \(\mathbb F_{81}\). There are two such primes. Indeed 3 has order four modulo 16 and \(-1\notin\langle3\rangle\), so complex conjugation exchanges them. Hermitian symmetry propagates the rank test to the second prime. For a matrix of field rank \(k\) with saturated decomposition \(Y=UAU^\dagger\), the integral left inverse of \(U\) gives \(A=VYV^\dagger\). At both primes, \(A\) has residual rank at most one. Local Smith normal form gives \(3^{k-1}\mid\det A\) in \(\mathcal O_E\). The determinant is totally real, so its absolute norm in \(E\) is at least \(3^{8(k-1)}\).

The trace and Hermite inequalities in real dimension \(8k\) imply at trace no greater than the native minimum that
\[
          3^{(k-1)/k}\le \gamma_{8k}/k
\]
if \(k\ge2\). For \(k=2\) Blichfeldt's bound contradicts this by \(9!<(\pi\sqrt3)^8\). For \(k\ge3\), the multinomial bound \((4k)!\le k^{4k}(4!)^k\) and \(4k+1\le(4/3)^{4k}\) give
\[
  \gamma_{8k}/k\le (2/\pi)24^{1/4}(4/3)<2<3^{2/3}.
\]
Thus every admissible optimum has field rank one. The scalar argument in the octic proof shows that its scalar of real-field norm at most 16 is indeed a norm of an octic integer. The eight-dimensional ideal basis computation and scalar extraction are polynomial in written bit size. Searching for the integral matrix still involves \(n^2/16\) integer coordinates.

## Why the same integrality test fails late in the tower

There is a family of rank-one false positives if one carries (1) up to coefficient fields of growing degree and leaves a fixed number of components. Fix a dyadic relative degree \(b=[K:F]\), put \(m=n/b\), and now use \(F=\mathbb Q(\zeta_{2n}^b)\) and \(S=\mathbb Z[\zeta_{2n}^b]\). The physical coefficient basis over \(F\) is \(1,\zeta_{2n},\ldots,\zeta_{2n}^{b-1}\). Let \(P_0=P\cap S\), the prime of evaluation at \(\omega^b\).

Take split primes in the native interval with \(\mu(P)>n/64\), and set \(E=\lfloor n/128\rfloor\). For large \(n\), there exists a totally positive
\[
 h\in (P_0\bar P_0)\cap F^+,\qquad \frac{1}{m}\operatorname{Tr}_{F/\mathbb Q} h=E .
\]
Here the profile existence estimate can be used at degree \(m\) even though the prime was selected at degree \(n\). In its proof the normalized determinant of the dual of \(P_0\bar P_0\) is \(p^{-2/m}\), bounded below by a positive constant for fixed \(b\). The trace-zero real-coordinate lattice consequently has the same reverse Minkowski smoothing bound \(O_b(\log m)\). The choice \(E/(10\sqrt{m\log m})\) eventually exceeds this bound. Poisson summation on the affine trace slice and the simultaneous embedding tail estimate in that proof give an integral point with all conjugates in \([E/2,3E/2]\). The density result for \(\mu(P)\) is applied at the original degree \(n\). [Profile proof, including the span and smoothing estimates](PROFILE_REALIZABILITY.md)

The integral span identity in that proof gives \(h=\sum_j c_j z_j\bar z_j\), \(c_j\in\mathbb Z,\ z_j\in P_0\). Therefore
\[
 X=h e_0 e_0^\dagger
   =\sum_j c_j(z_j e_0)(z_j e_0)^\dagger
\]
belongs to the integer span of genuine native outer products in the physical chart. This assertion also makes sense when the native module over \(S\) is nonfree. At every embedding \(X\) is PSD of field rank one. Its normalized trace is \(E<\mu(P)\). Thus even enforcing rank one together with native tensor integrality admits a false first-shell candidate at these late levels. A valid continuation needs an additional test of whether the scalar is the norm of a compatible integral vector, or a different cut that preserves the original minimum.

At degree 128 there is also an explicit trace-five candidate with an integral norm preimage at every completion, while the native minimum is seven. A global ideal-class relation rejects an entire family containing the candidate and determines the class required of every first-shell cofactor. [Class cuts, acquisition and exact replay](IDEAL_CLASS_WINDOWS.md)
