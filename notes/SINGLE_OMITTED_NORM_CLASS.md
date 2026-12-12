# A linear minimum invisible to all but one proper subfield norm

Let $n\ge8$ be dyadic, $K=\mathbb Q(\zeta)$ with $\zeta$ of order $2n$, $R=O_K$, and $j$ complex conjugation. Put $\sigma(\zeta)=-\zeta$, $\rho=j\sigma$, $F=K^\sigma$, $E=K^\rho$, and $H=F^+=E^+$. Write $d=n/2=[E:\mathbb Q]=[F:\mathbb Q]$. For any of these fields use the squared coefficient length $q_L(x)=\operatorname{Tr}_{L/\mathbb Q}(x\bar x)/[L:\mathbb Q]$ and denote the squared minimum by $\mu_L$. All ideal norms to subfields are relative ideal norms.

**Theorem.** For each sufficiently large $n$ there exist $n^{n/8}\exp(-O(n))$ distinct marked classes of rank-one fractional ideals $I$ with the following common data:

* $I\bar I=R$ and the metric is $q_K$. The Gram matrix is integral unimodular, its squared determinant scale is one, and its Hermitian value ideal is $R$.
* $N_{K/L}I=O_L$ as an actual ideal for every proper subfield $L$ of $K$ except $E$. In particular all these lower lattices in their canonical metrics are identical.
* The squared minimum is the same integer throughout the collection, of order $n$.

Given just these common data, a menu of folded principal ideals that hits one shortest vector on a fixed positive fraction of the collection must have $n^{n/8}\exp(-O_r(n))$ entries, for folds of bounded order $r$. The missing field carries an actual comparison: $I=B R$ for an ideal $B$ of $E$, $N_{K/E}I=B^2$, and
$$
                      \tfrac12\mu_E(B)\le\mu_K(I)\le\mu_E(B).
$$
The obstruction applies to the stated subfield summaries. The full input Gram and marking distinguish these classes.

## Which ideals collapse under the norm maps?

In additive class notation let $\mathcal H=(1-j)\mathrm{Cl}(K)$ and $\mathcal T=(1-\sigma)\mathcal H$. The dyadic class numbers are odd. On $\mathcal H$ the $\sigma$-fixed subgroup equals the extension of $(1-j)\mathrm{Cl}(F)$. Indeed norm after extension squares a lower class, and extension after norm multiplies a fixed class by two in additive notation. Multiplication by two is invertible here, and norm commutes with $1-j$. Likewise $|\mathcal H|=h^-(K)$, the relative class number. Thus
$$
 |\mathcal T|=\frac{h^-(K)}{h^-(F)}
             =n^{n/8}\exp(O(n)).
$$
The last equality uses $\log h^-(K_m)=(m/4)\log m+O(m)$ at degrees $m=n,n/2$. These statements concern the ordinary ideal class groups; the metric on our representatives is always the specified canonical one. [Class-number estimate](IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision) · [Odd class groups and the two eigenspaces](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

For every class in $\mathcal T$ take an ideal $J$ with $V=J/\bar J$ and $I=V/(\sigma V)$ in that class. A Minkowski-bounded representative for $J$ gives polynomial-bit bases for these ideals. One has $jI=\sigma I=I^{-1}$ and $\rho I=I$. The unique prime above two has valuation zero in $I$; at every odd prime the quadratic extension $K/E$ is unramified. Therefore invariance of the valuations under $\rho$ gives $I=B R$ with $B=I\cap E$. Also $B\bar B=O_E$, and distinct parent classes give distinct lower classes since extension preserves principal equivalence.

The norm to $F$ is literally trivial, since $(N_{K/F}I)R=I\,\sigma I=R$. The norm to every real subfield is trivial by pairing terms under $j$. Finally $\operatorname{Gal}(K/\mathbb Q)=\langle j\rangle\times\langle5\rangle\simeq C_2\times C_{n/2}$. Its three maximal proper subfields are $F,K^+$ and $E$. The quotient by $\langle j\sigma\rangle$ is cyclic since $\sigma$ is the unique involution in $\langle5\rangle$. In $\operatorname{Gal}(E/\mathbb Q)$ complex conjugation is the unique involution, so every proper subfield of $E$ is real. Norm transitivity now gives the asserted list of trivial ideals. This uses the same cancellation as the paired-switch construction but permits the full subgroup $\mathcal T$. [Scattered switches and the exceptional field](SCATTERED_SWITCH_CLASSES.md#what-the-proper-subfield-norms-preserve)

## The minimum of the exceptional child

We show that all but $\exp(-\Omega(n))$ of these parent classes have $\mu_E(B)\ge c d$ for an absolute $c>0$. For $0\ne y\in B$ put $b=y\bar y$. Then $b$ is a totally positive integer of $H$. If $q_E(y)\le T$, the mean of its $d/2$ real conjugates is at most $T$. The number of such integers is at most
$$
                        [C(1+T/\sqrt d)]^{d/2}.
$$
Indeed $H=F^+$ is the standard real dyadic field. Its real integral power-pair basis in normalized embedding coordinates is orthogonal with lengths one or $\sqrt2$. Centered fundamental cells have volume at least one and Euclidean radius $O(\sqrt d)$. Enlarging the mean-absolute-value ball by that radius and using the volume of the cross-polytope proves the estimate. [Real-volume calculation](IDEAL_CLASS_MINIMUM.md#counting-integral-values-of-small-mean)

An odd prime ideal of $E$ over $p$ with residue degree $f$ satisfies $p^f\equiv1$ or $n-1\bmod 2n$, since its Frobenius to the power $f$ lies in $\{1,\rho\}$. Hence $p^f\ge n-1$. The norm of $(b)O_E$ is at most $T^d$. At $T\le d$, the total number of odd prime factors with multiplicity is $O(d)$; the single dyadic exponent is $O(d\log d)$. Consequently $(b)O_E$ has at most $\exp(O(d))$ ideal divisors. Each lower class with such a $y$ accounts for a divisor $A=(y)/B$ of $(b)O_E$, since $A\bar A=(b)O_E$. A fixed $A$ determines the class of $B$.

At $T=cd$ the class count is therefore at most $d^{d/4}(C'c)^{d/2}\exp(O(d))$ for all sufficiently large $d$. The available population is $|\mathcal T|=d^{d/4}\exp(O(d))$. Choosing $c$ sufficiently small proves the exceptional-fraction assertion. This count is made on the actual image $\mathcal T$, without any distribution assumption on its individual representatives.

For the comparison with the parent note that $\sigma$ fixes $i=\zeta^{n/2}$ and $j$ negates it, so $\rho i=-i$. Write $x=a+ib$, $a,b\in E$. The two terms are orthogonal for $q_K$ by relative trace. For $x\in I$ both $2a=x+\rho x$ and $2b=(x-\rho x)/i$ lie in $B$. If one term vanishes the other is in $B$ or $iB$ before doubling. Otherwise both doubled terms are nonzero and
$$
            q_K(x)=\tfrac14\big(q_E(2a)+q_E(2b)\big)
                         \ge\tfrac12\mu_E(B).
$$
The opposite inequality follows by taking $x\in B$. The parent Gram is integral since $I\bar I=R$ and normalized trace on $R$ takes the constant coefficient; its determinant is one since $NI=1$. Thus $1\le\mu_K(I)\le n$ by Minkowski's cube bound. On the high-minimum fraction just obtained the parent minimum is $\Omega(n)$. Pigeonholing its at most $n$ possible integer values gives the claimed common-grade collection.

This factor-two comparison can also be acquired from a hidden marked presentation whenever it admits a $
ho$-semilinear isometry. In ideal coordinates $(I_0,alpha)$ test invariance of $
u=alpha I_0ar I_0$, then apply the prescribed-generator algorithm to $I_0/(
ho I_0)$ at absolute square $(
hoalpha)/alpha$. An output $c$ gives the isometry $c
ho$. The element $c
ho c$ is an $E$-unit whose absolute square is one, hence an $E$-root of unity. The only such roots are $pm1$, since $E$ is cyclic CM with no imaginary quadratic subfield for $nge8$. Since $zeta,
hozeta=-1$, a root twist gives $c
ho c=1$. Hilbert 90 and rational linear algebra give $v=c
ho v
e0$. The ideal $I_0/v$ and the lower weight $alpha var v$ are $
ho$-invariant. The same orthogonal proof gives the factor-two comparison for its computed fixed child $(I_0/v)cap E$, even with ramification at two. Every displayed family member has the required isometry. The cost of solving that child must still be counted. [Prescribed-generator algorithm](https://arxiv.org/html/1706.07373v3) · [Earlier standard-field isometry descent](ISOMETRY_TOWER_RECOGNITION.md)

There is a sharper sufficient equality test. Let $\lambda$ denote the unique prime of $O_E$ above two. The elements $t=\zeta-\zeta^{-1}$ and $s=(\zeta+\zeta^{-1})/i$ lie in $E$ and both generate $\lambda$: in $K$ both have dyadic valuation two and no odd divisors, while $K/E$ has ramification index two there. Since $\zeta$ satisfies $X^2-tX-1=0$ and generates $R$, one has $R=O_E+\zeta O_E$. Writing $x=A+\zeta C$ in $I$ gives $2a=2A+tC$ and $2b=sC$, with $A,C\in B$. Every mixed word therefore costs at least $\mu_E(\lambda B)/2$. In particular $\mu_E(\lambda B)\ge2\mu_E(B)$ suffices for $\mu_K(I)=\mu_E(B)$. More generally all mixed words through $\mu_E(B)$ are obtained by testing $u,v\in\lambda B$ with $u,v\ne0$, $u\equiv(t/s)v\bmod 2B$, and $q_E(u)+q_E(v)\le4\mu_E(B)$, then taking $x=(u+iv)/2$. Thus each individual lower word searched has squared length at most $3\mu_E(B)$.

An exact check in degree 32 used $P=(193,zeta-94)$, $V=P/ar P$ and $I=V/(sigma V)$. Ideal arithmetic verified $Isigma I=R$ and $
ho I=I$. Intersecting with the fixed space of $
ho$ gives $B$. Rational LDL enumeration gave $(mu,#operatorname{Min})=(3,1024)$ for $I$, $(3,20)$ for $B$, and $(4,162)$ for $lambda B$. The dyadic sufficient test is strict enough to miss this equality. Exactly $20cdot64/2=640$ parent minimizers are scalar rotations of child minimizers, because the only roots in $E$ are $pm1$. The remaining 384 lie outside every scalar rotation of the fixed line. This finite calculation used the same degree-32 prime and the existing exact ellipsoid routine. [Prime fixture](../code/experiments/galois_class_relations.gp) · [Exact enumeration routine](../code/experiments/exact_gram_ball.gp)

## What a common fold menu can contain

Let $x$ be a shortest parent word and $z=x\bar x$. Its cofactor $A=(x)/I$ is integral with $A\bar A=(z)R$. For any fold $w=\prod_{\tau\in S}\tau z$ of fixed order $|S|\le r$ containing the identity, $A$ divides $(w)R$. Since the geometric mean of $z$ is at most $\mu_K(I)\le n$, $|N_K w|\le n^{rn}$. In $K$ every odd prime ideal norm is at least $2n+1$ and the dyadic prime is unique. Hence $(w)R$ has at most $\exp(O_r(n))$ ideal divisors. Each possible $A$ accounts for a single parent class. The same count applies to a candidate principal ideal of a relative norm of $x$ by multiplying that ideal with its conjugate to get the Hermitian fold.

Each member of the collection supplies the same retained lower ideals with canonical metrics, the same Hermitian value ideal and determinant, and the same grade. A list depending only on those data and covering a positive fraction must contain at least $|\mathcal T|\exp(-O_r(n))$ candidates, also when they are considered up to all units. This strengthens the profile-only counting bound by giving all the retained *literal* lower ideals as additional input. Reading $N_{K/E}I=B^2$ determines $B$ by unique ideal factorization and escapes this comparison. A method may also use arithmetic of the parent presentation that does not factor through these summaries. [Folded-ideal divisor count](FOLDED_MINIMUM_CLASS_BOUND.md)
