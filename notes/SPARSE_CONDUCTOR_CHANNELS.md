# Exact conductor cuts from short sums of scalar rotations

An integral vector can occupy many conductor coordinates even when a short sum of its rotations occupies only one. In the following family the metric proves that an axis or a transformed subspace contains a minimum. Intersect each selected subspace with the original lattice and optimize its original energy.

## The exact cut

Write $K=\mathbb Q(\zeta_{2n})$, $d\mid n/2$, $F=\mathbb Q(\zeta_{2n}^d)$, $m=n/d$ and $R=O_K$. In supplied field coordinates decompose $K^r=\bigoplus_{i=0}^{d-1}\zeta^i F^r$. For a full $R$-module $L$ let $M\subset F^r$ be its projection on the first slot. Multiplication by $\zeta$ and the lower root identifies every coefficient projection with $M$. The axis lattice is $C=L\cap F^r$. The module $M$ need not be free.

Let $Q$ be a positive definite rational quadratic form on the lower space invariant under its scalar root. Set $q_0(x)=\sum_i Q(x_i)$. Suppose the supplied metric equals
$$
                q(x)=a q_0(x)+\sum_{\ell}b_\ell q_0(P_\ell x)
$$
with $a,b_\ell\ge0$. Omit zero-weight terms. Each scalar $P_\ell$ is the sum of $k_\ell$ signed powers of $\zeta$ in distinct slots modulo $d$. Thus $P_\ell\ne0$ and multiplication by it is invertible on $K^r$. Write $Z=a+\sum b_\ell k_\ell>0$ and $\mu=\min_{0\ne y\in M}Q(y)$. A lower vector on an axis has exact energy $ZQ(y)$, since distinct taps place root-unit multiples in distinct slots. Every occupied slot of $x\in L$ and $P_\ell x$ costs at least $\mu$ in $q_0$.

**Full scalar extension.** If $L=RM$, the optimum is attained on the axis or in one of the spaces
$$
       P_\ell^{-1}\left(\bigoplus_{i\in S}\zeta^i F^r\right),
              \qquad 1\le |S|\le k_\ell-1,
$$
up to rotation. Indeed the axis costs $Z\mu$. If every channel has at least $k_\ell$ occupied slots, every nonzero word costs at least $Z\mu$. A strictly cheaper word must have a support in the displayed list. Rotation transports translates of a support at equal cost. For binomials there is just one lower problem per channel and one axis problem, at arbitrary jump length. For a general channel of size $k$ the transformed child field rank is at most $r(k-1)$. Integral tap coefficients $c_i$ are also allowed using $k_\ell=\sum_i c_i^2$ as the threshold.

**Arbitrary glue.** Given a positive integer $\kappa$, search supports of size at most $\kappa$ for the identity and at most $\kappa k_\ell$ for each channel. This returns an exact optimizer whenever $\min_{0\ne y\in C}Q(y)\le\kappa\mu$. Such an axis incumbent has energy at most $\kappa Z\mu$. A word outside all searched supports has strictly greater energy. Both sides of the test are ordinary lower-field SVPs. For the smaller full-extension lists, exactness also holds on an arbitrary $L$ if their best returned energy is at most $(2a+\sum b_\ell k_\ell)\mu$. A word outside those lists occupies at least two identity slots and at least $k_\ell$ slots in every channel.

One sufficient condition is a nonzero $\gamma\in\mathbb Z[i]$ with $|\gamma|^2\le\kappa$ and $\gamma MR\subseteq L$. Then $\gamma y\in C$ for each $y\in M$ and $Q(\gamma y)=|\gamma|^2Q(y)$ by root invariance. Test the Gaussian integers in the radius-$\sqrt\kappa$ disk using HNF membership. The index $[MR:L]$ can grow exponentially despite bounded $\kappa$. For example $(1-\zeta)^{n/2-1}R$ contains $(1+i)R$ and has index $2^{n/2-1}$ in $R$. Its Gaussian coefficient projection is full since the highest coefficient of $(1-\zeta)^{n/2-1}$ is a unit and rotation identifies the slots. Thus it is a proper submodule of its Gaussian scalar extension.

## Acquiring the channels and paying for the children

When the weights and lower metric are unknown, restrict $q$ to the ambient rational axis to obtain $Q'=ZQ$. Construct $q'_0$ from $Q'$ and enumerate the nonzero signed masks with at most $k$ taps, including all offsets and signs. There are $(2n)^{O(k)}$. Solve the rational linear feasibility problem
$$
 q=Aq'_0+\sum_\ell B_\ell q'_0(P_\ell\,\cdot),\qquad
 A+\sum_\ell k_\ell B_\ell=1,\qquad A,B_\ell\ge0
$$
by comparing rational Gram entries. The normalization follows on the ambient axis whether or not it lies in $L$. This recognizes every presentation of the stated type in the given rational chart. The polynomial bound for linear programming in the explicit system includes finding rational coefficients. Trying the full mask list as possible inverse images also suffices under the promised representation. For integral coefficients of squared sum at most $k$ the count remains $(2n)^{O(k)}$.

Find each intersection by rational elimination and integer normal forms. Multiplication by a mask has polynomial written height and a rational inverse whose minors give a polynomial bit bound. For a support of size $h$, the child has integer rank at most $mrh$. Exact $3/4$-LLL followed by Gram–Schmidt sphere enumeration through the first reduced basis vector costs $2^{O((mrh)^2)}\operatorname{poly}(S,k)$ per support. Indeed every squared Gram–Schmidt length is at least $2^{-(mrh-1)}$ times the squared length of that first vector. Basis changes, rational Gram restrictions and exact membership retain the original energy grid. Including support enumeration and recognition, the arbitrary-glue algorithm costs
$$
       n^{O(\kappa k)}\,2^{O((mr\kappa k)^2)}\operatorname{poly}(S)
$$
for $k,\kappa\ge1$. For a jump straight to the Gaussian field $m=2$. Fixed $r$ and polylogarithmic $k,\kappa$ give quasipolynomial total cost. For $\kappa k=O(\log^* n)$ at this jump it is $n^{O_r(\log^* n)}\operatorname{poly}(S)$. No hypothesized recursive optimizer is used in this bound. Costing a shorter jump by ordinary lower-field SVP instead requires separately paying for those calls.

## Exponential index and a failing original symmetry test

Take $d=n/2\ge2$, $F=\mathbb Q(i)$, $\pi=1-\zeta$ and $L=\pi^{d-1}R$. For any odd $j$ and integer $b>d$, give $L$ the integral metric
$$
              q(x)=\|x\|_{\rm coeff}^2+b\|(1-\zeta^j)x\|_{\rm coeff}^2 .
$$
The projection is the full Gaussian ring while the axis intersection is $(1-i)\mathbb Z[i]$, by total ramification of degree $d$ above the Gaussian dyadic prime. Its minimum energy is $2(1+2b)$. The first conductor involution $\tau(\zeta)=-\zeta$ preserves $L$. Nevertheless the original scalar-corrected isometry test fails. The trace weight is $\alpha=1+2b-b(\zeta^j+\zeta^{-j})$. Every embedding exceeds one and $\alpha$ is a dyadic unit, so an odd prime ideal divides $\alpha$. If it also divided $\tau\alpha$, it would divide $1+2b$ and then $\zeta^j+\zeta^{-j}$ since $b$ is invertible there. This gives $(\zeta^j)^2=-1$ in odd characteristic, impossible for a root of exact order $2n>4$. Thus $(\alpha)\ne(\tau\alpha)$, and the necessary metric-ideal condition fails. [Original conductor test](CONDUCTOR_FOLD.md)

The image $(1-\zeta^j)L$ is $(1-i)R$. Its smallest nonzero coefficient energy is two, attained precisely by root multiples of $1-\zeta^{jd}$. Thus the minimum among their lifts is $d+2b$, attained on the rotations of
$$
            W_j=\frac{1-\zeta^{jd}}{1-\zeta^j}=\sum_{t=0}^{d-1}\zeta^{jt}.
$$
All its $d$ slots are occupied. Every other derivative costs at least three before weighting and hence its word costs at least $1+3b>d+2b$. The axis strictly loses. The inverse-channel space contains the optimum and can be obtained by trying every odd lag from the input metric. Its saturated intersection is optimized with the full original glue. This is an exact cut on a degree-growing class where $[R:L]=2^{d-1}$.

## Limits of marginal support bounds on a split prime

Let $P$ be a native ideal of norm $p$ with the coefficient metric. Even rational scalars and individual image lattices have a limitation when used only to lower-bound occupied slots. For $T_\ell\in K^\times$ set $M_\ell=\operatorname{proj}_F(T_\ell P)$, a fractional lower ideal. Then $T_\ell P\subset M_\ell R$. For a lower invariant scalar metric $Q_\ell$ of totally positive weight $\gamma_\ell$, let $q_{0,\ell}$ be its extension by the sum over slots. AM–GM at the upper embeddings gives
$$
 q_{0,\ell}(T_\ell)\ge p^{-2/n}g_{Q_\ell}(M_\ell)
                  \ge \frac{p^{-2/n}}m\,\mu_{Q_\ell}(M_\ell).
$$
The first inequality uses $(T_\ell)P\subset M_\ell R$ and the determinant formula $g_{Q_\ell}(M_\ell)=(N_F\gamma_\ell)^{1/m}(N_F M_\ell)^{2/m}$. The second uses the dimension-$m$ Minkowski bound. If the true metric majorizes $\sum_\ell b_\ell q_{0,\ell}(T_\ell\,\cdot)$ for $b_\ell\ge0$, the inequality on the lattice extends to its rational span by homogeneity. Evaluating at $1$ gives $\sum_\ell b_\ell\mu_{Q_\ell}(M_\ell)\le m p^{2/n}$. A lower bound formed by charging at most $k$ occupied slots per channel is at most $km p^{2/n}$. On the native dense families with $p^{2/n}=O(1)$ and minimum $\Omega(n)$, polylogarithmic $k,m$ cannot certify that cutoff. The proof concerns sums of independent support lower bounds. It leaves joint constraints and other decompositions available. [Native family](RAMIFIED_BLOCK_TRANSFER.md)

## A proper ideal cut from several simultaneous congruences

There is another input-computable cut at rank one when the failure of several congruences pays the incumbent's energy. Let $I$ be the current fractional ideal and $U$ a verified incumbent energy. Supply scalars $c_\ell\in K^\times$ and verified nonnegative weights with $q(x)\ge\sum_\ell b_\ell\|c_\ell x\|_{\rm coeff}^2$. Compute $I_\ell=I\cap c_\ell^{-1}R$ and its integral quotient ideal $D_\ell=I_\ell I^{-1}$. The additive group $(c_\ell I+R)/R$ has size $H_\ell=N D_\ell$.

For $1<H_\ell\le2^n$, a word failing $c_\ell x\in R$ costs at least $b_\ell n/(4\log_2 H_\ell)$ in this channel. To see this, clear denominators by a positive integer $M$ and apply the modular orbit bound to $M c_\ell x\bmod M$. Its nonzero rotation subgroup has order at most $H_\ell$. For arbitrary $H_\ell$, the elementary norm bound gives the alternative $b_\ell H_\ell^{-2/n}$: the principal ideal $(c_\ell x)$ is contained in $c_\ell I+R$, of norm $1/H_\ell$. Use any certified rational lower estimate $w_\ell$ and drop predicates with $H_\ell=1$. [Modular orbit bound](ORBIT_PROJECTION_BOUND.md)

Factor the $D_\ell$ with bounded-error quantum ideal arithmetic. For every prime ideal $\mathfrak q$ in their union compute
$$
 e_{\mathfrak q}=\max\left(\{0\}\cup
 \left\{1\le t\le\max_\ell v_{\mathfrak q}D_\ell:
       \sum_{\ell:\,v_{\mathfrak q}D_\ell\ge t}w_\ell\ge U\right\}\right).
$$
If $v_{\mathfrak q}((x)I^{-1})<t$, all predicates in that sum fail simultaneously. Consequently every strict improvement lies in $I'=I\prod_{\mathfrak q}\mathfrak q^{e_{\mathfrak q}}$. A positive exponent gives a proper ideal restriction while the old incumbent stays available. This selects the prime and depth without enumerating quotient elements. Its possible prime support is exactly limited to the channel denominators, since $v_{\mathfrak q}D_\ell=\max(0,-v_{\mathfrak q}(c_\ell I))$. It requires a family of channels that actually gives a positive exponent to advance the search.

On a chain of strict restrictions each index is at least two. A surviving nonzero word of energy at most $U$ has $n$ linearly independent root rotations of the same energy, and the covolume of their span is at most $U^{n/2}$ by Hadamard. Thus in a fixed physical metric the chain terminates after at most $1+\max(0,\log_2(U^{n/2}/\operatorname{covol}_q I))$ strict restrictions from the initial ideal, with the covolume cutoff excluding all remaining improvements if it is exceeded. At each step the cumulative index before termination has polynomial bit height for polynomial-bit input, as does one additional index produced from polynomial-bit channel ideals. This charges actual successful cuts. It gives no bound on finding a new useful channel after the indicator test returns the unit ideal.

## Exact replays

At degree 16 and jump length four, three signed differences gave child energies 266 on the axis and 172, 664 and 924 on the inverse images. A winning word occupied all four slots. Independent enumeration of the full lattice confirmed 172 in 473 nodes. In the degree-eight proper-ideal example the selector received only the HNF lattice basis and its presented Gram. It recovered lag three and weight eleven. The two-dimensional searches gave 46 on the axis and 26 on the selected inverse image. Complete eight-dimensional enumeration found precisely the 16 signed rotations at energy 26. [Runnable exact checks](../code/experiments/wide_tap_replay.py)
