# A metric-adapted quadratic field and its symmetric ambient ideal

This construction transfers an arbitrary rank-one dyadic Hermitian lattice
to a quadratic field of the **same total degree**, then computes an
orthogonally split maximal-order overideal. The transfer preserves the
original metric exactly. A closest-vector correction enforces original membership in half the input dimension.

## Transferring the metric

Let $K=\mathbb Q(\zeta)$ have dyadic degree $2m$, with $m\ge2$, and put
$F=\mathbb Q(\eta)$, $\eta=\zeta^2$, $S=\mathbb Z[\eta]$. Write a rank-one
input as a fractional ideal $I\subset K$ with
\[
 q(x)=\frac1{2m}\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x),
 \qquad \alpha\in K^+\ \text{totally positive}.
 \tag{1}
\]
The original ideal may be nonprincipal. A rational $K$-basis and the trace
pairing produce this presentation without principalizing $I$. All bars
initially mean complex conjugation.

In the $F$-basis $1,\zeta$, restriction of the Hermitian form gives a
positive matrix
\[
 H=\begin{pmatrix}h_{11}&h_{12}\\
                    \bar h_{12}&h_{22}\end{pmatrix}
 \quad\text{over }F.
\]
Set
\[
 \beta_1=h_{11},\qquad
 \beta_2=h_{22}-h_{12}\bar h_{12}/h_{11},\qquad
 \delta=\beta_2/\beta_1.
 \tag{2}
\]
Equivalently, for the conductor involution $\sigma\zeta=-\zeta$,
\[
 d=\beta_1=(\alpha+\sigma\alpha)/2,\quad
 s=h_{12}/h_{11}=\zeta(\alpha-\sigma\alpha)/(\alpha+\sigma\alpha),\quad
 \delta=1-s\bar s.
\]
Completing the square, $x=x_0+\zeta x_1$ has coordinates
$a=x_0+(h_{12}/h_{11})x_1$, $b=x_1$, and
\[
 q(x)=\frac1m\operatorname{Tr}_{F/\mathbb Q}
             \bigl(\beta_1a\bar a+\beta_2b\bar b\bigr).
 \tag{3}
\]
Both $\beta_i$ and $\delta$ are totally positive elements of $F^+$.
The coordinate image $\Lambda\subset F^2$ is a full projective
$S$-lattice. Compute its projection ideals $A=\operatorname{pr}_a\Lambda$
and $B=\operatorname{pr}_b\Lambda$ by rational linear algebra and HNF.
In general $\Lambda\subset A\oplus B$ is a strict inclusion.

We now choose a quadratic field that realizes the diagonal ratio and has
an explicit maximal order. Let $\pi=1-\eta$, the unique dyadic prime
generator of $S$. The extension $F/F^+$ has ramification index two at this
prime. Therefore
\[
                   v_\pi(\delta)=2k,\qquad k\in\mathbb Z.
 \tag{4}
\]
The residue field is $\mathbb F_2$, and $\eta=1-\pi\equiv1+\pi\bmod\pi^2$.
Exactly one $\rho\in\{1,\eta\}$ makes
\[
                  u=\rho\delta/\pi^{2k}\equiv1+\pi\bmod\pi^2
 \tag{5}
\]
in $S_\pi$. Define
\[
                  E=F(\gamma),\qquad \gamma^2=\rho\delta.
 \tag{6}
\]
This is genuinely quadratic. Indeed $\theta=\gamma/\pi^k$ satisfies
$\theta^2=u$, and $\theta-1$ is a root of
$X^2+2X+1-u$. Its constant coefficient has $\pi$-valuation one and its
linear coefficient has valuation $v_\pi(2)=m\ge2$, so this polynomial is
Eisenstein.

Extend conjugation by $\bar\gamma=\gamma/\rho$, and let $\tau$ fix $F$
and send $\gamma$ to $-\gamma$. These commuting involutions satisfy
\[
                     \gamma\bar\gamma=\delta.
 \tag{7}
\]
At every embedding the extended bar agrees with complex conjugation because
$|\gamma|^2=|\rho\delta|=\delta>0$, so the conjugate of $\gamma$ is
$\delta/\gamma=\gamma/\rho$. The relative field norm is
$N_{E/F}(\gamma)=-\rho\delta$.

Equip $E$ with
\[
 q_E(z)=\frac1{2m}\operatorname{Tr}_{E/\mathbb Q}
                         (\beta_1z\bar z).
 \tag{8}
\]
The map $\Phi(x)=a+\gamma b$ is an $F$-linear rational isometry from
(1) to (8). Taking the relative trace cancels its cross terms and gives
(3). Thus $\Phi(I)$ has exactly the original vectors, congruences and
energies, in a field of the same rational degree $2m$.
The child field $F$ retains its dyadic cyclotomic action for every input.

## Computing the maximal-order symmetric ambient ideal

Define the fractional $S$-ideal
\[
 J=\{b\in F:\delta b^2\in S\}
   =\prod_{\mathfrak q}
          \mathfrak q^{\,\lceil-v_{\mathfrak q}(\delta)/2\rceil}.
 \tag{9}
\]
These valuation bounds define a fractional ideal by imposing a lower bound on each $v_{\mathfrak q}(b)$.
We claim the full maximal order is
\[
                            O_E=S\oplus\gamma J.
 \tag{10}
\]

At the dyadic prime, the Eisenstein argument above makes $\theta-1$ a
uniformizer of the totally ramified quadratic local extension. Hence its
integer ring is $S_\pi[\theta]=S_\pi\oplus\theta S_\pi$. Equation (4)
gives $J_\pi=\pi^{-k}S_\pi$, proving (10) there.

At an odd prime $\mathfrak q$, trace projections are integral because
$2$ is a unit. An integral element $z$ has
$(z+\tau z)/2\in F\cap O_{E,\mathfrak q}=S_{\mathfrak q}$, and its other
component is $\gamma b$. This component is integral exactly when its
square $\rho\delta b^2$ lies in $S_{\mathfrak q}$. This equivalence follows
by squaring in one direction and by using the monic equation in the other direction,
$X^2-\rho\delta b^2$. This is precisely $b\in J_{\mathfrak q}$.
The local equalities at every prime prove (10) globally.

Set
\[
             D=A+J^{-1}B,\qquad
             M=DO_E=D\oplus\gamma DJ.
 \tag{11}
\]
This is a genuine fractional ideal of the maximal order. Since $D\supset A$
and $DJ\supset B$, it contains $\Phi(I)$. It is $\tau$-stable and its two
displayed summands are orthogonal for (8). Consequently
\[
 \mu_{q_E}(M)=
 \min\!\left\{
   \min_{0\ne a\in D}\frac{\operatorname{Tr}_{F/\mathbb Q}
                                      (\beta_1a\bar a)}m,\
   \min_{0\ne b\in DJ}\frac{\operatorname{Tr}_{F/\mathbb Q}
                                      (\beta_2b\bar b)}m
      \right\}.
 \tag{12}
\]
Thus the ambient minimum uses two ordinary rank-one problems over the
original lower field $F$. No lattice algorithm over the possibly
noncyclotomic $E$ is being invoked.

An order preserving the transferred original lattice is also explicit.
Represent multiplication by $\gamma$ in a rational integer-lattice basis
of $\Phi(I)$ and clear its matrix denominators with an integer $h>0$.
Then $h\gamma\,\Phi(I)\subseteq\Phi(I)$. Its integer characteristic
polynomial proves that $h\gamma$ is integral, so $S[h\gamma]\subseteq O_E$
is an order and $\Phi(I)$ is a rank-one fractional ideal of that order.
This does not imply $\tau\Phi(I)=\Phi(I)$.

All field and lattice data have polynomial written height. Equations
(2) use a bounded number of operations in $F$. The absolute value of $k$ is polynomially bounded,
and powers of $\pi$ of exponent $O(|k|)$ have polynomial coefficient
height. Factoring the fractional principal ideal $(\delta)$ in the known
dyadic ring $S$ computes (9). It suffices to factor the integer norms of
an integral numerator and denominator and factor the relevant defining
polynomials over finite fields. This preprocessing has expected polynomial bit cost with quantum integer factoring and verifiable finite-field factorizations. The remaining operations are deterministic once the ideal factorization is supplied. [Shor’s factoring algorithm](https://arxiv.org/abs/quant-ph/9508027)

The tower basis $1,\gamma$ over $F$ suffices throughout. Formula (10)
supplies an actual integer basis through a basis of $J$, so no
maximal-order oracle for $E$ is required. Ideal sums, products, inverses,
the map $\Phi$, the inclusion $\Phi(I)\subset M$, its finite index and
the rational Gram matrices use polynomial-bit linear algebra and HNF.
The inclusion is represented by a basis matrix even when its index is exponentially large.

For a rank-one action supplied in an integral Gram basis, the scalar orbit of any nonzero basis vector gives a rational field basis. Solving the trace-pairing equations in this basis recovers $\alpha$. Invariance identifies multiplication by $\zeta^{-1}$ as the adjoint of multiplication by $\zeta$, and positivity of the Gram matrix gives total positivity. Degree two is an ordinary two-dimensional lattice problem.

## Closest-vector correction in the original lattice

Write $L$ for the transported lattice in coordinates $(u,v)$, with orthogonal energy
$q(u,v)=q_1(u)+q_2(v)$. In rank one,
$q_1(u)=\operatorname{Tr}_{F/\mathbb Q}(d u\bar u)/m$ and
$q_2(v)=\operatorname{Tr}_{F/\mathbb Q}(d\delta v\bar v)/m$.
The following argument holds for any such orthogonal block coordinates over $F$.

Put $A=\operatorname{pr}_uL$, $B=\operatorname{pr}_vL$ and
$C_2=\{v:(0,v)\in L\}$. For a specified nonzero $u\in A$, integer linear algebra
finds one lift $(u,v_u)\in L$. The exact minimum in that fiber is

$$
 \boxed{\Phi_1(u)=q_1(u)+\min_{c\in C_2}q_2(v_u+c).}
 \tag{T1}
$$

An attaining closest point supplies an original lattice vector. The lift fixes the closest-vector target $-v_u$. The zero fiber uses nonzero SVP in
$C_2$. Interchanging the blocks gives the second formula
$\Phi_2(v)=q_2(v)+\min_{c\in C_1}q_1(u_v+c)$, where
$C_1=\{u:(u,0)\in L\}$.

Here is a stopping rule requiring no symmetry of $L$. Enumerate all nonzero
$u\in A$ with $q_1(u)<t_1$ and all nonzero $v\in B$ with $q_2(v)<t_2$,
price their fibers, and price both nonzero pure fibers. If the best returned
energy $U$ satisfies

$$
                         U\le t_1+t_2,                 \tag{T2}
$$

then $U=\mu(L)$. Indeed, any unexamined mixed point has both component
energies at least the respective thresholds. When original energies and
$U$ are integers, the weaker strict condition $U-1<t_1+t_2$ suffices.
If a certified lower bound $d_2\le\mu_{q_2}(B)$ is available, listing only the
first projection and both pure fibers suffices under
$U\le t_1+d_2$, with the same integer refinement. A one-list
$U\le2t$ argument requires an additional original-lattice isometry
exchanging the two blocks. This property can be checked separately on the original lattice.

For fixed original ring rank $r$, these are $F$-block problems of rank at
most $r$, hence integer dimension at most $rm$. Projection, kernels,
original lifts and Gram matrices are computed by exact rational linear
algebra and HNF. The correction statement applies whenever the supplied
orthogonal $F$-block construction is valid. The common scalar field construction (6) uses rank one. Its total cost includes both projected lists, every affine
CVP call, and the pure-fiber calls. Fixed $r$ alone does not bound their
cost independently of $m$.

## A weighted example with an exact correction

Take $F=\mathbb Q(i)$, $K=\mathbb Q(\zeta_8)$,
$I=\mathbb Z[\zeta_8]$, and weight $\alpha=3+\sqrt2$. For
$x=a+\zeta_8 b$, $a,b\in\mathbb Z[i]$, put

$$
 d=3,\qquad s=(1+i)/3,\qquad \delta=7/9,\qquad
 u=a+s b,\quad v=b.
$$

Then exactly

$$
 q(x)=3(|a|^2+|b|^2)+2\operatorname{Re}((1+i)b\bar a)
     =3|u|^2+\frac73|v|^2.
$$

Let $\theta^2=7i$. The field $E=F(\theta)$ has
$\mathcal O_E=\mathbb Z[i]+\theta\mathbb Z[i]$ and discriminant $12544$.
The field identification is $(u,v)\mapsto u+\theta v/3$, and

$$
 D=\tfrac13\mathbb Z[i],\qquad M=D\mathcal O_E,\qquad
 L=\left\{a+\frac{1+i+\theta}{3}b:a,b\in\mathbb Z[i]\right\}.
$$

Thus $[M:L]=9$, $A=D$, $B=\mathbb Z[i]$ and
$C_2=3\mathbb Z[i]$ in the $(u,v)$ coordinates. The metric on $E$ is
$(3/4)\operatorname{Tr}_{E/\mathbb Q}(z\bar z)$.
Consequently $\mu(M)=1/3$, attained by $\pm1/3,\pm i/3$.
One can see which integrality condition the ambient ideal relaxes. For
$\kappa=(1+i+\theta)/3$ one has
$\theta\kappa=(1+i)\kappa+5i/3\notin L$.

For any prescribed nonzero $u=A_0/3$, $A_0\in\mathbb Z[i]$, let
$b$ be the Gaussian integer obtained by centering each coordinate of
$(-1+i)A_0$ modulo $3$ into $\{-1,0,1\}$. Then

$$
 a=\frac{A_0-(1+i)b}{3}\in\mathbb Z[i],\qquad
 \boxed{\Phi_1(A_0/3)=\frac{|A_0|^2+7|b|^2}{3}.}       \tag{T3}
$$

This solves the affine CVP because the admissible $b$ form the single
coset $(-1+i)A_0+3\mathbb Z[i]$. Correction takes two independent rational
nearest-integer roundings, with bit cost polynomial in the written input.
For the shortest projection $u=1/3$, it gives $a=1$, $b=-1+i$ and
$\Phi_1(u)=5$, including a correction term of $14/3$. The next projected
shell $u=(1+i)/3$ gives $a=0,b=1$ and energy $3$.
In fact $\mu(L)=3$, with exactly eight shortest vectors, the images of the
$\zeta_8$ roots. The smallest eigenvalue gives
$q(x)\ge(3-\sqrt2)(|a|^2+|b|^2)$, and integer total norm at least two costs
strictly more than three. Alternatively (T3) optimizes this example by
nine Gaussian residue classes, with the nonzero zero-fiber case treated
separately. In this chart the original scalar action has matrix $\begin{pmatrix}s&7i/9\\1&-s\end{pmatrix}$.

## Input-only native computations

In coefficient norm there is also a literal quadratic enlargement of the original field. Adjoin $\xi$ with $\xi^2=\zeta$ and use the order-four isometry $g(\xi)=\xi^{1+n}$, where $n=[K:\mathbb Q]$. Its square is the deck involution and its restriction to $K$ sends $\zeta$ to $-\zeta$. Its fixed field is $F$ of degree $n/2$, and averaging an original word over the four powers of $g$ returns its even component. The integral fixed lattice of the upstairs coefficient ring has shortest vector $1$. This gives an input-derived first target for (T1).

For the native prime ideal, write
$f=a(Y)+Xb(Y)$, $Y=X^2$, $\eta=\omega^2$, and
$Q=\ker(\operatorname{ev}_\eta)$ in degree $m=n/2$.
Here $q_1,q_2$ are coefficient norm, $A=B=\mathbb Z[Y]/(Y^m+1)$, and
$C_2=Q$. A specified lower shell point $b$ gives the explicit affine target
$a(\eta)=-\omega b(\eta)\pmod p$.

The replay starts from $(n,p,\omega)$ and tries budgets $1,2,\ldots,6$, with pure-child checks and
all necessary lower shell root orbits. It loads no saved minima. Multiplying
by $X$ interchanges component energies, so the smaller mixed component has
energy at most half the budget. Signed child-root rotation transports both
the shell point and its affine correction, covering every equivalent
label. [Executable replay](../code/experiments/extension_fiber_pricing.py)

| Input $(n,p,\omega)$ | Exact NO budgets | First hit | Total prices | Component energies |
|---|---|---:|---:|---|
| $(64,67073,1266)$ | $1,2,3$ | $4$ | $7$ | $(3,1)$ |
| $(128,4294968833,3579871529)$ | $1,2,3,4,5$ | $6$ | $200$ | $(4,2)$ |

Returned original words are, respectively,
$-X+X^4+X^{24}+X^{42}$ and
$-1-X-X^{65}-X^{78}+X^{110}+X^{114}$.
Every smaller budget is exhaustively excluded. The price counts by budget
are $(1,2,2,2)$ and $(1,2,2,65,65,65)$, including one pure-child price per
budget. In degree $128$ each of the final three budgets prices all $63$
energy-two orbit representatives and the one energy-one representative,
covering $8192$ root-equivalent mixed target labels per budget. Energy-three
projected shells are available but are unnecessary for these two inputs.

Corrections through squared energy six use exact meet-in-the-middle with
signed distinct-coordinate unit halves of energies at most three. Caps
four, five and six use splits $(2,2),(2,3),(3,3)$. Actual combined squared
norm is checked, including coefficient-two points and cancellations, and
zero is excluded. Independent dense brute force verifies all $91$ cap and
target pairs in a smaller test. The two runs stored $41729$ and $341505$ half-points, respectively.
All native root rotations of the returned words were verified. The
worst-case price counts through cap six are $724$ and $2804$. At this fixed cap the implementation uses $O(m^3)$ storage and $O(m^8)$ arithmetic work in the worst case.

## Polynomial-time affine correction on every native split prime

The native chart can be changed so that **each opposite affine CVP has polynomial bit complexity**. Let \(S=\mathbb Z[Y]/(Y^m+1)\), \(\theta=\omega^2\bmod p\), and \(J_0=\ker(\operatorname{ev}_\theta)\). Choose the centered integer \(k\equiv-\omega/(1-\theta)\bmod p\). Define
\[
 t=k(1-Y),\qquad w=1+t\bar t,\qquad
 z=a-tb,\qquad z'=Yb-ta.
\]
The choices depend solely on the input. Because \(t+Y\bar t=0\), multiplication by \(X\) sends \((z,z')\) to \((z',Yz)\). Here \(X^2=Y\). Both projections of the native ideal are exactly \(J_0\). Indeed \(z(\theta)=a(\theta)+\omega b(\theta)\) and any prescribed \(z\in J_0\) lifts with \(a=z,b=0\). Orthogonality of the two rows gives
\[
 q(a+Xb)=q_{1/w}(z)+q_{1/w}(z'),\qquad z'+tz=Ywb,
\]
where \(q_h(c)=m^{-1}\operatorname{Tr}_{F/\mathbb Q}(h c\bar c)\). Consequently \(J_0\oplus XJ_0\), with trace weight \(1/w\) from \(F\), is a symmetric ideal containing the transformed input. Its two summands have the same metric, so its minimum needs only **one** lower-field SVP.

For a supplied nonzero \(z\in J_0\), *every* \(b\in S\) is feasible with \(a=z+tb\). The original price is
\[
 q_{1/w}(z)+\min_{b\in S}q_w(b-y),\qquad y=-\bar t z/w .
\]
To compute it, write errors \(e_i=b_i-y_i\) in the polynomial coefficient basis. The free-lattice objective is
\[
 \sum_i e_i^2+k^2\left((e_0+e_{m-1})^2+
                       \sum_{i=1}^{m-1}(e_i-e_{i-1})^2\right).
\]
Every optimum has \(|e_i|\le m/2\). Otherwise, after sorting the absolute errors and adjoining zero, there is a gap greater than one half. Shift all integer coordinates above this gap one step toward their respective target coordinates. Every affected unary square strictly decreases. Across the gap, moving the larger signed error one step reduces the squared difference because the signed separation in that direction exceeds one half. For two high endpoints the signed errors are aligned, leaving the difference fixed, or opposed, with total magnitude greater than one and a two-unit shift reducing the square. This contradicts optimality. At \(z=0\), the nonzero price is \(1+2k^2\). Indeed \((1-Y)b\ne0\) for \(b\ne0\) and its coefficient sum is even, so its energy is at least two. The choice \(b=1\) attains equality for \(m\ge2\).

Compute \(y\) exactly by rational linear algebra. There are at most \(m+1\) integral labels per coordinate in the resulting intervals. For each possible first label, run the minimum-cost path dynamic program along the consecutive differences, then add the closing-edge cost and take the best endpoint. Backtracking gives \(b\), hence an original witness. The cost is \(O(m^4)\) arithmetic operations of polynomial bit length in the input and \(z\). In particular the number of labels is independent of the numerical prime, target and energy budget. [Exact cycle correction and cross-checks](../code/experiments/native_cycle_correction.py)

This change pays for an entire affine fiber of the original prime in one deterministic polynomial-time calculation. The shortest word of \(J_0\) in weight \(1/w\) supplies an input-derived first target. Pricing further projected words still requires their acquisition and a coverage certificate. A small squared length in the symmetric ideal bounds only one term of the joint objective.

One can also search an entire rational affine space of extension components at once. Let \(V\subset F\) be a specified affine space of rational dimension \(j\), and fix an original energy cap \(B_0\). Take \(j\) coefficient positions on which the projection of \(V\) is injective, by row reduction. At every such position, an affordable original word has
\[
 z_i\in\{c-ke: c,e\in\mathbb Z,\ |c|\le\lfloor\sqrt{B_0}\rfloor,\quad |e|\le 2\lfloor\sqrt{B_0}\rfloor\}.
\]
This holds also on the signed wrap. The alphabet has \(O(1+B_0)\) elements regardless of \(k\). Enumerate its tuples at the selected positions, reconstruct the one point of \(V\) for each tuple, test integral membership in \(J_0\), and apply the cycle price. This decides the bounded original problem over **all** residuals in \(V\) in \((O(1+B_0))^j\operatorname{poly}(S_{\rm in},\mathrm{bits}(V))\) time. In particular a shortest extension vector \(g\) supplies the space \(gF'\) for each chosen small subfield \(F'\subset F\). The whole family of scalar multiples is tested with no bound on the scalar denominator or numerical size. For native polynomial budgets and polylogarithmic \(j\) this gives quasipolynomial total work for that family. Containment of a minimizing residual in one of the selected spaces is an additional coverage condition.

## Total cost of the affine recursion

Both listing and decision can be implemented with degree descent, including the cost of finding projected components. Start with an affine translate of a rank-\(r\) lattice and a rational squared-energy cap \(B_0\). Complete the Hermitian square over the half-degree field. At rank \(r\) this replaces \(a\) by \(a+G_{11}^{-1}G_{12}b\) and gives the Schur complement metric to \(b\). Apply the same linear map to the translate. Both projections and both opposite kernels have rank \(r\) over the lower field.

Recursively list both affine projections through \(B_0/2\), including zero when present. For each returned component \(s\), find one exact lift and recurse on the opposite affine fiber at cap \(B_0-q_i(s)\). A listing node lists its fibers. A decision node needs only a witness and may stop on its first hit. A nonzero requirement propagates to the opposite fiber only when \(s=0\). Every admissible pair has at least one component in a half-cap list. To list without duplicates, emit from the smaller component with a fixed axis taking ties. Every recursive call halves the degree.

Let \(K_j\) be the largest cardinality of either projected half-cap ball over actual invocations at depth \(j\), and let \(L_0\) bound outputs per terminal listing call. There are at most \(2+2K_j\) children per node. Each nonterminal output charges to a fiber output one level below, so expanding an output costs at most an extra factor equal to the depth. In terminal dimension at most \(2r\), fixed-dimensional convex integer quadratic feasibility in coordinate boxes lists a ball with polynomial bit cost per output by coordinate-prefix bisection. A nonzero feasibility test can separately impose a strict sign on each possible nonzero coordinate.

For \(h=O(\log n)\) levels the total threshold cost is bounded by
\[
 n^{O_r(\log n)}\operatorname{poly}_r(S_{\rm in})(1+L_0)
               \prod_{j<h}(2+2K_j).
\]
Here \(S_{\rm in}\) includes the written length of the rational cap and affine translate. HNF, determinants, linear solves and fixed-rank Schur complements bound the child bit height by the parent height times a polynomial in the dimension, with an additive polynomial in that dimension. Returned point heights obey the same bound by the inverse Gram matrix and the energy cap. Iteration over the tower gives the displayed bit overhead. The algorithm uses the orthogonal coordinates directly at recursive nodes. [Hildebrand and Köppe, Theorem 1.1](https://arxiv.org/abs/1006.4661)

For integral top energy, double budgets from one until the first hit, then bisect. This costs polynomially many threshold calls, all at budgets less than twice the true squared minimum. Polynomial bounds in \(n\) on the projected counts and on the terminal listing sizes suffice for quasipolynomial total time. Uniform control of these counts must include the affine descendants.

## The remaining total-cost condition

In the ordinary coefficient split used in the two input-only replays, for inputs with $\mu(P)>n/64$, any enumeration certificate
using (T2) must have at least one threshold larger than $n/128$ when
$U\ge\mu(P)$ (the integer refinement changes only an additive constant).
The corresponding projection is the whole coefficient ring of degree
$m=n/2$. Its binary words of weight $\lfloor n/256\rfloor$ already provide

$$
 \frac1{2m}\binom{m}{\lfloor n/256\rfloor}
                         =\exp(\Omega(n))
$$

as a lower bound on the number of projected root orbits below that threshold. Thus the original fibers and
their half-dimensional targets are exact and input-derived, but listing
all cheap projections by this stopping rule is not uniformly
quasipolynomial. The remaining requirement is an input-dependent choice of charts or a way to price enough fibers jointly within the total bound. [Dense split-prime family](RAMIFIED_BLOCK_TRANSFER.md)

The native split-prime selector returns a Gaussian target from the prime and root and checks its exact fiber price. Its two search bounds depend on the numerical modulus or the integer half-energy ball. [Selection theorem and replay](NATIVE_TARGET_SELECTION.md)
