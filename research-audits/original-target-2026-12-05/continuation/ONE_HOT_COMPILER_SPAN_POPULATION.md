# Full-span enumeration on the canonical one-place outputs

For every canonical one-place SVP output with nonzero row that retains a nonzero word through its prescribed cap, **both the primal and dual balls strictly below their respective final successive minima contain at least $n^{\Omega(n)}$ words**. This includes the free two-track outputs from arbitrary rank-one sources. The Rudin–Shapiro output already has a product of final primal and dual squared minima at least of order $n^3$ at its published cap. These conclusions concern the endpoint, so changing the intermediate continuation steps preserves them. The construction and its polynomial bit bounds are in [Exact SVP with one exceptional Fourier place](../../../ONE_HOT_FOURIER_PLACE.md).

## A computable lower bound outside the exact kernel

Let $K=\mathbb Q(\zeta_{2n})$, $R=\mathbb Z[\zeta_{2n}]$, with dyadic $n\ge4$, and use the normalized trace coefficient norm on $R^s$. Let $a\ne0$ be an integral row, $c=\sum_i a_i\bar a_i\in K^+$ and $\mathfrak a=\sum_i a_i R$. For a totally positive $w\in K^+$ put $H_t=I+twa^*a$, $0\le t\le1$. Every $y\in R^s$ with $z=ay\ne0$ satisfies

\[
 q_{H_t}(y)\ \ge\
 \left(N_{K/\mathbb Q}(tw+c^{-1})\, N(\mathfrak a)^2\right)^{1/n}.
 \tag{1}
\]

Indeed pointwise Cauchy–Schwarz bounds the coefficient-norm integrand by $|\sigma z|^2/\sigma c$ from below. Apply AM–GM to $\sigma(tw+c^{-1})|\sigma z|^2$ over all $n$ embeddings. Since $(z)\subseteq\mathfrak a$, its absolute norm is at least $N(\mathfrak a)$. For rational $t$, comparison of the right-hand side with a rational cap requires only rational arithmetic after raising both sides to $n$. At a stage where (1) strictly exceeds the energy of a supplied kernel word, minimization reduces exactly to the saturated kernel with its inherited coefficient metric. The integral kernel can be computed from the supplied row. Its lower-dimensional SVP still has to be solved.

## Every output of the canonical construction

At $t=1$, retain the published choices $T\ge1$, $C=\lceil\sqrt T\rceil$, $A\ge\max(1,\sum_i\|a_i\|_1)$, $W=nCA$, and $w_0\ge n(T+1)W^{n-2}$ at the two exceptional embeddings. At each of the other $n-2$ embeddings, $\sigma(w+c^{-1})\ge A^{-2}$. With $N(\mathfrak a)\ge1$, (1) gives

\[
 q_H(y)\ge [w_0^2 A^{-2(n-2)}]^{1/n}
 \ge n^{2-2/n}(T+1)^{2/n}C^{2(n-2)/n}
 \ge n^{2-2/n}T\qquad (ay\ne0).
 \tag{2}
\]

Write $N=sn$. A full real span must contain at least one word outside the kernel, so (2) lower-bounds $\lambda_N(H)^2$. Let $x\ne0$ be any retained kernel word with energy $q_H(x)\le T$. Some element of any dual spanning set pairs nontrivially with $x$. Integrality and metric Cauchy–Schwarz give $\lambda_N(H^{-1})^2\ge1/q_H(x)$. Hence the product of the two squared final minima is at least $n^{2-2/n}T/q_H(x)$. The statement concerns $a\ne0$ and a nonempty retained nonzero ball, as occurs in the SVP application. Multiplying the whole Gram by a common rational scalar preserves the product and the population.

There is a lower bound on the **actual primal list size** independently of how the dual spanning probes were found. The $n$ vectors $x_j=\zeta^j x$, $0\le j<n$, have equal energy and are rationally independent by irreducibility. Choose independent uniform integers $b_j\in[-b,b]$, with $b=\lfloor\sqrt n/4\rfloor$. The resulting words are distinct, and the cross terms have expectation zero. Thus

\[
  \mathbb E\,q_H\!\left(\sum_j b_j x_j\right)\le n b^2 T\le n^2T/16 .
\]

For dyadic $n\ge4$, $n^{2/n}\le2$. Markov's inequality puts at least half of the $(2b+1)^n$ words strictly below the last-radius lower bound (2). This is $n^{\Omega(n)}$ as $n\to\infty$. A procedure that explicitly lists this full ball must produce these entries. A shortest-vector search can instead exploit the kernel or structure in the list. The [independent transference audit](ONE_HOT_TRANSFERENCE_AUDIT.md) gives a different obstruction even when the primal cap is reduced to the first minimum, on a class-selected subfamily.

## The dual ball also has a large population

Write $D=N(w+c^{-1})^{1/n}N(\mathfrak a)^{2/n}$, the exact right-hand side of (1) at $t=1$. In coefficient coordinates, integral dual covectors are $R^s$ with squared norm $q_{H^{-1}}$. They contain the rank-$n$ sublattice

\[
 \Gamma=\{a^*z:z\in(\overline{\mathfrak a})^{-1}\}.
\]

Indeed $\bar a_i z$ is integral in every lane. At each embedding $a^*$ is an eigenvector of $H^{-1}$ of eigenvalue $(1+wc)^{-1}$. Hence the induced squared norm on $z$ is the coefficient trace norm with weight $c/(1+wc)=(w+c^{-1})^{-1}$. The fractional parameter ideal has ordinary coefficient covolume $1/N(\mathfrak a)$ since $R$ has covolume one. Multiplication by the positive metric square root changes covolume by $N(w+c^{-1})^{-1/2}$. Consequently $\Gamma$, in its own $n$-dimensional dual metric, has covolume $D^{-n/2}$.

A ball of radius $1/(4\sqrt T)$ in that metric contains a cube of side $1/(2\sqrt{nT})$. Averaging the population of its translates over a fundamental domain shows that some translate contains at least

\[
 \left(\frac{D}{4nT}\right)^{n/2}
 \ \ge\ \frac{n^{n/2-1}}{2^n}
\]

points of $\Gamma$, where the last step uses the lower bound on $D$ proved in (2). Subtract one of those points from all of them. The differences are distinct covectors of dual energy at most $1/(4T)$, strictly below $\lambda_N(H^{-1})^2\ge1/T$. Thus every procedure explicitly listing a complete dual ball through a spanning set must visit $n^{\Omega(n)}$ dual words even if it only seeks one primal minimum. A procedure can seek independent probes directly or work with the quotient by $\Gamma$; the population lower bound concerns literal full-ball listings.

## The unmodified Rudin–Shapiro example

For the published row $a=(P,Q)$, $c=2n$, $A=2n$, $T=n$ and $W=2n^2\lceil\sqrt n\rceil\ge 2n^{5/2}$. There are $n-2$ cold embeddings with $w+c^{-1}\ge1/(2n)$. From (1) and the specified $w_0$,

\[
 \lambda_{2n}(H)^2\ge\frac{(1+2n w_0)^{2/n}}{2n}
 \ge\frac{[2n^2(n+1)(2n^{5/2})^{n-2}]^{2/n}}{2n}
 =\Omega(n^4).
\]

The published first shell supplies a kernel word of energy $n$. This gives $\lambda_{2n}(H)^2\lambda_{2n}(H^{-1})^2=\Omega(n^3)$. In this example the large primal population can also be seen directly. The kernel contains all $(Qz,-Pz)$ with $z\in R$, of energy $2n\|z\|_0^2$. A coefficient box of side proportional to $n$, with a sufficiently small absolute constant, fits below the last radius. The same example has an explicit shortest shell of $2n(n-1)$ dense words. [Rudin–Shapiro construction and exact first shell](../../../ONE_HOT_FOURIER_PLACE.md#a-rank-two-example-with-dense-shortest-vectors)

## What can be inferred for one scalar track

For $s=1$ a nonzero scalar row has zero kernel, so (2) and a retained kernel word cannot be combined. The primal and dual first minima each equal their respective final minima by rotation. Write their squared values as $\mu(h)$ and $\mu(h^{-1})$, and put $g=N(h)^{1/n}$. Whenever $h\ge1$ embeddingwise,

\[
 \frac{\mu(h)}{g}\le \mu(h)\mu(h^{-1})\le\mu(h).
\]

The lower bound follows from AM–GM and integrality of the norm of a nonzero coefficient word. The upper bound tests the unit $1$ in the dual metric. For the rational one-place profiles with exceptional weights in $[T,T+2/n^2]$ and all others in $[1,1+2/n^2]$, $g=T^{2/n}(1+O(n^{-2}))$ uniformly. Thus for $T=\exp(o(n))$ the product equals $(1+o(1))\mu(h)$. The existing four-term estimate gives a lower limit of five at $T=2^{\lceil\sqrt n\rceil}$. [Scalar one-place profiles](../../../ONE_HOT_UNIT_OBSTRUCTION.md)

There is also an endpoint test for the **entire scalar path**. Write $h_t=1+t(h-1)$, $P(t)=\mu(h_t)\mu(h_t^{-1})$. Monotonicity of the primal minimum and the dual test vector $1$ give

\[
    P(1)\le\sup_{0\le t\le1}P(t)\le\mu(h)\le gP(1).
\]

For $T=\lceil e^{cn}\rceil$ and fixed $c>0$, the factor $g$ is bounded independently of $n$. Consequently, a polylogarithmic bound on the path product in this family is equivalent, up to absolute factors depending on $c$, to a polylogarithmic coefficient-energy word that cancels exponentially precisely at the exceptional place. More explicitly, if the endpoint product is bounded by $B=B(n)$, a minimizing $x\ne0$ has $\|x\|_1\le\|x\|_0^2\le\mu(h)\le Bg=O_c(B)$ and

\[
   0<|x(e^{\pi i/n})|\le\sqrt{n Bg/(2T)}.
\]

Conversely, any word of coefficient energy at most $k$ with evaluation of squared magnitude at most $nk/(2T)$ gives primal energy at most $(2+2/n^2)k$, hence the same upper bound on the whole path product. In particular a constant $B$ on an infinite sequence of degrees would produce nonzero sums of a bounded number of $2n$-th roots, exponentially small in $n$. This formulation identifies the arithmetic input a scalar continuation bound would require. It gives no growing lower bound for scalar products. The general short-sum literature studies the dependence on the number of terms and the order of the roots. [Kalogirou, *Small sums of roots of unity*](https://arxiv.org/abs/2607.06098)
