Tensoring over \(\mathbb Z\) does preserve the desired energy power on
diagonal pure tensors. Keeping only a small same-field symmetric power
changes the objective. The exact algebra distinguishes these operations.
Neither observation alone settles the full quantum algorithm target.

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\),
\(\Gamma=\operatorname{Gal}(K/\mathbb Q)\), and
\(t=\operatorname{Tr}_{K/\mathbb Q}/n\). If
\(q(v)=t(h(v,v))\), the ordinary Euclidean tensor product satisfies

\[
q^{\otimes k}(v^{\otimes k})=q(v)^k.
\tag{1}
\]

The rational scalar algebra has an explicit decomposition

\[
\Phi:K^{\otimes_{\mathbb Q}k}\overset\sim\longrightarrow
 \prod_{(\tau_2,\ldots,\tau_k)\in\Gamma^{k-1}}K,
\qquad
\Phi(x_1\otimes\cdots\otimes x_k)_\tau
 =x_1\tau_2(x_2)\cdots\tau_k(x_k).
\tag{2}
\]

It is an isomorphism because \(K/\mathbb Q\) is Galois and separable;
the \(k=2\) evaluation maps give all \(n\) embeddings over the first
factor, and induction gives (2). The exact trace identity is

\[
\prod_{j=1}^k t(a_j)
 =\frac1{n^{k-1}}\sum_{\tau\in\Gamma^{k-1}}
 t(a_1\tau_2(a_2)\cdots\tau_k(a_k)).
\tag{3}
\]

For \(a_j=h(v,v)\), all summands are nonnegative. Equation (1) is
the **average over every twisted component**, not the energy in just
the identity-twist component. In rank one the latter is
\(t(h(v,v)^k)\). For general ring rank \(r\), a rational component
is a tensor of \(k\) twisted \(K\)-spaces of dimension \(r\), hence
has dimension \(r^k\). Over the first scalar copy of \(R\), the
whole tensor has rank \(r^kn^{k-1}\). These counts also apply to
nonfree input modules after passing to their rational spaces; no
principal-ideal assumption is used.

There is an integral compatibility condition in (2). The image of
\(R^{\otimes_{\mathbb Z}k}\) has index

\[
\boxed{\left[\prod_{\Gamma^{k-1}}R:
        \Phi(R^{\otimes k})\right]
       =n^{(k-1)n^k/2}.}
\tag{4}
\]

Indeed \(|\operatorname{disc}R|=n^n\), obtained directly from the
derivative of \(X^n+1\). The tensor-product trace Gram determinant
is \(|\operatorname{disc}R|^{k n^{k-1}}\); the product order's
trace Gram determinant is
\(|\operatorname{disc}R|^{n^{k-1}}\). Their ratio is the square
of the index, giving (4). Thus the rational decomposition is not an
independent product of integral lattices. Its cokernel is 2-primary.
The size of this index is not a runtime lower bound: linear membership
and finite congruences can be processed with integer normal forms.
They must nevertheless remain in the algorithm.

The smallest example is \(R=\mathbb Z[i]\), \(k=2\):

\[
\Phi(a\otimes b)=(ab,a\bar b),\qquad
\Phi\!\left(\frac{1\otimes1-i\otimes i}{2}\right)=(1,0).
\]

For the standard metric the product-side energy is
\((|z_1|^2+|z_2|^2)/2\). The relaxed tuple \((1,0)\) has
energy \(1/2\), while the genuine integral tensor lattice is
\(\mathbb Z^4\) with minimum one. Its preimage has half-integral
coordinates. Componentwise optimization without compatibility therefore
already changes SVP on a free rank-one input of degree two.

Keeping only the identity twist also fails to preserve the ordering
of original vectors. Take \(K=\mathbb Q(\zeta_8)\),
\(\alpha=9-4\sqrt2\), and \(q(x)=t(\alpha x\bar x)\) on \(R\).
This is an integral positive metric of ring rank one. In the coefficient
basis its Gram matrix is

\[
G=\begin{pmatrix}
9&-4&0&4\\-4&9&-4&0\\0&-4&9&-4\\4&0&-4&9
\end{pmatrix}.
\]

For \(x=1\) and \(y=1+\zeta_8\),

\[
q(x)=9<10=q(y),\qquad
t((\alpha x\bar x)^2)=113>102=t((\alpha y\bar y)^2).
\tag{5}
\]

The four twisted energies, ordered by automorphisms
\(\zeta\mapsto\zeta^a\), \(a=1,3,5,7\), are respectively

\[
(113,49,49,113),\qquad(102,98,98,102).
\]

Their averages are \(81=9^2\) and \(100=10^2\), as (3) requires.
The same-field rank-one squared metric is
\(\alpha^2=113-72\sqrt2\); its lattice minimum is 51, whereas
the original lattice minimum is nine. The existing exact quartic
reduction verifies both minima. Thus \(L\otimes_R L\), with this
same-field metric, is not an SVP tensorization with minimum \(9^2\).

All calculations, including the full \(16\times16\) metric transport,
are checked in [tensor_etale.py](../code/experiments/tensor_etale.py) and its
[data](../code/experiments/tensor_etale.json). The integral indices at degrees
two, four and eight agree with (4). A further tuple independently
minimizing the quartic components has energies \((51,49,49,51)\)
and average 50; its preimage under \(\Phi\) has half-integral
coordinates. No minimum of the genuine quartic \(\mathbb Z\)-tensor
lattice is asserted or needed for that incompatibility check.

For \(k=O(\log n)\), retaining the full tensor and all twisted
components has quasipolynomial dimension and permits explicit exact
algebraic processing. This is a positive construction preserving (1),
with finite integral compatibility data. It does not retain bounded
ring rank in a single cyclotomic field, and minimizing over arbitrary
tensor lattice points need not return a diagonal pure power. A quantum
superposition of component labels uses only \(O(k\log n)\) label
qubits, but still needs an algorithm respecting compatibility and the
required tensor structure. No such optimization or recovery guarantee
is supplied by (1)--(4).
