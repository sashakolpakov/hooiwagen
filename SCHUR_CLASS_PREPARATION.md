# Preparing shortest words from low Schur classes

Suppose a genuine boundary class of the original lattice has body records \(x\) and the same opposite coset \(Y=y_0+\Lambda\) for each record. In a rational basis for its affine span, let the original energy be
\[
 F(x,y)=a(x)+b(x)^t y+\|y-t\|_M^2
       =\ell(x)+\|y-m(x)\|_M^2,\qquad M\succ0,
\]
where
\[
 m(x)=t-\tfrac12M^{-1}b(x),\qquad
 \ell(x)=a(x)+b(x)^tt-\tfrac14 b(x)^tM^{-1}b(x).
\]
Charge the construction of the boundary classes and the work at every class. In a coupled native chart the shared prime check must already have been imposed in this product description.

Assume a priced finite transfer with one parse per body computes the additive priority \(\ell(x)\) and the additive group label \(m(x)\bmod\Lambda\), allowing constants at the root. Additivity of the **completed Schur cost** is substantive. It can hold, for instance, when the Schur Gram is block diagonal on priced bags. More general transfers may use genuine boundary states to make it additive. A body known to have \(\ell(x)>U\) cannot attain an incumbent \(U\), so a finite transfer covering all other bodies suffices. Its construction and its local integer alphabets are charged. Keep the full center or enough data to recompute it from a representative.

For the original SVP zero exclusion, separate \(x=0\) from \(x\ne0\) when the origin has these coordinates. Solve the first arm with \(y=0\) excluded if it belongs to \(Y\). The second arm allows every \(y\in Y\), including zero. The body transfer can carry an exact nonzero flag. For an affine chart containing the original origin at \((x_*,y_*)\), make the same split at \(x_*\), excluding only \(y_*\) on that arm. Any further restriction on the opposite must be preserved by the shifts used below. An arbitrary exterior zero flag on the mixed arm would break that property.

## Finding the relevant classes without their total order

The class of a body is \(u(x)=m(x)\bmod\Lambda\). Write \(s(u)=\min_{u(x)=u}\ell(x)\). If \(x'\) has the same class as \(x\), the translation \(y\mapsto y+m(x')-m(x)\) is a bijection on \(Y\) and preserves the squared residual. Thus the best energy at a class is \(s(u)+d_M(m(x),Y)^2\), with the distance evaluated at any one representative. Distinct raw slopes and centers can give the same answer. To compare labels exactly, write a rational basis of \(\Lambda\), take the center's coordinates modulo \(\mathbb Z\) in that basis, and add those fractions modulo one. This uses polynomial bit operations for polynomial-bit records. A shift of the common origin changes only the root offset.

Fix an integer \(K\ge1\). At each state form the local transitions and combinations of retained child records. Combine equal labels by least Schur priority, recording a witness and all minimizing backpointers and counts. Keep the \(K+1\) least priorities among distinct labels, breaking ties in any fixed order. The last slot supplies the cutoff. With \(T\) explicitly priced transitions and maximum arity \(d\), this uses \(O(T(K+1)^d)\) candidate combinations up to polynomial sorting, key, priority and backpointer costs. This charge applies also at states whose unrestricted list is large.

For any full parse of priority \(v\), at its state either its key is present with priority at most \(v\), or there are \(K+1\) distinct retained keys of priority at most \(v\). To prove this, replace each available child by a retained witness for its key. If one child has the second alternative, vary its \(K+1\) witnesses and fix one witness at most as expensive as the original at every other child. Addition in a group preserves distinctness in that child, and the boundary state preserves compatibility. Final truncation either keeps the desired key or has \(K+1\) keys at least as cheap. All retained records have genuine parses. In particular the sentinel priority is the true \((K+1)\)-st distinct-key minimum, with priorities counted once per key. A missing sentinel means all keys fit.

Price one original opposite closest-vector problem for each of the first \(K\) classes per arm. Retain the best actual energy \(U'\) across these completions, the separately solved pure arm and the incumbent. If every sentinel is absent or has priority strictly above \(U'\), then all classes with \(s(u)\le U'\) have been priced. Any original minimizer belongs to these classes or to the pure arm. Double \(K\) and repeat if the test fails. No minimum energy is needed at initialization.

Let \(K_*\) be the largest, across mixed arms, of the number of classes with \(s(u)\le\mu\), where \(\mu\) is the true original minimum. Once \(K\ge\max(1,K_*)\), an arm containing a minimum produces its actual value and the sentinel test passes on every arm. The same statement holds when all minima come from the pure arm. With bounded arity, doubling costs polynomially in \(K_*+1\) times the priced transfer work and the work of the opposite calls. These calls, including unsuccessful ones, need a bound at the retained targets. One may skip any class with priority above an existing incumbent. No exponent involving \(\operatorname{rank}\Lambda\) arises in the truncation. Rank-dependent costs in the supplied transfer and closest-vector operation still count. This prices classes actually reached by body records at the first shell. The full group and a real relaxation can have larger images. [Full period at a coupled cyclotomic edge](SCHUR_PERIODS.md) · [Price classes of a graph majorant](METRIC_PRICE_CLASSES.md)

## Counting and preparing the original shell

At the successful strict cutoff, every winning class retains **all** its minimum-priority body parses. Consider any of those parses. If a subparse of it can be replaced more cheaply while preserving its key and boundary, the completed body is cheaper in the same winning class, a contradiction. If such a subparse is lost at truncation, insert the \(K+1\) distinct retained competitors of no greater cost into its original full context. This gives \(K+1\) distinct genuine root classes of priority at most \(U'\) in that arm, contradicting the cutoff. The same argument handles a lost child contribution to a retained tie. By induction the stored tie counts and backpointers are complete on every winning parse.

For each winning class let \(N_u\) be its body count and \(C_u\) the number of nearest opposite points at its representative center \(m_0\). That class contains exactly \(N_u C_u\) original minima. Unrank a body and an opposite tie independently, then translate the latter by \(m(x)-m_0\). Recovering the two indices from the physical word uses the reverse translation and the two rank operations. For disjoint boundary classes, these products and the separately counted pure arm supply an exact uniform index on the whole original shell. Its coherent uniform preparation to prescribed precision uses reversible rank/unrank and the usual uniform integer register. Charge counting and rank/unrank of the opposite ties separately from finding one closest point. If only a closest witness is affordable, the cutoff still constructs a true shortest word. The argument needs no probability of guessing a winning class.

## An affine family with many ties

For \(d\ge1\) let \(x\in(1+2\mathbb Z)^d\), \(z,y\in\mathbb Z^d\), let \(H\) be any integral \(d\times d\) matrix and let \(q\ge3\) be odd. Give this affine lattice the energy
\[
 \|x\|^2+2d\|z\|^2+
 \|y-Hx-x/2-z/q\|^2.
\]
The body digits are \((x,z)\). Its full center image has \(q^d\) classes, and its integer shear can be dense. The explicit point \((x,z,y)=(\boldsymbol1,0,H\boldsymbol1)\) gives incumbent \(5d/4\). Every body through that Schur cap has \(z=0\), so \(K_*=1\). All \(2^d\) sign choices of \(x\) have least body energy \(d\). Each has \(2^d\) nearest opposite points at distance squared \(d/4\). The resulting preparation accesses the \(4^d\) original minimizers by two sets of sign bits. The finite body alphabets follow from the incumbent by coordinate bounds. This is a high-dimensional affine arm; it gives no bound on low Schur classes for an arbitrary native prime or metric.
