# Random displacement with certified original-energy descent

This is a mathematical lemma for the [adaptive descent target](TOTAL_COOLING_BOUND.md).
It gives an improving, isolated closest point with constant probability.
It does not implement the closest-point or normalized Gaussian computation.
No Lean formalization is claimed here.

Let \(C=\delta+K\subset V\), \(\dim V=D\), and assume
\[
 \lambda_1(K)^2>B\ge1,\qquad \min_{x\in C}q(x)\le B.
 \tag{1}
\]
The metric can be arbitrary. No free module basis is needed. In particular
the lemma applies to every promised primitive YES input in this repository.
For a known point \(a\) of energy \(E=q(a)>B\), put \(\Delta=E-B\).
Membership of \(a\) in \(C\) is unnecessary: the proof uses only the
number \(E\). In the adaptive primitive solver, \(a\) may be any nonzero
point of the fixed module \(M=K+\mathbb Z\delta\); the returned improving
point in this lemma still belongs to \(C\).

## 1. Closest-point cells can be contracted without changing their label

Write \(q_t(x)=q(x-t)\). If \(\|t\|\le R\), any closest point \(x\in C\)
satisfies
\[
 \|x\|\le\sqrt B+2R.
 \tag{2}
\]
Indeed a witness \(v\in C\), \(q(v)\le B\), gives
\(\|x-t\|\le\|v-t\|\le\sqrt B+R\).

Set \(b=\lceil\sqrt B\rceil\) and
\[
 \epsilon=\frac{R}{8D(b+2R)},\qquad
 R_+=R\left(1+\frac1{8D}\right).
 \tag{3}
\]
Partition the ball \(B(0,R)\) into closest-point cells \(A_x\), ignoring
their measure-zero boundaries. Only finitely many labels occur by (2).
On the cell labeled \(x\), use the affine map
\(F_x(t)=(1-\epsilon)t+\epsilon x\). For every \(w\in C\), \(w\ne x\),
\[
 \begin{aligned}
 q_{F_x(t)}(w)-q_{F_x(t)}(x)
 &=(1-\epsilon)\bigl(q_t(w)-q_t(x)\bigr)
                         +\epsilon q(w-x)\\
 &\ge\epsilon q(w-x)>\epsilon B.
 \end{aligned}
 \tag{4}
\]
Thus every image has the same unique winning point \(x\), and images
with different labels are disjoint. Each image has volume
\((1-\epsilon)^D\operatorname{vol}(A_x)\). Also
\[
 \|F_x(t)\|\le(1-\epsilon)R+\epsilon(b+2R)\le R_+.
\]
Since \(\epsilon\le1/(8D)\), a fresh uniform point in \(B(0,R_+)\)
belongs to these images with probability at least
\[
 \frac{(1-\epsilon)^D}{(1+1/(8D))^D}\ge\frac{49}{64}.
 \tag{5}
\]
Here Bernoulli's inequality bounds the numerator below by \(7/8\);
the binomial series bounds the denominator above by \(8/7\).
The maps \(F_x\) are a measure argument. Sampling does not require their
unknown labels.

## 2. Rational parameters force descent in the original energy

Choose
\[
 e=\lceil\sqrt E\rceil,\qquad
 R=\frac{\Delta}{32e},
 \tag{6}
\]
and use (3). Every closest point for every target in the outer ball has
\[
 q(x)<\left(\sqrt B+\frac{\Delta}{8\sqrt E}\right)^2
 \le B+\frac{17\Delta}{64}
 <\frac{E+B}{2}.
 \tag{7}
\]
For the first inequality use \(R_+<\Delta/(16\sqrt E)\) in (2).
The remaining inequalities use \(B\le E\) and \(\Delta\le E\).
Thus (5) isolates an actual improving point, rather than merely a
minimum of an unrelated perturbation.

All scale parameters are rational, and
\[
 \epsilon=\frac{\Delta}{256Deb+16D\Delta}
 \ge\frac{\Delta}{1040DE},\qquad
 \epsilon B\ge\frac{\min(B,\Delta)}{2080D}.
 \tag{8}
\]
The inequalities follow from \(eb\le4E\) and
\(B\Delta/(B+\Delta)\ge\min(B,\Delta)/2\).

Round the sampled target in the physical metric with error at most
\(\epsilon b/16\). For \(d=\|w-x\|>\sqrt B\), (4) becomes
\[
 q_{\widehat t}(w)-q_{\widehat t}(x)
 \ge\epsilon d^2-\frac{\epsilon b}{8}d
 \ge\frac\epsilon2d^2.
 \tag{9}
\]
The same point remains the unique winner and still satisfies (7).
Its gap exceeds \(\min(B,\Delta)/(8192D)\). The
[physical uniform-ball sampler](UNIFORM_BALL_ISOLATION.md), coupled with
rational rounding, needs only polynomially many precision bits. Coupling
failure at most \(1/100\) leaves success probability greater than \(3/4\).
This is a coupling statement, not total-variation closeness between a
continuous distribution and a discrete one.

The geometric promise (9) has a useful exact interpretation. Writing
\(z=\widehat t-x\), it says
\[
 2\langle z,k\rangle\le(1-\epsilon/2)q(k)
       \quad(k\in K),
 \qquad
 z\in(1-\epsilon/2)\operatorname{Vor}(K).
 \tag{10}
\]
This is decoding inside a contracted Voronoi cell. It does not put
\(\widehat t\) within the determinant-scale ball guaranteed by the
released bounded-distance decoder.

## 3. A normalized tilted Gaussian would give the descent point

On the good event, (9) bounds the total nonwinner Gibbs weight, relative
to the winner, by
\[
 \sum_{k\in K\setminus\{0\}}e^{-(\beta\epsilon/2)q(k)}.
 \tag{11}
\]
Packing balls of radius \(\sqrt B/2\) bounds the number of lattice
points of norm at most \((j+1)\sqrt B\) by \((2j+3)^D\).
Put \(u=\beta\epsilon B/2\). The annuli \(j\sqrt B\le\|k\|<(j+1)\sqrt B\),
\(j\ge1\), therefore bound (11) by
\[
 \sum_{j\ge1}(2j+3)^De^{-uj^2}
 \le\sum_{j\ge1}e^{-(u-D\log5)j^2}.
\]
For \(0<\eta\le1\), the sufficient condition
\[
 \beta\epsilon B\ge2\left(D\log5+\log\frac2\eta\right)
 \tag{12}
\]
makes this at most \(\eta\). Hence the normalized Gaussian
\(\Pr[w]\propto e^{-\beta q(w-\widehat t)}\), \(w\in C\), returns the
improving point with probability at least \(1-\eta\), on the good event.
This bypasses occupied-coset selection as a mathematical sufficient
condition, while retaining the full cost of normalized sampling.

Equation (8) gives a sufficient scale
\[
 \beta B=O\!\left(\frac{DE}{\Delta}
                 (D+\log(1/\eta))\right).
 \tag{13}
\]
Early descent, when \(\Delta\) is comparable to \(E\), needs only
\(\beta B=O(D^2)\) at constant error. Late descent can require the
numerically large factor \(B/\Delta\). Its bit length is polynomial;
that does not prove polynomial or quasipolynomial preparation cost.

If an optimizer for (10), or a normalized sampler in (12), has the
required uniform cost, exact membership and energy checks certify (7).
Independent retries then give the
[additive total bound](TOTAL_COOLING_BOUND.md#6-a-verified-descent-alternative-retries-add-instead-of-multiplying).
Neither algorithm is constructed here. The unresolved theorem is the
efficient production of the improving point, with state preparation and
normalization included.
