# Affordable conductor cuts near a primitive shell

This is an exact, certified conductor reduction. It gives a quasipolynomial
total bound when its conditions hold at every ordinary and auxiliary node
actually searched. It does not assert that arbitrary native ideals admit
such a tree. The arguments here are mathematical proofs, not Lean
formalizations.

## The supplied conductor chart

Let \(K=\mathbb Q(\zeta)\) have dyadic degree \(2m\), put
\(F=\mathbb Q(\eta)\), \(\eta=\zeta^2\), and \(S=\mathbb Z[\eta]\).
Assume \(m\ge2\); bounded-degree leaves are solved directly.
In a supplied rational \(K\)-chart write a rank-\(r\) input as
\[
 x=a+\zeta b,\qquad a,b\in F^r.
\]
Its two projection modules are the same projective \(S\)-module \(A\):
multiplication by \(\zeta\) sends \((a,b)\) to \((\eta b,a)\).
Retain the actual input membership conditions throughout.

Supply a positive rational \(\eta\)-invariant form \(Q\) on \(A\) and
verify the rational matrix inequality
\[
                  Q(a)+Q(b)\le q(a+\zeta b).                 \tag{1}
\]
This is a positive-semidefinite matrix test, not an assumption that the
original metric splits orthogonally. Set
\[
 \pi=1-\eta,\quad \Delta=\pi A,\quad
 d=\mu_Q(A),\quad h=\mu_Q(\Delta),\quad D=rm .
\]
For \(m\ge2\), \(1+i\in\pi S\) and
\(Q((1+i)u)=2Q(u)\). Consequently
\[
                         d\le h\le2d.                       \tag{2}
\]
The values \(d,h\) require two ordinary half-degree minimum calls.

Fix a parent threshold \(B>0\). If \(B<2d\), every feasible nonzero
parent point through \(B\) is pure. Otherwise put \(C=B-d\ge d\).
Every mixed feasible point has
\[
                    0<Q(a),Q(b)\le C.                       \tag{3}
\]
The task is therefore to list the component root orbits through \(C\),
then test their mixed pairs in the original input. Both procedures below
do this with ordinary homogeneous half-degree SVP calls.

## A narrow shell: rank-preserving invariant tilts

Suppose a supplied positive rational \(e\) satisfies
\[
             16De^2\le1,\qquad C-h/2\le ed.                 \tag{4}
\]
Thus \(e\le1/(4\sqrt{rm})\). This is a condition on the shell width;
it is not a bound on a perturbation of the parent metric.
Put \(T=C+ed\). We have \(T<h\). Indeed,
\(C(1-e)\le h/2\), \(d\le C\), and \(e\le1/4\), so
\[
             T\le C(1+e)\le
                    \frac{1+e}{2(1-e)}h<h.
\]
All nonzero points through \(T\) are primitive modulo \(\pi A\).

Fix a nonzero class \(\delta\in A/\pi A\). For two points in this
class that are distinct up to sign, both their sum and difference
are nonzero elements of \(\Delta\). Hence points through \(T\) satisfy
\[
       |\langle u,v\rangle_Q|\le T-h/2\le2ed.
\]
Their squared norms are at least \(d\), so the normalized absolute
correlations are at most \(2e\). If there are \(M\) antipodal
representatives, their Gram matrix has rank at most \(D\). The
trace/Frobenius, or Welch, inequality gives
\[
 \frac{M^2}{D}\le M+M(M-1)4e^2,\qquad
                         M\le\frac{4D}{3}.                 \tag{5}
\]
Each root orbit has exactly \(m\) antipodal pairs: a smaller scalar
period of a nonzero point would contradict irreducibility of
\(X^m+1\). Thus there are at most \(4r/3\) orbits in this class
through \(T\).

Work on the full-rank \(S\)-module
\[
                       A_\delta=\pi A+\mathbb Z\delta.
\]
It is an \(S\)-module because \(\eta\delta\equiv\delta\bmod\pi A\).
For representatives \(u\) of already found orbits in this class
through \(T\), query the invariant rational form
\[
 Q_{\mathcal U}(x)=Q(x)+\frac{3e}{d}
              \sum_{u\in\mathcal U}\sum_{j=0}^{m-1}
                       \langle x,\eta^j u\rangle_Q^2.       \tag{6}
\]
The sum over a full antipodal root orbit makes the tilt invariant.
It is positive, and its ring rank is still \(r\).

Every known associate has score at least \((1+3e)d>T\), from
its own squared pairing. Every unseen \(x\) in the class through
\(C\) has, against each stored associate,
\[
 |\langle x,\eta^j u\rangle_Q|
       \le(C+T-h)/2\le3ed/2.
\]
Using (5), its total added score is at most
\[
 \frac{3e}{d}\frac{4rm}{3}\frac{9e^2d^2}{4}
       =9De^3d<ed.                                       \tag{7}
\]
Thus every unseen required point scores at most \(T\).
Nonzero points of \(\pi A\) score at least \(h>T\).

An exact minimum query on \((A_\delta,Q_{\mathcal U})\) therefore
either returns a new orbit through \(T\), or has value above \(T\)
and certifies coverage through \(C\). Store buffer points even when
their original energy exceeds \(C\), then filter them at the end.
There are at most \(\lfloor4r/3\rfloor+1\) queries per class,
including the final query. All \(2^r-1\) nonzero classes are computed
by integer linear algebra. This proves a rank-preserving listing
bound \(O(r2^r)\) in half-degree minimum calls.

## A broader band: an odd-prime tag and dyadic prefixes

Now assume only
\[
                             C<2h/3.                       \tag{8}
\]
Choose rational \(\lambda\) with \(C/2<\lambda<h-C\).
Let \(\ell\equiv1\bmod2m\) be an odd prime of polynomial size in \(m\),
choose a root \(\rho\) of order \(2m\) modulo \(\ell\), and put
\(\mathfrak l=(\ell,\eta-\rho)\).
The coefficient energy \(q_0\) on \(S\) obeys
\[
                  0\ne t\in\mathfrak l\Longrightarrow q_0(t)\ge3.
                                                                  \tag{9}
\]
Indeed energy-one elements are signed monomials, and energy-two
elements are sums of two distinct signed powers. The latter have
absolute norm a power of two, so none belongs to an odd prime ideal.

This prime is constructible in polynomial time in \(m\).
Xylouris's Theorem 1.1 gives an effective bound
\(\ell\le c(2m)^{5.18}\); testing successive integers in the progression
and then searching this polynomial-size field for \(\rho\) suffices.
No factorization of a large input modulus is required.
[Primary source, Theorem 1.1, printed p. 66](https://www.impan.pl/shop/publication/transaction/download/product/83078#page=2)

There are only \(m\) necessary \(\mathfrak l\)-adic valuation cases.
To see this, for a nonzero \(x\in\mathfrak l^vA\) let
\(J=A\cap Fx\). Saturation and projectivity give
\(x\in\mathfrak l^vJ\). The rank-one norm/trace inequality and
Minkowski's bound inside \(J\) give
\[
 Q(x)\ge\ell^{2v/m}\nu(J)^2
                 \ge\ell^{2v/m}\frac d m.                 \tag{10}
\]
Since \(C/d<4/3\) by (2),(8), and \(\ell\ge2m+1\), \(v\ge m\)
is impossible through \(C\). In fact (10) already excludes
\(v\ge m/2\). Use the simpler range \(0\le v<m\).
For each \(v\), enumerate the \(\ell^r-1\) nonzero classes
\[
                y_0\in\mathfrak l^vA/\mathfrak l^{v+1}A.
                                                                  \tag{11}
\]
Only this order-\(\ell^r\) quotient is enumerated; never the
order-\(\ell^{(v+1)r}\) quotient.

For an odd prefix \(p+\pi^jA\), \(j\ge1\), construct the homogeneous
rank-\(r+1\) \(S\)-lattice
\[
 \left\{(y,t)\in\mathfrak l^vA\oplus S:
     y\equiv tp\pmod{\pi^jA},\
     y\equiv ty_0\pmod{\mathfrak l^{v+1}A}\right\},           \tag{12}
\]
with metric \(Q(y)+\lambda q_0(t)\).
It has a nonzero vector through \(C+\lambda\) exactly when
the prefix contains a point of energy at most \(C\) with the
specified valuation and residue.

Here is the converse, including all zero cases. If \(y=0\),
the nonzero residue in (11) forces \(t\in\mathfrak l\);
(9) gives score at least \(3\lambda>C+\lambda\).
If \(t\in\pi S\), then \(y\in\pi A\) and its nonzero score
is at least \(h>C+\lambda\). Therefore \(y\ne0\), \(t\) is odd,
and
\[
 Q(y)\le C,\qquad q_0(t)\le(C+\lambda-d)/\lambda<3.
\]
An odd integral scalar has odd coefficient energy, so
\(q_0(t)=1\) and \(t\) is a signed root. Consequently
\(x=t^{-1}y\) belongs to the exact prescribed prefix and residue
and has \(Q(x)=Q(y)\le C\).
The forward implication uses \((y,t)=(x,1)\).

Branch on the \(2^r\) digits of successive \(\pi\)-adic prefixes,
starting with the nonzero classes modulo \(\pi A\).
Depth \(m+1\) suffices:
\(\pi^{m+1}A=2\pi A\), whose minimum is \(4h>4C\).
Two points through \(C\) therefore cannot share a terminal prefix.
Every positive terminal query explicitly decodes its unique point.
This is a listing algorithm, not an assumed affine-CVP oracle.

If \(N\) is the actual number of primitive points through \(C\),
the number of homogeneous calls is bounded by
\[
                    O\!\left(2^r[m\ell^r+N(m+1)]\right).    \tag{13}
\]
The initial negative queries are charged even when \(N=0\).
Each point has one valuation and one residue in (11), so
\(\ell^r\) need not multiply the output term.
Deduplicate root orbits using the explicit \(2m\) rotations.

## Counting the broader shell

Put
\[
                       \theta=\max(0,\,2C/h-1)<1/3 .
\]
Within any one nonzero class modulo \(\pi A\), distinct antipodal
representatives through \(C\) have absolute inner product at most
\(C-h/2\), and squared norms at least \(d\ge h/2\).
Their normalized absolute correlation is therefore at most \(\theta\).

Take
\[
        k=\max(1,\lceil24D\theta^2\rceil),\qquad
        R_k=\binom{D+k-1}{k}.
\]
The symmetric tensors \(u^{\otimes k}\) are unit vectors in dimension
\(R_k\), with correlations at most \(\theta^k\).
Using \(e_{\rm Euler}<3\),
\[
 R_k\theta^{2k}
 \le\left(3\theta^2(D+k)/k\right)^k
 \le(1/8+1/3)^k<1/2
\]
when \(\theta>0\); the zero case is immediate.
Welch's trace argument then bounds the number of antipodal
representatives in this class by \(2R_k\). Hence
\[
 N\le4(2^r-1)R_k,\qquad
 \log N=O\!\left(r+(1+rm\theta^2)\log(2rm)\right).           \tag{14}
\]
The factor \(2^r-1\) is essential when all primitive classes,
rather than a single one, are listed.
In particular \(rm\theta^2=\operatorname{polylog}(S)\) and
\(r=\operatorname{polylog}(S)\) give an affordable quasipolynomial
list. This extends the narrow Welch band; a constant nonzero
\(\theta\) with growing \(rm\) does not give such a bound.

## Completing the parent cut

Let \(u_1,\ldots,u_R\) be the component-orbit representatives found
by either procedure and filtered by \(Q\le C\).
Test every
\[
                 a=u_i,\qquad b=\eta^j u_k,
       \quad 1\le i,k\le R,\quad 0\le j<2m,
\]
in the original lattice and original metric.
A common root rotation preserves original membership and energy,
so these \(2mR^2\) tests include every mixed candidate up to that
harmless rotation. No relative phase is discarded.

For pure vectors solve the saturated child
\[
                   L_{\rm pure}=L\cap F^r
\]
with its original restricted form, not the auxiliary lower bound \(Q\).
This child has \(S\)-rank \(r\). A pure second-axis vector rotates
to it by \(\zeta^{-1}\).
Taking the least verified nonzero result decides the original
threshold exactly. At a supplied incumbent threshold it returns
an original global minimum. If \(B<2d\), this pure child alone suffices.

## Total work, ranks, and bit heights

Every oracle call just described is a genuine ordinary homogeneous
SVP input over the half-degree field: ranks are \(r\) for \(d,h\),
the pure child and the invariant tilts, and at most \(r+1\) for
the tagged queries. A recursive bound must solve **each of these
actual inputs**, with its actual metric and module.
Passing the parent test does not assert that its auxiliary children
pass their own tests.

An affordable certificate tree supplies a successful conductor chart
and (1) at every nonleaf node, followed either by (4), or by (8)
and a quasipolynomial bound from (14). All ordinary and auxiliary
children are included in the tree; failed certificates are unsupported
cuts, not SVP NO certificates. Leaves of polylogarithmic integer
dimension are solved by exact lattice algorithms. The written charts
must themselves obey the height budget below.

Along a path the degree halves and the rank rises by at most one,
so it is at most \(r_0+\log_2 n_0\), and the integer dimension
stays polynomial in the initial dimension. Products of the actual
local bounds (13),(14), tilt-call counts and mixed-pair counts
give a quasipolynomial node count if their logarithms are uniformly
polylogarithmic in the original input length.

All charts, projection images, saturations, ideal products and
congruence kernels use direct rational linear algebra and HNF/SNF.
At a tilt node every stored point satisfies
\[
                  |u_i|^2\le T(G_Q^{-1})_{ii}
\]
in an integral basis. Build each tilt from the original \(Q\) and
these stored points. At a tagged node \(v<m\), \(j\le m+1\),
and \(\log\ell=O(\log m)\); constructing the lattices never
enumerates a quotient of order \(\ell^{vr}\).
After clearing denominators, coefficients at one edge have bit
length polynomial in the dimension times the old coefficient bit
length and the written chart/threshold lengths. Witnesses are
bounded using the inverse Gram matrix and a basis-vector upper
bound. Thus no iteration is proportional to a numerical energy
or condition number.

With charts of the same controlled written height, this linear
dependence on old coefficient bit lengths composes through
\(O(\log n_0)\) edges to quasipolynomial height and work.
More explicitly, if \(s_j\) bounds coefficient bit lengths and
\(D_*=(r_0+\log_2 n_0)n_0\), the direct operations and the chart
budget have the form
\[
                 s_{j+1}\le D_*^{\,c}(s_j+s_0+1)
\]
for an absolute constant \(c\). Hence
\[
                s_j\le D_*^{O(\log n_0)}(s_0+1).
\]
Allowing arbitrarily tall uncharged charts would invalidate this
conclusion; producing controlled successful charts is part of the
certificate-tree hypothesis.
Repeated bounded-error oracle calls require the usual error
allocation across this explicit tree; there is no hidden
postselection or sampling probability.

## The native coefficient chart still fails

For a native prime ideal
\(P=(p,\zeta-\omega)\subset R\) with coefficient energy, the
common projected module is \(A=S\), with \(d=1\), \(h=2\),
and the split coefficient metric satisfies (1) exactly.
Nevertheless \(C=B-1\). The narrow test reaches only \(B\le2+e\),
and the broad test requires \(B<7/3\).
Dense native instances whose minimum grows linearly in the
degree satisfy neither condition at their true minimum.
The lower projected module has many inexpensive nonzero labels;
its good metric does not supply the missing coupled selection.

The result is a funded conductor recursion on certified near-shell
inputs, including arbitrary invariant lower metrics and projective
modules. Uniformly producing an affordable certificate tree for
all fixed-rank inputs remains open.

## Acquiring rank-one gauge directions from the input

For a rank-one parent of degree \(n=2m\), fix a rational \(1<c<\sqrt{\mathrm e}\) and write \(g(U)=\operatorname{covol}(U)^{2/\dim U}\) in the physical metric. A gauge has first line \(V=vF\) and coordinates \(v(a+\zeta b)\). Let \(C_V=L\cap V\) be saturated and let \(H\) be the physical orthogonal projection of \(L\) off the real span of \(V\). Both have dimension \(m\), and covolume multiplicativity gives \(g(C_V)g(H)=g(L)^2\). The second-coordinate map identifies \(H\) with the projection ideal \(A\). Minimizing (1) over the real first coordinate shows that its quotient metric dominates \(Q\). Hermite's inequality and \([A:\pi A]=2\) therefore give
\[
              d\le\gamma_m g(H),\qquad h\le 2^{2/m}\gamma_m g(H).
\]
Here \(\gamma_m\) is the Euclidean Hermite constant in squared-length convention. Any certified rational upper bound for it suffices, for instance the elementary bound \(\gamma_m\le m\). The comparison with \(g(L)\) can then be made by integer powering.

**A universal list for the two gates.** Every gauge passing the pure test, (4), or (8) has \(B\le7d/3\). This follows from \(B<2d\) in the pure case, \(B\le(2+e)d\) in (4), and \(B<d+2h/3\le7d/3\) in (8). Consequently the input-only test
\[
                  \frac{7\gamma_m g(L)}{3B}\le c
\]
puts *every* such gauge line among the \(O_c(\log(m+2))\) directions computed by the intrinsic binary-form lemma. Its quasipolynomial construction annihilates every line with \(g(C_V)\le c g(L)\), independently of the size of its shortest vector. Factor the form including the projective direction at infinity. [Intrinsic line bound and construction](BINARY_FORM_DESCENT.md#intrinsic-line-bound-and-an-example)

Branch-specific alternatives can reduce the required ratio. The constants below multiply \(\gamma_m g(L)/B\). The pure case needs only \(2\). For the single-orbit band put \(\epsilon_m=(2m-1)^{-1/2}\) and assume \(B\ge2d\), \(C<h\), \(C-h/2<\epsilon_m d\). This includes (4) at rank one. Then \(B<(2+\epsilon_m)d\) and \(h>2B-2(1+\epsilon_m)d\ge(1-\epsilon_m)B\), so either \(2+\epsilon_m\) or \(2^{2/m}/(1-\epsilon_m)\) suffices. In the mixed branch of (8), \(h>3(B-d)/2\ge3B/4\), giving the alternative \(4\cdot2^{2/m}/3\).

The pure and single-orbit cases can use the list directly. In the latter, all affordable components belong to the sole odd class. Two different root orbits would give \(2m\) normalized antipodal representatives in dimension \(m\) with absolute correlations strictly below \(\epsilon_m\), contradicting the trace/Frobenius bound (5) before substitution of its numerical coherence bound. Thus a mixed pair has the form \(v u(1+\zeta^{2j+1})\) up to a common root, with \(u\in F\). For **each** listed \(V\) intersect the original lattice with \(V,\zeta V\), and \((1+\zeta^{2j+1})V\) for \(0\le j<2m\). This keeps the second pure axis and every relative sign and root phase. Exact SVP on each nonzero intersection uses the original metric. If the relevant hidden gauge exists and its bound puts it on the list, these children contain every feasible energy through \(B\).

**Recovering a minorant for the broader band.** Choose any nonzero written \(v\) on a listed line. Replacing the hidden generator by \(v\) rescales the projected ideal and transports its form, preserving \(d,h\). By the trace pairing compute \(a\in K^+\) with \(q(vz)=\operatorname{Tr}_K(a z\bar z)/(2m)\), and put \(b=\sigma a\) for \(\sigma(\zeta)=-\zeta\). A lower trace weight obeys (1) exactly when its value lies below both lifts of \(a\) at every embedding of \(F\). Take \(k=100m\) and use the totally positive weight
\[
 \widehat\beta=\frac{k+1}{k+2}\,
       \frac{a^{-k}+b^{-k}}{a^{-(k+1)}+b^{-(k+1)}}\in F^+.
\]
At each embedding let \(x\) be the smaller lift and \(r\) the smaller divided by the larger. The unscaled quotient is \(x(1+r^k)/(1+r^{k+1})\), between \(x\) and \(x(1+1/(k+1))\) since \(r^k(1-r)\le1/(k+1)\). Thus \((1-\delta)x\le\widehat\beta\le x\) there, with \(\delta=1/(k+2)\). The computed minorant gives \(\widehat d\ge(1-\delta)d\) and \(\widehat h\ge(1-\delta)h\) for every admissible hidden form. Test the pure branch first. Otherwise \(\widehat C=B-\widehat d\le C+\delta d\), so \(\widehat\theta\le(\theta+3\delta)/(1-\delta)\) by \(d\le h\). For \(\theta\le1/4\) this is strictly below \(1/3\), with \(m\widehat\theta^2=O(1+m\theta^2)\). Equations (8), (13) and (14) now apply with the computed form. If \(\theta>1/4\) but \(m\theta^2\) is polylogarithmic in the input length, then \(2m\) is already an affordable exact leaf dimension.

The direction search and field operations use written algebraic data. Powers of order \(O(m)\) have polynomial bit length in the field degree and the input height of the listed line. Saturate intersections by HNF. For a recursive pure or single-orbit search discard children with \(g(C)>B\) by rank-one semistability and LLL-refresh the others using \(\det G_C\le B^{\dim C}\) in an integral metric. The binary-form height bound then applies in original coordinates. There are \(O_c(n\log(n+2))\) such children per edge and \(O(\log n)\) edges per path. For the broader procedure, charge all the auxiliary calls of the full certificate tree as above. These bounds locate qualifying gauges under the stated ratio test. The input ratio alone gives no existence or recursive coverage guarantee.
