# A limit on separate Gaussian pivot marginals

Fix a split odd prime \(p\), a fourth root \(g^2=-1\) in \(\mathbb F_p\), and a nonzero shift \(s\). A fixed Gaussian pivot reduces the two arms to \(A=T+s\) and \(gA\) when both use the same symmetric label source \(T=-T\). For the usual choice \(i_p=\omega^{n/2}\) one has \(g=-i_p\) and \(s=c/(1+i_p)\) for the fixed pivot residue \(c\). The intersection \(A\cap gA\) identifies compatible labels. Its separate interval and polynomial-moment marginals can conceal a unique compatible label.

## Exact query lower bound

An oracle receives an interval of the standard integer representatives \(0,\ldots,p-1\), chooses either \(A\) or \(gA\), and returns any polynomial moments of degree below \(D\) over that interval. These may be exact. Queries may depend on previous answers. Put \(J=2^D\), with \(D\ge1\). For all sufficiently large \(p\) and \(J^3\le c\sqrt p\) for an absolute constant \(c>0\), there is a family with these properties.

- Each source has unit weights, a common cardinality, and \(A=2s-A\). It may include \(s\), so \(0\in T\).
- A baseline source has an empty join. There are \(M=\Omega(\sqrt p/J^3)\) alternatives. Each has one compatible label and these labels are distinct.
- At most two alternatives can differ from the baseline in any one oracle query. A query formed from a fixed number of intervals increases this bound by that factor.

Any randomized algorithm with probability of correct decision at least \(2/3\) on every source needs \(\Omega(M)\) oracle calls. The same lower bound holds for producing a shared label when the input is promised to be an alternative. For \(D=\operatorname{polylog}(n)\) in the hard prime interval \(p\ge 2^{n/4}\), this is \(p^{1/2-o(1)}\).

The same proof permits queries in fixed Gaussian coordinates \((\operatorname{ctr}_p(\tau r),\operatorname{ctr}_p(g\tau r))\), with \(\tau\ne0\), or their quarter-turn images. Allow a rectangle in these coordinates and any polynomial of total degree below \(D\). One query can meet an affected cluster boundary of at most four alternatives. The scalar and rectangle statements concern a fixed chart order or its fixed Gaussian coordinate pair.

## Build the alternatives

Write \(h(r)=2s-r\). Choose \(d\ne0\) with centered values \(d,gd\) both \(O(J^2\sqrt p)\), avoiding the finitely many equalities described below. For one parameter \(r\), create two moving clusters
\[
 u_j=r+jd,\qquad v_j=h(u_j),\qquad 0\le j<J,
\]
and two fixed labels \(w=gu_1,\ z=h(w)\). Choose \(r\) so that all labels are nonzero, and all fourfold orbits represented by the \(2J+2\) labels are different except the intended relation \(w=gu_1\). Include \(0\) in no orbit. Exclude the orbit of \(s\) if adding the common fixed label \(s\).

The baseline includes \(u_j,v_j\) when \(j\) has an even number of binary ones, and includes \(w,z\). The alternative switches these two moving groups to odd parity and keeps \(w,z\). Both sets are invariant under \(h\). When the fourfold orbits used by distinct gadgets are disjoint, the baseline has no join. Turning on just one alternative brings in \(u_1\), and \(w=gu_1\) becomes the unique joined label.

Here is a direct way to choose the short step. The Gaussian ideal \((p,i-g)\) has a generator \(a+bi\) of norm \(p\), obtained by Euclidean gcd. Both \(b\) and \(gb\), after centering, have magnitude at most \(\sqrt p\), since \(a+gb=0\bmod p\). Both are nonzero. Use a multiple \(d=k b\) for \(k\) in a range of length \(O(J^2)\). Each equality between two unintended orbit labels has the form \(F(r)=g^\ell G(r)\) for two of the listed affine forms. If the \(r\)-slopes differ, exclude at most one \(r\). If they coincide, the equality is a linear equation in \(d\) and \(s\). The triples of \(r,d,s\) coefficients are
\[
 (1,j,0),\quad(-1,-j,2),\quad(g,g,0),\quad(-g,-g,2).
\]
Two triples can be proportional by a fourth root only for the intended \(u_1,w\) pair. With \(s\ne0\), each remaining same-slope equality therefore forbids at most one \(d\). There are \(O(J^2)\) tests. Taking more distinct multiples than the number of forbidden values finds an allowed \(d\) of the required size.

In either scalar view, all moving labels of a gadget lie on two nonwrapping intervals of length at most \(L=CJ^3\sqrt p\). Use the lifts \(r+jd\), \(h(r)-jd\), and the corresponding lifts after applying \(g\). A moving interval wraps only for \(O(L)\) choices of \(r\), because its first endpoint is an affine bijection. Pack gadgets so different gadgets' moving intervals are disjoint in each view. If \(M_0\) gadgets are already present, overlap of a new moving interval with any existing one forbids \(O(L)\) values of \(r\) per pair of intervals. Comparing fourfold orbits with all previous labels forbids \(O(J^2(1+M_0))\) more. Thus the total number excluded is \(O(L(1+M_0))\), and greedy packing produces \(\Omega(p/L)\) gadgets. Centering the chosen coordinates changes the endpoints used for wrapping, and scalar multiplication by a chart scale changes \(s\) and \(r\) through the same invertible substitution. The same count and affine-packing proof apply.

## The moments conceal the switches

The polynomial identity
\[
 \sum_{j=0}^{J-1}(-1)^{\operatorname{popcount}(j)}Z^j
           =\prod_{b=0}^{D-1}(1-Z^{2^b})
\]
has a root of multiplicity \(D\) at \(Z=1\). Applying \((Z\partial_Z)^k\) and evaluating there shows that both halves of the partition have identical moments in \(j\) for \(k<D\). On any nonwrapping moving cluster a coordinate in the chosen scalar or Gaussian view is affine in \(j\). An interval or rectangle containing the whole cluster therefore sees identical polynomial moments. The same holds for an empty intersection with the cluster. Only a boundary through a moving cluster can give different answers. Packing allows at most one alternative per boundary in each coordinate.

Run a deterministic query procedure on the baseline. After \(q\) scalar queries the union of alternatives monitored along this transcript has size at most \(2q\). Every other alternative gives the same transcript by induction. Under the distribution that gives probability one half to the baseline and one half to a uniformly chosen alternative, decision success is at most \(1/2+q/M\). For witness search on a uniformly chosen alternative, one fixed output from the baseline transcript can serve at most one unmonitored alternative, giving success at most \((2q+1)/M\). These bounds also hold after averaging over an algorithm's random bits.

If the oracle returns physical multiplicity-weighted moments, there is a version with only \(J=D+1\) moving positions per cluster. Put weight \(\binom{D}{j}\) on even \(j\) in the baseline and on odd \(j\) in its alternative, along with the reflection clusters. The same moment identities follow from \((1-Z)^D\). The unique common label in each alternative and the packing proof are unchanged. This variation concerns the weighted oracle. The first construction already gives the lower bound for exact **distinct** marginal counts and moments with unit weights.

## Phase samples and the price of the union

The relative variation of the normalized label laws between baseline and any one alternative is \(O(1/M)\). Thus every normalized scalar Fourier expectation, at any frequency, changes by at most \(O(1/M)\). If the available quantum data are independent copies of the normalized uniform marginal, the overlap between the two states is \(1-O(1/M)\). Even with collective measurements of the copies, bounded-error distinction of these states needs \(\Omega(M)\) copies, by the pure-state trace-distance formula on tensor powers. Supplying copies of the quarter-turned state as well gives the same bound. This argument permits arbitrary unitary phase operations on the available copies. Exact algebraic Fourier values and reflection access to a preparation unitary are higher-access models.

The exact distinct count on the union \(A\cup gA\) separates the baseline and every alternative immediately. The marginal counts stay equal to a common \(N\), whereas the union has \(2N\) or \(2N-1\) labels. Thus a projected union price adds precisely information that the separate interval and polynomial-moment interfaces lack on this family. This is an oracle obstruction for one Gaussian chart. It permits structural use of the original physical half graph, joint measurements, and arithmetic properties of the true first shell outside these interfaces.

## Finite controls

The [Python replay](../code/experiments/gaussian_pivot_interval_limit.py) fixes \(n=16,p=65537,\omega=65529\), the unit pivot \(c=1\), \(g=256\) and \(s=32897\). It packs and checks every constructed alternative, including all affected scalar prefix boundaries in both views. For full sets the compared polynomial moments agree exactly.

| Available degrees | Baseline labels | Hidden alternatives | Boundaries in \(A\) view | Boundaries in \(gA\) view |
|---|---:|---:|---:|---:|
| \(0\) | 253 | 63 | 126 | 32,256 |
| \(0,1\) | 193 | 32 | 192 | 48,386 |
| \(0,1,2\) | 161 | 16 | 224 | 56,578 |

Each alternative produces a different unique compatible label. Every queried endpoint in either view can see at most one alternative. These finite sources use the exact Gaussian pivot residue arithmetic. They are abstract label catalogues and their packing scans are paid in the replay. No first-shell realization of these catalogues is used.
