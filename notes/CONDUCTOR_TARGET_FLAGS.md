# Selecting and certifying targets along a conductor flag

On the degree-32 native ideal below, the complete shortest nonzero quotient shell misses the global minimum for every one of the 32 input basis directions. All their pure fibers miss it as well. One signed edit of a different quotient target gives a global minimum. The remaining four conductor splits use unedited nearest-plane targets. Two other half-field directions certify optimality. The target search and the coverage certificate have separate cost bounds.

## A search with one edit budget for the whole tower

Let $K=K_n=\mathbb Q(\zeta_{2n})$ have dyadic degree $n$, let $D=rn$, and write $S$ for input bit length. Let $L$ be a full integer lattice in $K^r$, stable under $J=\zeta_{2n}$, with a positive rational $J$-invariant metric $q$. Choose a $K$-independent frame $a_1,\ldots,a_r$ from $N$ written lattice vectors. An integer basis of $L$ supplies a menu with $N=D$. Put
$$
 V_m=\sum_i K_m a_i,\qquad M_m=L\cap V_m,\qquad m=n,n/2,\ldots,1.
$$
At $m>1$ project $M_m$ orthogonally away from $V_{m/2}$. The kernel is $M_{m/2}$, and the image has integer rank $rm/2$. Both are modules over the half-degree ring. The rational projector commutes with $J^{2n/m}$ since this isometry preserves the subspace and its orthogonal complement. Unimodular reduction of a denominator-cleared projected basis yields a quotient basis, preimages, and the entire integral kernel.

At the affine state $u+M_m$, compute the Babai nearest-plane point of a reduced quotient basis at the projection of $-u$. Try that point plus integer coefficient changes $e_m$, charging $\|e_m\|_1$ to the path. Lift each proposed point and descend in its actual kernel fiber. The energy of the component perpendicular to $V_{m/2}$ bounds the energy of every completion from below. At $m=1$ solve the remaining rank-$r$ affine closest-vector problem through the incumbent, enforcing a nonzero original point. At rank one this takes nearest-integer rounding and two neighbor checks. Fixed higher rank uses bounded convex integer minimization. [Fixed-dimensional fiber search](SHORT_DIRECTION_QUOTIENT.md)

For a fixed flag its quotient bases are independent of the affine origins. Across its levels there are $D-r$ editable slots. Encoding a signed slot or padding in each of $t$ positions gives at most $(2D+1)^t$ edit vectors of total absolute cost at most $t$. The depth-first search pays at most $1+\log_2 n$ prefixes per description. Thus the cost over all input frames is
$$
             N^r(2D+1)^t\operatorname{poly}_r(S,n,t).
$$
If one shortest vector follows any tried path, the least verified energy equals the global minimum. For fixed $r$, polynomial $N$ in $n$ and $t=O(\log^* n)$ this is $n^{O_r(\log^* n)}\operatorname{poly}(S)$. A uniform bound on the required edits remains open.

The bit estimate can use original coordinates at every level. Each $V_m$ has a basis consisting of rotations of the original frame, hence $M_m$ has $rm$ independent vectors of length at most the largest frame length. A reduced integer basis of $M_m$ has lengths at most $2^{O(D)}$ times that length. The original Gram inverse bounds its coordinates. Gram inversion, HNF, LLL, projection and the lift matrices use polynomial bit length. One may size-reduce each retained affine representative modulo its kernel by nearest plane. Its perpendicular component is already through the tested bound, and its kernel component after reduction has length at most half the square root of the sum of squared kernel Gram–Schmidt lengths. Changing a representative in this way preserves all subsequent physical target cosets by translation equivariance with a fixed tie rule. This proof includes nonfree modules.

## Finding a coverage certificate from finished windows

At a node of degree $m>1$, use rational half-field subspaces of half the current rational dimension. Write $P_i$ for the orthogonal projection away from the $i$th subspace. A window with cap $T_i$ exhausts the actual projected coset points with energy through $T_i$, including zero when present, and tests their integral fibers at the original threshold $B$. Strip off constant energy perpendicular to the current real span on entering an affine state. A completed window lists or excludes all affordable words that pass its projection test.

A rational certificate for coverage is
$$
 w_i\ge0,\quad\sum_iw_i=1,\qquad
 \sum_i w_i q(P_i x)\ \le\ B^{-1}\Big(\sum_i w_i T_i\Big)q(x)
 \quad\text{for every real }x.                                         \tag{1}
$$
For $B>0$ every word through $B$ passes some positive-weight test, by summing the strict failures otherwise. Combining the completed answers gives the full list or an exact emptiness certificate. Zero energy is decided by membership. A subspace and its orthogonal complement always satisfy (1) through $B/2$ with equal weights. Their actual lists may be expensive. At a homogeneous root one can average over root-conjugate projectors and transport their answers. At an affine node price each rotated subspace against the actual coset unless the rotation preserves that coset.

Weights can be found from the windows that actually finished. All energies in a projected affine chart belong to $d_i^{-1}\mathbb Z$ for a computable integer $d_i$, by clearing the rational projected energy polynomial on integral coordinates. Enlarge each cap by half its distance to the next strictly larger grid point $(\lfloor d_iT_i\rfloor+1)/d_i$. The list is identical. If necessary restrict the enlargement to at most $B/2$. If the unpadded caps admit (1), the enlarged matrix has strict slack relative to the metric, at least the smallest enlargement divided by $B$. That margin has polynomial bit length. Mixing the weights slightly with uniform leaves positive slack and puts an inverse-exponential-radius ball in the feasible simplex section: each projector has operator norm at most one in metric coordinates and the enlarged cap ratios are bounded by two. Rational PSD separation uses a rational violating vector and the linear inequality in the weights obtained from (1) at that vector. The ellipsoid method with this radius bound finds exact verifiable rational weights in polynomial bit time whenever the unpadded test is feasible. Any returned weights are checked on caps pricing the same lists. [Rational PSD separation and bit margins](CONDUCTOR_METRIC_SELECTION.md)

For a bounded recursive implementation fix a list cap $K_0$ and a finite mesh, for example $T_i=jB/h$, $0\le j\le h$. Generate subspaces from independent $r$-tuples of reduced basis rows over the half field. Include their orthogonal complements and count separately the rotations that need separate pricing. For each direction and cap call the half-degree listing algorithm on the projected affine lattice. If it completes with at most $K_0$ points, call the algorithm on their actual kernel fibers. Keep windows whose results are complete. More than $K_0$ projections can justify abandoning a window. Only $K_0+1$ distinct verified **original** words certify overflow for the original list. An unsuccessful cover search returns unknown. At fixed-dimensional leaves bounded convex integer feasibility and coordinate bisection list up to $K_0+1$ answers with polynomial bit overhead per answer and for an empty list. [Bounded affine listing](HOMOGENEOUS_SHELL_LISTING.md)

With at most $C$ directions per node, every node makes at most $C(h+1)(K_0+1)$ subcalls, including failed attempts. There are $\log_2 n$ levels. In integral coordinates the HNF bases, lift matrices, Gram data and projectors come from integer reduction, minors and rational linear algebra. For the indicated basis-row menus their entry bit lengths are at most $D^{O(1)}$ times the current maximum entry bit length plus $D^{O(1)}(1+\log(h+1))$: clear denominators, apply the minor bound, and bound reduced basis lengths by $2^{O(D)}$ times the input basis lengths. The inverse Gram matrix similarly bounds coordinates of every affordable projected point. Thus local bit lengths are at most $(S+1+\log(h+1))D^{O(1+\log n)}$. Total work is bounded by
$$
       [2D C(h+1)(K_0+1)]^{O_r(1+\log n)}\operatorname{poly}(S).
$$
It succeeds if every required list has covering mesh windows with completed descendants under these caps. This condition includes the projected-list computations themselves. Early positive decisions may also return a directly verified witness. No uniform bound on the cheapest successful list caps is known. The replay below uses numerical ordering followed by exact checking for two-chart covers and exact half-dimensional enumeration for all required lists.

## End-to-end native replay

Take $n=32$, $p=79228162514264337593544297601$, $\omega=10036722331269305444635444603$ and the native ideal $f(\omega)=0\bmod p$ with its coefficient norm. This is the previously selected prime near $2^{96}$, outside the asymptotic test interval $p\asymp 2^{n/4}$. Use all 32 rows of the native $.99$-LLL basis as starting frames. Their best squared length is 199. [Fixture and independent enumeration](AFFINE_CHART_RENEWAL.md)

* At the first actual conductor split, the complete shortest nonzero quotient shell at every anchor is one signed lower-field root orbit with 32 points. Trying all 32 shortest-shell orbits and all pure fibers gives best energy 195. Trying the reduced quotient basis rows gives 161 orbits across all anchors. At anchor 7 there are five such orbits, and row 11 leads to 190. [Exact shortest-target control](../code/experiments/conductor_quotient_proposals.py)
* Allow one signed edit only at the first edge. Anchor 7 gives the winning target by subtracting reduced quotient row 11. Every subsequent target is the unedited nearest-plane point, with terminal integer 31 in the computed basis. Across the input-generated flags this takes 3,568 proposals and 90 scalar leaf calls. [Winning path and word](../code/experiments/fixed_anchor_quotient_walk.py)
* The attained word sets the lower test at 189. The algorithm ranks 26,952 candidate covers by estimated list volumes. The first passes the exact rational matrix test. In zero-based indexing it uses anchor 6 through 128 with weight 7 and anchor 22 through 137 with weight 8, averaging each over its two root-conjugate projectors. Their projected lists contain 17,600 and 21,920 nonzero points. Their 550 and 685 signed lower-field orbits require 1,235 nonzero fiber tests. Both pure fibers are empty through 189 as well. The lower proof takes 297,270 enumeration nodes in total and certifies the squared minimum **190** using the degree-16 projections and their integral fibers. Its validity is independent of the numerical ranking. [Acquisition and certificate](../code/experiments/conductor_projection_cover.py)

Run `python experiments/conductor_projection_cover.py` for the input-only upper and lower proofs. Use `python experiments/conductor_quotient_proposals.py --audit-global` for the shortest-quotient control and an independent original-lattice check. A cyclic reordering of ordinary LLL also finds 190 on this fixture. The experiment demonstrates acquisition and certification on this input. The number of integral fibers needed on the general hard family remains unresolved.

## A necessary direction on the dense native family

On the native family $p\asymp 2^{n/4}$ with $m=n/2$ and $B\ge cn$ for fixed $c>0$, an inexpensive first-level cover of type (1) must select a particular kind of half-field line. This statement concerns algorithms which explicitly list the projected points or their root orbits. For a rational $F=K_m$ line $V$, put $A=\mathbb Z^n\cap V$ and $H=\operatorname{covol}_V(A)^{1/m}$. Write $P$ for the native prime ideal and $\pi$ for the orthogonal projection away from $V$.

Taking the real trace in (1) shows that the weighted mean cap is at least $B/2$, since every projector has rank $m$. Some positive-weight window therefore has $T\ge B/2$. If $A$ contains an element nonzero under evaluation at $\omega$, then $\pi P=\pi\mathbb Z^n$: any integer word can have its residue canceled by an integer multiple of that element. At least one of the two physical coefficient halves intersects $V$ trivially, as these halves are distinct $F$-lines. Its binary words of Hamming weight through $\min(\lfloor T\rfloor,\lfloor m/2\rfloor)$ have distinct projections through $T$. There are exponentially many.

It follows that a quasipolynomial list in such a window requires $A\subset P$. Then the projected covolume is $p/\operatorname{covol}(A)$. If $N_T$ is its point count through squared radius $T$, averaging a translated ball of radius $\sqrt T/2$ in the quotient torus and subtracting one of its points gives
$$
 N_T\ \ge\ \frac{\operatorname{vol}(B_m(\sqrt T/2))H^m}{p}.
$$
The unit ball contains the cube of side $2/\sqrt m$. Also $A+JA\subset P$ has rank $2m$ since $V\ne JV$. Its covolume is at most $\operatorname{covol}(A)^2$ by orthogonal projection. Together these give
$$
 p^{1/n}\ \le\ H\ \le\ p^{1/m}\sqrt{m/T}\, N_T^{1/m}.
$$
Thus at least one acquired line must have **its whole saturated integer lattice in the native ideal** and **bounded normalized covolume** if the explicit projected lists are quasipolynomial. Passing to root orbits saves a factor of at most $2n$. Having one native anchor in the line guarantees neither condition. This necessary test gives a target for further arithmetic selection. [Native lower-bound family](RAMIFIED_BLOCK_TRANSFER.md)

There is also a prime-counting restriction on a proposed library of lines. In the even/odd coordinates write $V=(a,b)F$, $\eta=\zeta_{2n}^2$, $S_F=O_F$, and $\mathfrak c=aS_F+bS_F$. The parameter lattice of $A$ is $\mathfrak c^{-1}$. At each embedding its length scales by $(|\sigma a|^2+|\sigma b|^2)^{1/2}$. Thus the product of these scales divided by $N\mathfrak c$ equals $H^m$, using the native coefficient normalization. The nonzero integral ideal
$$
        (a^2-\eta b^2)\,\mathfrak c^{-2}
$$
has norm at most $H^{2m}$ by the triangle inequality at each embedding. If $A\subset P$, local normalization at the place of $F$ over $p$ makes at least one coordinate a unit and forces $a+\omega b=0$ there in normalized coordinates. This place divides the displayed ideal; at most one of the two upper roots can satisfy the normalized equation. Hence an $H=O(1)$ line can serve only $O(1)$ prime/root pairs in the hard interval, where $\log p=\Theta(m)$. A library of quasipolynomially many lines fixed before reading the prime cannot supply cheap explicit covers for almost all such primes. Discovering a direction that depends arithmetically on the input, or processing a large projection set implicitly, is essential for this method.

A norm-one test on a complementary-field ideal selects a sharp orthogonal axis on some native inputs. The resulting mixed-energy floor certifies a pure target in degree 64. In degree 128 every shortest word has a nonzero target in every orthogonal root-compatible chart. [An input-selected sharp orthogonal axis](UNIMODULAR_NEIGHBOR_FOLD.md)

A separated complementary kernel can certify a unique completion for each light conductor component by exact rounding. At degree eight this yields an 18-query certificate in the identity frame. [Exact light-component search](LIGHT_HALF_FRAME_COMPLETION.md)
