# Boundary phases in the exact one-delay transfer

Alexander Kolpakov

Consider the coefficient-square norm on the signed \(n\)-cycle \(y=(A+bXE_{11})x\bmod Q\), with \(n\ge2\) dyadic and \(Q\ge2\) an integer. At fixed track rank \(r\), assume \(A_{1j}=0\bmod Q\) for \(j>1\). This includes every unary graph and every output of the fixed-rank cyclic-numerator compiler. The true first minimum \(\mu\) and a witness can be found deterministically in
\[
 O\!\left(n\min(T,1+\sqrt{\mu/n})\min(Q,1+\sqrt\mu)\right)
         \operatorname{poly}_r(\beta)
 \quad\text{bit operations},\qquad T=Q/\gcd(Q,b),
\]
where \(\beta\) is the expanded input length. One can also use the previously priced \(T^3\log(2n)\) min-plus transfer or the short-tap and integrated-trajectory algorithms when cheaper. [One-delay compiler and finite-state transfer](ONE_DELAY_DYADIC_FIRST_MINIMUM.md) · [Integrated trajectories](SINGLE_DELAY_INTEGRATED_TRAJECTORIES.md)

In unary the stronger bound replaces the last factor \(\min(Q,1+\sqrt\mu)\) by \(\min(T,1+\sqrt\mu)\), for every \(b\). A second construction below gives a subquadratic frontier update for arbitrary fixed-rank \(A\), including a dense delayed output row.

## One distance transform per frontier

Write \(a=A_{11}\) and \(A'=(u\ M)\) for the other output rows. For each centered scalar \(x\) on the first input track cache
\[
 d(x)=x^2+\min_{z\in\mathbb Z^{r-1}}\big(\|z\|^2+
                   \operatorname{dist}(u x+M z,Q\mathbb Z^{r-1})^2\big).
\]
One integer HNF and fixed-dimensional Euclidean CVP per \(x\) give this price and an attaining local tuple. It is \(x^2\) for \(r=1\). Reducing an input coefficient modulo \(Q\) preserves feasible output residues and can only decrease its cost. Choose one of the tied centered representatives at an even endpoint. A solution with a nonzero first-track residue can therefore be optimized over the centered scalar alphabet. If the first track is identically zero modulo \(Q\), the nonzero minimum is the smaller of \(Q^2\) and the nonzero homogeneous minimum of the fixed-dimensional local graph \(y'=Mz\bmod Q\). For \(r=1\) only \(Q^2\) is needed. Indeed the first input and output take values in \(Q\mathbb Z\), and the other rows separate over sites.

At a supplied cap \(B\), let \(F_j(s)\) price the current frontier, with boundary state \(s=x_{\rm prev}\bmod T\) and flag \(j\in\{0,1\}\) recording whether the first input track has used a nonzero residue modulo \(Q\). Start from a specified phase, flag zero and cost zero. For each flag form the circular quadratic distance transform
\[
        D_j(v)=\min_s\left(F_j(s)+\operatorname{dist}(v+bs,Q\mathbb Z)^2\right).
\]
On \([0,Q)\), take the lower envelope of the parabolas with centers at the three neighboring periodic copies of each finite state's \(-bs\bmod Q\). Subtracting \(v^2\) gives lines. Sorting slopes and scanning rational intersections builds the envelope in \(O(M\log(2M))\) operations for \(M\) finite states. Binary search returns a price and an attaining state even at a tie. [Quadratic distance transform, Felzenszwalb and Huttenlocher, §2](https://www.theoryofcomputing.org/articles/v008a019/) · [Related residue-cycle envelopes at a path separator](PERIODIC_PATH_BATCHED_ENVELOPES.md)

For each centered \(|x|\le\sqrt B\), try \(d(x)+D_j(ax\bmod Q)\) at state \(x\bmod T\) and flag \(j\lor(x\ne0)\). Keep the least cost within \(B\), the predecessor and \(x\). The transform charges the first output and the cached CVP charges the remaining coordinates at that site. The number of scalar trials is \(O(\min(Q,1+\sqrt B))\). The active frontier has at most this many states, apart from its single initial seed. All retained prices are integers with \(O(\log(2B))\) bits. Envelope intersections, modular evaluations and backpointers have polynomial bit length.

A signed rotation of any word through \(B\) places a first-track coefficient with absolute value at most \(\sqrt{B/n}\) immediately before site zero. Try the residues of those integers as initial states \(s_0\). At the end accept only flag one and state \(-s_0\bmod T\). The number of seeds is \(O(\min(T,1+\sqrt{B/n}))\). The sign gives the negacyclic seam. Reconstruct the physical word from the centered first output residues and the stored local tuples. Compare the independent zero-first-track minimum at each cap. Running at powers of two up to the first successful cap gives the claimed time at \(\mu\), since there are \(O(\log(2Q))\) trials and the last cap is at most \(2\mu\). A more expensive prefix at the same state and flag is never needed.

## Power-diagram transfer for arbitrary instantaneous rows

Let \(d=2r\), \(L_0=\{(u,v)\in\mathbb Z^{2r}:u_1=0\bmod T,\ v=Au\bmod Q\}\), \(p_t=(te_1,tAe_1)\), and \(c_s=(0,bs e_1)\). The least physical price of a transition \(s\to t\) is
\[
                        \operatorname{dist}(p_t+c_s,L_0)^2 .
\]
Indeed its full set of physical lifts is \(p_t+c_s+L_0\). Separate paths visiting any nonzero phase from paths whose phases all vanish. In the latter case each site belongs independently to \(L_0\), so the true nonzero price there is its ordinary shortest-vector grade. On all other paths a Boolean flag for having visited \(t\ne0\) suffices. At cap \(B\), try at most \(S=\min(T,2\lfloor\sqrt B\rfloor+1)\) target phases per layer and at most \(\min(T,2\lfloor\sqrt{B/n}\rfloor+1)\) initial phases as above. Neither interval requires visiting a residue twice.

Compute a \(3/4\)-LLL-reduced basis \(b_1,\ldots,b_d\) of \(L_0\) and reduce every target \(p_t\) and site \(-c_s\) into the same fundamental parallelotope. For every pair a nearest translate is among \(O_d(1)\) integer combinations of the basis vectors, independent of \(Q,A,B\) and the aspect ratio. To see this write the difference of the representatives as \(\sum_i x_i b_i\) with \(|x_i|\le1\), the nearest lattice point as \(\sum_i z_i b_i\), and \(g_i=\|b_i^*\|\). Given its later integer coordinates, its nearest prefix beats successive rounding in that prefix. Consequently
\[
 \left|x_j-z_j+\sum_{i>j}\mu_{ij}(x_i-z_i)\right|
       \le \frac{\sqrt{\sum_{i\le j}g_i^2}}{2g_j}
       \le \tfrac12\sqrt{2^j-1}.
\]
The last inequality uses \(g_i^2\le 2^{j-i}g_j^2\) for \(i\le j\). Since \(|\mu_{ij}|\le1/2\), backward induction gives explicit constants bounding each \(|z_i|\). Enumerate this whole fixed box of translates per finite predecessor. Adding its fixed frontier weight preserves the set of nearest translates for the corresponding site. The chosen translate and the two lattice reductions recover an actual transition lift.

With \(r=1\) this is one planar additively weighted squared-distance query at every target. The planar power diagram of \(O(S)\) sites has \(O(S)\) cells and is constructed in \(O(S\log(2S))\) operations. Clip it to a rectangle containing the query representatives, then use planar point location. Every boundary can choose any incident minimizing cell, and a common shift of the weights makes the usual squared-radius power convention equivalent. All bisectors are rational lines and their intersections have polynomial bit length. Thus a whole frontier costs \(S\operatorname{poly}(\beta)\), giving the stated unary bound, including the alternative zero-phase calculation. [Aurenhammer, *Power diagrams*](https://doi.org/10.1137/0216006) · [Kirkpatrick, *Optimal search in planar subdivisions*](https://doi.org/10.1137/0212002)

For general fixed \(d\), group the retained sites into batches of at most \(h\). Subtract the common squared norm of the query, giving \(h\) affine functions per batch. Their \(O(h^2)\) pairwise equality hyperplanes admit point location in \(O_d(\log(2h))\) operations with polynomial preprocessing at fixed \(d\). One elementary construction orders the hyperplanes by their last-coordinate heights. Recursively partition the other coordinates by vertical hyperplanes and pairwise equalities of the remaining heights. Over each resulting cell the ordered height list is fixed, so binary search gives the next coordinate cell, including ties. Store a minimizing function for every cell. The recursive construction for fixed \(d\) costs at most \(O_d(h^{C_d})\) with an effective constant \(C_d>1\), and its rational coefficients have polynomial bit length by the fixed recursion depth. Taking \(h=\max(1,\lfloor S^{1/C_d}\rfloor)\) yields a frontier cost \(S^{2-1/C_d}\operatorname{poly}_r(\beta)\) after querying every batch at every target. Use the same seed count, \(n\) layers, two flags, and cap doubling. These bounds charge the numerical phase count \(S\) and by themselves give no uniform quasipolynomial first-minimum algorithm. [A stronger general hyperplane point-location construction, Chazelle and Friedman](https://doi.org/10.1016/0925-7721%2894%2990009-4)

## The full boundary-potential dual can have a large gap

Take \(b\ge2\) with \(b=2\bmod4\), \(H=bX-(b+1)\), and a dyadic \(Q>16(b+1)^2\). Thus \(H=1+2X\bmod4\). A coefficient axis on the signed cycle has cost \(C=2+2b(b+1)\). At any word of cost at most \(C\), the norm of the wrap residual \(y-Hx\) is at most \(\sqrt{1+(2b+1)^2}\sqrt C<Q\). All wraps vanish. The exact energy becomes
\[
        \|x\|^2+\|Hx\|^2
              =2\|x\|^2+b(b+1)\|(1-X)x\|^2 .
\]
The map \(1-X\) is injective and its integer outputs have even coefficient sum. Every nonzero image thus has squared norm at least two. Consequently \(\mu=C\), with only signed axes in the first input track.

In the open transfer the two constant walks \(x_i=1,y_i=-1\) and \(x_i=-1,y_i=1\) have cost \(2n\). Each starts and ends at its constant phase. Their half mixture has final phase distribution equal to the negative of its initial distribution, and has consistent marginals at every intermediate layer. In particular, for every function \(f:\mathbb Z/T\to\mathbb R\), the average of \(f(s_n)-f(-s_0)\) is zero in this mixture. The minimum open-walk cost after adding this endpoint potential is at most \(2n\), even with the nonzero flag.

When \(b>4\sqrt{2n}\) the supremum over **all** such potentials equals \(2n\). Set \(f(s)=-2n\) when the centered phase modulo \(T\) has absolute value at least \(2\sqrt n\), and \(f(s)=0\) elsewhere. A large final phase incurs physical cost at least \(4n\), enough to absorb a negative potential difference. A large initial phase with small final phase pays an additional \(2n\). With both endpoints small, suppose the physical cost is below \(2n\). All charged coordinates have magnitude below \(\sqrt{2n}\). Represent the uncharged first predecessor by its centered phase, of magnitude below \(2\sqrt n\). The same \(Q\) guard ensures no wrap on any edge even with this predecessor. Thus \(b(x_{i-1}-x_i)=y_i+x_i\), whose right side has magnitude below \(b\). All inputs are equal and all outputs are their negatives. Such a word is either zero or costs at least \(2n\). This proof permits an open walk to witness nonzero use solely through an output. The exact separable relaxation \(2n\) and the physical minimum \(2+2b(b+1)\) give an arbitrarily large ratio at fixed \(n\).

## A complete endpoint table already contains the squares

Use the same graph and take \(0\le s\le b/(2\sqrt n)\). An open walk starting and ending at \(s\) with cost below \(2b(b+1)\) has last scalar exactly \(s\), since \(T=Q/2\) and its norm is smaller than \(T/2\). The ordinary periodic closure at \(s\) satisfies the same no-wrap estimate. Now \(X\) in the energy identity is the ordinary circular shift. A nonconstant integral cycle has at least two nonzero differences, so its cost is at least \(2b(b+1)\). The only walk below this cutoff is the constant one of grade \(2n s^2\). These grades are strictly below the actual signed first minimum.

It follows that polynomial-length rational generating functions of universally bounded denominator index for either the complete endpoint-pair minimum-grade relation or the full path-count table through the true cap would imply \(\#\mathrm P\subseteq\mathrm{FP/poly}\). This applies even at fixed degree \(n=2\). Given an input of length \(l\) to the problem of counting \(0\le s\le\gamma\) with \(s^2=\alpha\bmod\beta_0\), choose \(b=2\bmod4\) of \(O(l)\) bits large enough for every possible \(\gamma\) at that length. Take the least eligible dyadic \(Q\). The generating function for that one graph is polynomial advice if the asserted representation exists. Intersect its indices with the diagonal \(s_0=s_n\), \(0\le s_0\le\gamma\), the strict grade cutoff just proved, and \(E=2n\alpha\bmod 2n\beta_0\). This fixed-dimensional linear set has a short rational generating function. Hadamard product and specialization at one count exactly the required solutions, since each accepted walk is unique. With a nonzero-use flag, account for the zero solution separately. The bounded-index operations and the counting reduction are given in Nguyen and Pak, Theorems 3.7, 3.8 and 9.3. [Complexity of short generating functions](https://doi.org/10.1017/fms.2017.29)

The diagonal \(s_0=s_n\) belongs to the open endpoint table. The actual signed trace asks only for \(s_n=-s_0\). Here its minimum has the closed formula above. The counting implication concerns the size of a particular reusable table representation and gives no superquasipolynomial representation bound.
