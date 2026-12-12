# Propagating minimum ties before reading successor prefixes

Let \(L\) be the original lattice with rational positive metric \(G\), let \(U\) be a verified incumbent, and let \(f\) stand for an unknown original minimum in the current affine chart. A proved tie is a known \(v\in L\) for which \(f+v\) must also be an original minimum whenever this chart contains \(f\). A positive zero mixture of legal energy comparisons supplies such ties. The steps below work on necessary conditions for a minimum. Every reported word is checked in the original lattice and metric. [Acquiring ties from legal rivals](PREFIX_RESPONSE_CYCLES.md)

## Closing a finite graph of priced addresses

Suppose each priced prefix \(x\) has suffix \(y\), necessary affine equations, and several guaranteed tight moves to prefixes \(z\). A move sends the suffix to \(Ty+w\). Store the affine solution space \(A_x\) of the local equations and replace it by
\[
             A_x\cap\bigcap_{x\to z}\{y:Ty+w\in A_z\}.
\]
An empty space propagates along every incoming tight move. An unpriced successor initially supplies the entire suffix space. A successor proved outside a cap containing every original minimum supplies the empty space. At a fixed point the equations include the pullbacks along all finite paths. This holds for arbitrary directed paths, including moves between different strongly connected components.

For suffix dimension at most \(s\) there are at most \((s+1)N\) strict space changes at \(N\) addresses, counting an empty space as dimension \(-1\). A worklist revisits an edge when its destination space changes. For a bit bound keep independent actual path-pulled rows as witnesses and reduce temporary bases for rank comparisons. A path of length at most \((s+1)N+1\) suffices for each basis row by simultaneous rounds. Homogeneous affine matrix products have bit size polynomial in the path length and input heights. All intermediate prefixes used as addresses and all priced moves are included in this bound. To prepare a uniform physical shell, the remaining affine lattice fibers and their multiplicities still require pricing. A consistent point space directly gives a physical trial.

## Completing every tie in the span of known translations

Work now on a single original chart. The labels of later towers can be unknown. Suppose \(v_1,\ldots,v_j\) are proved translation ties. Put
\[
 D=\operatorname{span}_{\mathbb Q}\{v_i\},\qquad S=L\cap D .
\]
The equations \(2\langle f,v_i\rangle_G=-q(v_i)\) determine the projection \(p=\operatorname{proj}_D f\) by rational linear algebra. Inconsistency or \(q(p)>U\) excludes the chart. First check \(p\) as a possible original word. On the remaining branch \(f\notin D\), every word \(f+s\) with \(s\in S\) is nonzero, and
\[
 q(f+s)-q(f)=\|p+s\|_G^2-\|p\|_G^2 .
\]
Compute a closest point to \(-p\) in the saturated lattice \(S\), whose basis follows by integer kernels. If its distance is strictly less than \(\|p\|_G\), this branch cannot contain a minimum. Otherwise define the exact tie set
\[
             V=\{s\in S:\|p+s\|_G=\|p\|_G\}.
\]
Every \(s\in V\) is now a proved tie, for every remaining candidate minimum. Moreover these are **all** its translation ties lying in \(D\), independent of the remaining suffix. The set has at most \(2^r\) elements for \(r=\dim D\). Two different nearest points in one class modulo \(2S\) would have a strictly closer integral midpoint. Exact closest-value and coordinate-prefix feasibility can list the ties with \(2^{\operatorname{poly}(r)}\) times polynomial bit cost. The coordinate bounds use \(q(s)\le4U\) and the inverse metric. An explicit small-rank enumeration in the replay has its nodes charged separately.

Choose a written input bank \(W\subset L\) of native translations. At all offsets \(s\in V\), impose the legal comparisons
\[
             \Delta_{s,w}(f)=q(w)+2\langle f+s,w\rangle_G\ge0,
             \qquad w\in W.
\]
These are inequalities on the **original** variable \(f\). No query to a successor's prefix or residue is required. To protect the nonzero condition, one can skip moves for which the original chart permits \(f+s+w=0\). Alternatively, check the named exceptional word \(-s-w\) directly before using the inequality on the remaining minima. When a chart depends on additional eligibility conditions, the move must preserve the original problem's feasibility. A constraint on the starting prefix need not be preserved by a move to a different prefix.

Intersect all these inequalities with the previously priced rational polyhedron for \(f\) and its projection equations. Infeasibility rejects the remaining branch. If an inequality is identically tight on the resulting polyhedron, then \(s+w\) is another proved tie. Test tightness by LP maximization. When \(w\notin D\), this strictly enlarges \(D\). Recompute its saturation and projection, handling \(f=p\) anew. Reject any purported tied offset of squared norm greater than \(4U\). This keeps integral coefficient sizes bounded by the original metric, including on spurious branches.

For the version protecting zero by direct exceptional-word tests, the LP needs **one comparison per direction**. Among all the closest ties take an \(s_w\) minimizing \(\langle s,w\rangle_G\). Its inequality implies every other inequality for \(w\). If a different offset gives a forced equality, this extremizer also gives one. A witness suffices, and \(s_w+w\) is outside \(D\) precisely when \(w\) is. Directly test \(-s_w-w\); on the remaining candidates all the implied inequalities hold even when their own rival would need a zero exception. This deduction uses their relative constants.

An exact CVP oracle on \(S\) obtains the extremizer by a lexicographic perturbation toward \(-p-\varepsilon w\), projecting the target onto \(D\) if necessary. Take \(H\) clearing the denominators of \(q(s)+2\langle p,s\rangle_G\) in an integer basis of \(S\). For \(0<\varepsilon\le1\), comparison with zero bounds the norm of a perturbed closest point by \(2(\|p\|_G+\|w\|_G)\). The same bound holds for an original closest tie. Take an integer \(C>4(\|p\|_G+\|w\|_G)\|w\|_G\) and \(2\varepsilon C<1/H\). The perturbation cannot reverse a positive unperturbed gap, and among nearest ties it minimizes the stated scalar product. All choices have polynomial bit length.

Each successful repeat raises the rank of the saturated translation span. Up to rank \(k\) the total price is \(2^{\operatorname{poly}(k)}\operatorname{poly}(S_{\rm in},|W|)\) for a polynomial-size initial chart, including the LPs, failed trials, direct exceptional tests and saturated CVPs. If \(S\) has a cheaper independent CVP algorithm, the extremizer version can continue at its actual cost. At rank overflow the projection equation remains a valid section of the original variables. Its new rank on the unknown suffix is computed explicitly; some rows may have already been fixed by the initial prefix.

At a stall with no tight exterior direction, LP supplies a real point strictly satisfying all the extremal inequalities for \(w\notin D\). Average one strict witness per such direction. This certifies the limit of the stated rule on the current polyhedron. Every chain of these forced translation ties that would leave \(D\) must take its first outside step from an offset already included in the exact span saturation. A stronger integer relaxation, additional comparison moves or differently conditioned source charts can still add information. There is no bound here on the number of original first-overflow prefixes or a proof that every such prefix grows an informative tie span.

## Native check

The degree-eight input is \(p=113,\omega=35\). Its native LLL incumbent is five. The first six LLL coordinates form the prefix, leaving two integer suffix coordinates. An exact Schur projection takes 119 nodes and supplies 39 prefixes. Independently rotated pairs of LLL rows give a bank of 2,048 nonzero native shifts of energy between the incumbent and four times the incumbent. Opposite proportional suffix gradients give 52,820 nonconstant candidate affine pair conditions on the prefix. The replay tests every condition at every prefix, then retains just the first eligible pair with identically zero positive weighted sum per prefix. This restriction sets the local readout budget. Thirty-two prefixes receive one equation and seven receive none. [Native replay](../code/experiments/native_tie_propagation.py)

After three graph passes, nine prefixes are empty, seven have no equations, fourteen have one equation and nine are points. All nine direct point reads are genuine shortest words. No single local certificate in this pass has rank two. A larger local menu on this fixture can expose some points without propagation.

The second test processes each original address independently. It saturates the two tied offsets supplied by its initial pair and uses each even-energy slice of the bank separately, without reading any successor's prefix table. On each arm it compares the initial affine line using the same bank at zero versus using it at all closest ties. The 32 span CVPs take 210 enumeration nodes. Thirty spans pass that test, yielding 240 priced slice comparisons and 128,212 individual affine line comparisons. In 24 cases the origin-only relaxation leaves an interval and the additional offsets leave a single rational point. Eighteen of those reads pass the physical cap. At prefix \((-1,-1,0,0,0,-1)\), the 48 energy-six shifts and three closest ties recover \((0,-1,-1,0,-1,0,1,1)\). The two tests share the initial 2,059,980 pair-condition evaluations. Independent enumeration after both reads takes 181 nodes and confirms 32 shortest words in 29 occupied prefixes. This fixture already attains the minimum with native LLL; it verifies acquisition of actual suffix coordinates and the extra information in transported comparisons.
