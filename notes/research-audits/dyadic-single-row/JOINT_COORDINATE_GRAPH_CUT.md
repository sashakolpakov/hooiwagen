# Exact shortest vectors by graph cuts on bounded integral coordinates

Alexander Kolpakov

Let \(L\) be a marked module lattice of fixed ring rank \(r\) and ordinary dimension \(D=rn\) over the dyadic cyclotomic ring. Its rational Gram and integral mark give a **full ordinary integral chart with polynomial coordinate widths through a valid incumbent**. In any such chart, if deleting \(k\) coordinates leaves a Gram whose off-diagonal entries can all be made nonpositive by sign switches, exact SVP takes \(D^{O(k+1)}\operatorname{poly}(\beta)\) deterministic bit operations after acquiring the chart. Here \(\beta\) includes chart and Gram bit lengths. The algorithm returns one physical shortest word with arbitrary support. For \(k=O(\log D)\) this gives strict quasipolynomial time including chart acquisition, provided the sign test succeeds in a tried chart.

## Acquiring a full chart

Put \(\Phi_D=(\sqrt D+7)^2/(2\pi)\). Apply Theorem B(b) to \(L\) and its ordinary metric dual \(L^\#\), with the dual mark. Let \(B\) be the squared length of the first primal word, and \(b\) the largest length of \(D\) independent dual frame words \(y_1,\ldots,y_D\). In terms of ordinary successive minima (lengths),
\[
 \sqrt B\le\Phi_D\lambda_1(L),\qquad b\le\Phi_D\lambda_D(L^\#),
 \qquad \sqrt B\,b\le D\Phi_D^2 .
\]
The last inequality is Euclidean transference. The frame calls cost expected quantum \(D^{O_r(\log D)}\operatorname{poly}(\beta)\). A verified chart and a nonzero incumbent also suffice when acquired by another method. [Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L423) · [Banaszczyk's transference bound](https://doi.org/10.1007/BF01445125) · [Independent signed reading frames](COMPLEMENTARY_SIGNED_READINGS.md)

For each \(i\), compute \(M_i=L^\#\cap\operatorname{span}_{\mathbb Q}(y_1,\ldots,y_i)\) by integer normal form. Successive quotients \(M_i/M_{i-1}\) are infinite cyclic. Lift one primitive generator from each quotient. Its Gram–Schmidt length \(s_i\) in this order is at most the length of the projection of \(y_i\), hence \(s_i\le b\). The lifts are an integral basis of \(L^\#\). Size-reduce in this order, subtracting nearest multiples of the earlier basis vectors from last to first, to obtain \(v_i\) with Gram–Schmidt coefficients of absolute value at most \(1/2\). The prefix spans and \(s_i\) are preserved. Thus
\[
 \|v_i\|^2\le s_i^2+\tfrac14\sum_{j<i}s_j^2\le (1+(D-1)/4)b^2 .
\]
Integer normal forms, exact rational Gram–Schmidt and size reduction have polynomial bit cost. The Gram–Schmidt rationals are ratios of minors of the initial lifted Gram. The resulting physical length bound also bounds each written coordinate using the corresponding inverse Gram diagonal. [Earlier saturation argument and reciprocal-basis enumeration](../../DUAL_TRIANGULAR_SHELL_COST.md)

Take \(z_i=\langle v_i,x\rangle\). Since the \(v_i\) form a basis of the full dual, the image of \(L\) is exactly \(\mathbb Z^D\); the reciprocal basis gives the inverse map. Write \(q(x)=z^{\mathsf T}Qz\). All words through the incumbent satisfy
\[
 |z_i|\le R_i=\left\lfloor\sqrt{B(Q^{-1})_{ii}}\right\rfloor
       =\left\lfloor\sqrt B\,\|v_i\|\right\rfloor
       \le\sqrt{1+(D-1)/4}\ D\Phi_D^2 .
\]
Compute the floor by rational integer-square-root comparisons. Every integer point in this box is a physical word. The box contains every shortest vector.

## Pinning and minimization

Omit coordinates of radius zero. Enumerate subsets \(P\) of at most \(k\) remaining coordinates. In the residual graph of nonzero off-diagonal entries, find signs \(\epsilon_i\) satisfying \(\epsilon_i\epsilon_j=-\operatorname{sign}Q_{ij}\) on each edge. A graph traversal assigns signs from one root per connected component and detects a contradiction. Charge every rejected set. Stop at the first successful one, since solving its branches is exact. If none succeeds, report failure for this chart and pin budget.

For a qualifying \(P\), enumerate the **actual signed integer** values in \([-R_i,R_i]\) at every pin. Switch signs of the free variables. The new objective has arbitrary univariate terms (including affine terms from the pins), a constant, and cross terms \(\kappa_{ij}z_i z_j\) with \(\kappa_{ij}\le0\). If some pin is nonzero, minimize on the whole remaining box. If all pins are zero, minimize over each of up to \(2D\) nonempty half-boxes specified by one free \(z_i\ge1\) or \(z_i\le-1\). Their union excludes precisely the origin. The all-pinned zero branch has no competitor.

For a box \(a_i\le z_i\le b_i\), introduce binary \(h_{it}=[z_i\ge t]\) for \(a_i<t\le b_i\). Impose \(h_{i,t+1}\le h_{it}\) by directed chain arcs. Then \(z_i=a_i+\sum_t h_{it}\). An arbitrary univariate cost is a constant plus the sum of its successive differences times these indicators. Each cross product contributes affine terms and binary terms \(-w h_{it}h_{ju}\) with \(w\ge0\). Use
\[
              -w h_{it}h_{ju}=w h_{it}(1-h_{ju})-w h_{it}.
\]
The first term is a directed cut arc; the second is unary. Encode each signed unary term by a source or sink arc and a constant. An indicator on the source side has value one. Use capacity one plus the sum of all finite inter-node and terminal capacities on each chain arc. A chain-feasible assignment exists on each nonempty box, so every minimum cut respects the chains. The cut labels give exact minimizing coordinates. Capacities are rational with bit lengths polynomial in the written data and in \(\log(2+\max R_i)\). This is the ordered-label submodular graph-cut construction. [Schlesinger–Flach report and related references](https://cmp.felk.cvut.cz/cmp/software/maxsum/)

Write \(R_*=\max_i R_i\). A cut uses \(O(D(1+R_*))\) vertices and \(O(D^2(1+R_*)^2)\) arcs. There are at most \(\sum_{j\le k}\binom Dj\) sign tests and at most \(2D(2R_*+1)^k\) cut calls after one qualifying set is found. Exact polynomial-time flow and reconversion of the least-cost branch give the time bound for polynomial coordinate widths. This accounts for failed choices, zero exclusion and dense free graphs. An obtuse basis gives the sign condition at \(k=0\); its coordinate widths must still be measured in that basis. [Gupta, Kumar and Raddum, *Obtuse Lattice Bases*](https://arxiv.org/pdf/2009.00384#page=6)

## An odd pivot gives a sign representation of every first

Write \(v_i\) for the original chart basis and \(F_i=\lfloor\sqrt{B(G^{-1})_{ii}}\rfloor\) for the through-incumbent coordinate bounds. For each possible odd pivot \(j\), take columns \(2^a v_i\) for \(i\ne j\), \(4\cdot2^a v_j\) at the pivot, and one column \(2v_j+\sum_{i\ne j}v_i\). Use \(0\le a<s_i\) with \(2^{s_i-1}\ge F_i+1\) off the pivot and \(2(2^{s_j}-1)\ge F_j+1\) at the pivot. Every half-signed sum \(A\sigma/2\) is integral and odd at \(j\). With the last sign positive the nonpivot ranges contain their whole cap intervals and the pivot ranges over the required coefficients congruent to three modulo four. A first is primitive, so a choice of pivot and orientation covers it. Every nonempty signed partial sum of the columns is nonzero. The last column, when used, has pivot coefficient two modulo four. Otherwise the largest selected power on an occupied coordinate dominates all smaller powers there. The polynomial-width chart uses \(m=O(D\log(2D))\) columns.

On each pair give the preference opposite to the sign of its Gram entry and capacity equal to its absolute value. The true grade equals the total violated capacity plus \(C_0=(\sum_i q(A_i)-2\sum_{i<j}|\langle A_i,A_j\rangle|)/4\). On a signing attaining the minimum \(\mu\), partition its signed columns into \(k>4\) parts. Their nonzero original sums have total grade at least \(k\mu\), while the grade of the full sum is \(4\mu\). Expanding the cross terms gives crossing capacity at least \((k-4)\mu/2\). For \(m>4\) the fractional base-packing theorem for the graphic matroid truncated to rank \(m-4\) therefore packs forests of four components with total weight \(\nu\ge\mu/2\) on that pivot. Greedy forest separation and rational linear programming acquire a packing with polynomial support. Enumerating up to \(t\) violations per supported forest and its component signs costs \((m+1)^{O(t+1)}\) times polynomial bit work. Every missed signing has grade at least \(C_0+(t+1)\nu\). Test this bound on every pivot to certify an incumbent, handling \(m\le4\) directly. The quantity \(C_0\) can be negative, so the guaranteed packing weight alone does not bound \(t\).

## Width one can coexist with many required pins

Take dyadic \(n\ge8\), the native signed shift \(J\) on \(\mathbb Z^n\), and
\[
        Q=4nI+\sum_{d=1}^{n/2-1}(J^d+J^{-d}).
\]
The native axis gives \(B=4n\); the spectral lower bound \(Q\succeq(3n+2)I\) gives \(R_i\le1\). The axis also shows \(R_i\ge1\). In fact only signed axes minimize, since every other nonzero integer vector has squared Euclidean norm at least two. Nevertheless the sign-switch test in these coordinates needs **exactly \(n-3\) pins**.

Put \(m=n/2\). Within each of the two consecutive halves all distinct off-diagonal entries are positive. No three vertices of a positive clique can remain after sign switching to nonpositive entries, so each half contributes at most two survivors. This already forces \(n-4\) pins. Suppose four survive, at \(a<b\) in the first half and \(m+c<m+d\) in the second. The cross-entry sign from \(i\) to \(m+j\) is \(\operatorname{sign}(i-j)\), allowing a missing edge at equality. Each within-half pair has opposite switched signs, so the two-by-two cross signs away from zeros must be one of
\[
       \begin{pmatrix}-&+\\+&-\end{pmatrix},\qquad
       \begin{pmatrix}+&-\\-&+\end{pmatrix}.
\]
In the first pattern its top row forces \(a\le c\) and \(a\ge d\), contradicting \(c<d\). In the second its left column forces \(a\ge c\) and \(b\le c\), contradicting \(a<b\). An antipodal pair and a third vertex induce a path, which always admits signs. This proves the exact count for the specified chart. It gives neither a lower bound in every chart nor a hardness result; the displayed input even admits a direct spectral certificate of its first shell.

## Physical check and limits after changing basis

On the integral degree-eight Gram \(56(2I-J-J^{-1})-I+J^3+J^{-3}\), the graph search started from an axis of cost 111. All coordinate radii were two. The forty-fifth pin set tested was the first passing set, containing three sites. The 134 physical cuts returned cost 109. An independent evaluation over all 390,625 words in the box confirmed the value and found 32 signed ties. The solver did not receive any reference word. [Executable check](../../../code/research-audits/dyadic-single-row/joint-coordinate-cut-check/check.py) · [Exact output](../../../code/research-audits/dyadic-single-row/joint-coordinate-cut-check/result.txt)

The native complete-clique example is chart specific. There is also an intrinsic obstruction for the explicit-range implementation on canonical high-minimum unimodular ideals. A separator determinant bound and a path cofactor inequality force either many pins or large numerical ranges in **every** integral chart. This argument does not count interval labels that implicitly represent a whole range. [All-chart width and pin-count bound](NEARBY_BLOCK_FLOORS_AND_CUT_SIGNALS.md#coordinate-widths-separators-and-obtuse-bases-with-pinned-coordinates)

## Implicit intervals and a grounded-coordinate certificate

A switched connected free block \(A>0\) has nonpositive off-diagonal entries. Its inverse is strictly positive: for \(t>\lambda_{\max}(A)\), expand \(A^{-1}=t^{-1}\sum_{m\ge0}(I-A/t)^m\), using connectedness for strict positivity. Complete the square in any pinned branch as \(c_0+(x-\tau)^\mathsf{T}A(x-\tau)\). Choose \(s=A^{-1}{\bf1}\), or \(s=A^{-1}e_j\) for any one coordinate in the component. Put \(u_i=(x_i-\tau_i)/s_i\). Exactly,
\[
 (x-\tau)^\mathsf{T}A(x-\tau)=
 \sum_{i<j}(-A_{ij}s_i s_j)(u_i-u_j)^2
 +\sum_i s_i(As)_i u_i^2 .
\]
All weights are nonnegative. Partition each integer label interval into blocks of consecutive integers. For each block use the real interval between its extreme potentials. An edge lower cost is its weight times the squared distance of its two intervals. For intervals \([a,b]\) and \([c,d]\) this squared distance is \((c-b)_+^2+(a-d)_+^2\). Both terms have nonpositive mixed differences in the two ordered block indices, by convexity of the squared positive part and monotonicity of both endpoint sequences. Unary terms use squared distance to zero. The result is a Monge lower table. Separately, keeping one or more actual integer representatives per block and optimizing over their ordered list gives a Monge upper table and an attaining physical word. An arbitrary Monge table is represented by its unary first differences and nonpositive mixed differences on the binary threshold chains. Thus both optimizations use polynomially many bit operations in the input and the number of blocks and representatives, irrespective of how many integer values a block contains. Keep the nonzero half-boxes separate and restore \(c_0\) before rounding the lower bound to the physical grade grid. Equality with the attained upper grade certifies the optimum. Bisection or splitting at projected values is allowed but every refinement must be paid for. No uniform refinement bound follows from Monge structure alone.

Here is a special case with a completely input-selected partition and candidate, using no numerical width parameter. Work on a connected homogeneous switchable component. Try each ground \(j\), put \(s=A^{-1}e_j,\ z=s/s_j,\ g=1/s_j\). For integral \(z\) its physical cost is \(g\). Any integral word with \(x_j\ne0\) costs at least \(g\) by the grounded unary term. If \(x_j=0\), let \(S\) be its nonempty support. Every boundary edge \(i\in S,k\notin S\) contributes at least \((-A_{ik})s_k/s_i\). Compute the minimum directed capacity over such supports by minimizing the \(i\)-to-\(j\) cut for every \(i\ne j\). If that minimum is at least \(g\), the algorithm returns a shortest word \(z\), with all failed grounds charged. A strict boundary bound gives precisely \(\pm z\): equality with \(x_j\ne0\) needs \(|x_j|=1\) and equal potentials along every edge. Disconnected components are optimized separately; the smallest component optimum wins when all are certified. This uses only rational linear algebra and graph cuts, polynomially in binary input size.

For example \(2\|x-My\|_0^2+\|y\|_0^2\) on the marked rank-two coefficient module has an arbitrarily large positive binary integer \(M\). In each two-site component the ground \(y\) gives \(z=(M,1)\), \(g=1\), with directed boundary lower bound 2. All \(2n\) shortest words have a coefficient of magnitude \(M\). An axis incumbent of cost 2 gives a numerical \(x\)-range of order \(M\). The directed-cut test recovers the actual words using polynomial work in \(\log M\). The input is ordinarily decomposable and is an integral shear of a diagonal metric. This example verifies a genuine escape from explicit integer-label listing. General integral ground response or sufficient interval tightness on arbitrary marked inputs remains unproved.

## Exact cuts on nonuniform label sets

One full dual basis can control label counts in a different full dual basis. Let \(u_1,\ldots,u_D\) be the bounded-width basis constructed above, and write a trial chart \(v_i=\sum_j c_{ij}u_j\) in the full dual, with its integral change of basis verified unimodular. Suppose each row has at most \(h\) distinct nonzero magnitudes \(a=|c_{ij}|\). For a physical word through \(B\), the signed readings \(d_j=\langle u_j,x\rangle\) satisfy \(|d_j|\le R_j\). Its \(i\)-th coordinate in the trial chart belongs to
\[
 {\cal L}_i=\left\{\sum_a a\,t_a:\ t_a\in\mathbb Z,\quad
 |t_a|\le \sum_{j:|c_{ij}|=a} R_j\right\}.
\]
Indeed \(t_a\) can be taken as \(\sum_{j:|c_{ij}|=a}\operatorname{sign}(c_{ij})d_j\). Enumerating, sorting and deduplicating these sums costs \((2D\max R_j+1)^h\operatorname{poly}(\beta)\) per row, including duplicates. The numerical magnitudes of the \(a\)'s enter only through their bit lengths. The new chart can have very wide coordinate intervals and still have \(D^{O(h)}\) distinct labels per coordinate.

There is another source of small lists directly in the trial chart with Gram \(Q\). Suppose the \(j\)-th coordinate already has a certified covering list \(T_j\) through \(B\). For \(i\ne j\), in coordinate order \(i,j\) form \(H=[(Q^{-1})_{\{i,j\},\{i,j\}}]^{-1}\). The exact minimum over the other real coordinates at \((a,t)\) is
\[
 H_{11}\left(a+\frac{H_{12}}{H_{11}}t\right)^2+
       \left(H_{22}-\frac{H_{12}^2}{H_{11}}\right)t^2 .
\]
For each \(t\in T_j\), retain the interval of integers \(a\) at which this expression is at most \(B\). Compute both endpoints by exact comparisons of squared rationals, including equality. The union covers every affordable \(i\)-label. Sort and merge the intervals before listing their elements. This gives the union's exact cardinality in polynomial time in \(|T_j|\) and the written bit lengths, even when the cardinality exceeds the allotted budget. Existing lists can be intersected. One can start with small unary-radius lists, try every ordered pair, and propagate from successfully covered coordinates; at most \(D\) passes suffice when each new coordinate is accepted only once. This last rule suffices for any order of discovery in which one previously covered coordinate gives a small union. Further intersections are optional. No cyclic assumption of a small list for both coordinates is needed.

For any certified sorted lists of size at most \(W\), try pin sets as above, using actual list entries at the pins. Negating a switched list preserves its finite ordered-label representation after reversing its order. To exclude zero, restrict one free coordinate to the positive or negative part of its list as needed. For a list \(a_0<\cdots<a_m\) write
\[
 z=a_0+\sum_{t=1}^{m}(a_t-a_{t-1})h_t,\qquad h_t=[z\ge a_t].
\]
The chain constraints are unchanged. All gaps \(a_t-a_{t-1}\) are positive, so any switched cross term still expands with nonpositive binary product coefficients. Unary terms telescope using differences between consecutive listed values. The cut minimizes exactly on the full list product, even if some combinations fall outside the energy cap: they are still physical words in the verified full chart. Every actual shortest word remains in the product. The total cost after list acquisition is \(D^{O(k+1)}W^{k+O(1)}\operatorname{poly}(\beta)\), including all failed sign tests, pin assignments and half-boxes. With the grouped lists this is \(D^{O(h(k+1))}\operatorname{poly}(\beta)\), strict quasipolynomial for \(h(k+1)=O(\log D)\). The same price applies when projected lists are acquired within that budget. Acquiring a trial chart with the joint properties is a separate requirement; both tests are input-computable on each candidate.

## A fractional ground response and an indecomposable marked example

First consider \(q(x,y)=(3x-(3M+1)y)^2+3y^2\) with integer \(M\ge2\). Its minimum is 4, attained only at \(\pm(M,1)\). For \(y=0\) the nonzero cost is at least 9, for \(|y|\ge2\) it is at least 12, and for \(y=1\) the closest integer to \(M+1/3\) is \(M\). The single-ground real response normalized to last coordinate one is \((M+1/3,1)\), so the integral-response test does not supply this winner. In fact for any positive scaling \(s\) with \(As\ge0\), where \(A\) is the Gram, \(r=s_1/s_2\ge(3M+1)/3>1\). The support-only lower bound on full support is
\[
       (As)_1/s_1+(As)_2/s_2
             =\operatorname{tr} A-3(3M+1)(r+1/r).
\]
This decreases on the admissible ratios and attains at most 3. The original value grid is integral, so rounding that floor does not recover 4. Yet incumbent 9 forces \(|y|\le1\); splitting the ordered \(x\)-intervals between \(M\) and \(M+1\) and at the reflected gap handles the two signs of \(y\). When \(y=0\), exclude \(x=0\). The interval lower and upper optima both equal 4. Repeating these two-dimensional forms on native coefficient pairs is ordinarily decomposable, just as in the integral-ground example above.

For an **ordinarily indecomposable** example, let \(n\ge4\) be dyadic, \(J\) the native signed rotation, \(x,y\in R_n\) in coefficient coordinates, and
\[
   q(x,y)=\|3x-(3M+1)y\|_2^2+
                 y^{\mathsf T}(3I-J-J^{-1})y,\qquad M\ge2 .
\]
This is an integral positive rank-two marked form. Write \(C=3I-J-J^{-1}\). All its eigenvalues exceed 1 because the signed rotation has no eigenvalue 1. For \(y=0\) the nonzero minimum is 9. For \(\|y\|^2\ge4\), the \(C\)-term alone costs more than 4. At \(\|y\|^2\in\{2,3\}\), all nonzero entries are signed units, so the residual squared cost is at least \(\|y\|^2\) by reduction modulo 3; the total exceeds 4. At \(y=\pm e_i\) the \(C\)-term is 3 and only \(x=My\) achieves residual cost one. The complete signed minimum shell is therefore \(\{\pm v_i\}\), \(v_i=(Me_i,e_i)\), at grade 4.

Every shortest vector in an integral orthogonal direct sum lies in one summand. Adjacent \(v_i,v_{i+1}\) have nonzero pairing from \(C\), so all \(v_i\) belong to the same summand. Also \(w_i=((M+1)e_i,e_i)\) costs \(4+3=7<2\mu\) and likewise belongs to a single summand. Its pairing with \(v_i\) is \(-2+3=1\), so it belongs to the same summand as \(v_i\). The \(v_i,w_i\) span the whole lattice integrally, proving ordinary indecomposability.

Take the written native chart and incumbent 9 from a pure \(x\)-axis. Since \(C\succeq I\), each \(y_i\) has at most seven initial labels, from \(-3\) to 3. The exact real projection to \((x_i,y_i)\) retains the bound \(|3x_i-(3M+1)y_i|\le3\) because it holds for every real completion through the cap. Each fixed \(y_i\) admits at most three integers \(x_i\), for a union of at most 21 labels. Checking every ordered coordinate pair finds these projections without being told which coordinates are partners. Every minimizer has an \(x\)-entry of magnitude \(M\). The \(x_i,y_i\) off-diagonal is negative, and the only positive off-diagonal in the signed \(y\)-cycle is its wrap edge. Pinning one endpoint makes every remaining off-diagonal nonpositive. Thus the list algorithm recovers a true shortest word in polynomial bit time uniformly in \(n\) and \(\log M\), even for exponentially large \(M\). The integral shear \(x\mapsto x-My\) removes \(M\) from the abstract isometry class. The separation measures the costs of explicit intervals and projected label sets in the stated written chart. Hiding that chart under an additional basis change would require chart acquisition.

For a separate degree-four replay of the indecomposable example we set \(M=2^{70}+1\). The solver used the Gram alone after fixture construction. The largest numerical radius was 2,318,635,914,329,199,678,943. Two-coordinate Schur projections left seven possible values on each wide coordinate and three on each other coordinate. Sixteen exact cuts with one pinned site returned cost 4, improving the axis cost 9. An independent calculation optimized the first track for each of 2,401 second-track assignments and confirmed eight signed ties. [Nonuniform-label replay](../../../code/research-audits/dyadic-single-row/joint-coordinate-cut-check/check_large_labels.py) · [Exact output](../../../code/research-audits/dyadic-single-row/joint-coordinate-cut-check/large-label-result.txt)
