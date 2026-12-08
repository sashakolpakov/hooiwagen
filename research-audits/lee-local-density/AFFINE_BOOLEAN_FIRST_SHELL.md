# Independent set on an affine Boolean slice near the first shell

An explicit affine realization of the independent-set score gives an algorithm for the graph whenever some optimum costs at most a bounded multiple of the cheapest bit flip. At the coefficients used in the Sidon construction the algorithm is polynomial for a fixed multiple. The metric may depend on the graph, couple arbitrarily many coordinates, and assign different costs to different flips.

## Input and retention

Let a graph on \(s\ge1\) vertices have positive rational vertex weights \(\eta_i\) and positive rational edge coefficients \(\lambda_{ij}\). Put \(\eta_0=\min_i\eta_i\). The Boolean score is
\[
 F(z)=C-\sum_i\eta_i z_i+2\sum_{ij\in E}\lambda_{ij}z_i z_j .
\]
If \(2\lambda_{ij}\ge\min(\eta_i,\eta_j)\), removing a cheaper endpoint of an occupied edge never increases the score. Its minimum is \(C\) minus the maximum independent-set weight. The algorithms below return an actual maximum-weight independent set.

Take an explicit affine map \(w(z)=a+\sum_i v_i z_i\) with positive quadratic cost \(q=\|\cdot\|^2\). Its rational Gram data have total bit length \(\beta\), including all graph weights. Every \(v_i\) is a nonzero admissible homogeneous word. Write \(D_i=q(v_i)\) and \(D_0=\min_iD_i\). Given \(\kappa\ge1\), assume
\[
 |q(w(z))-F(z)|\le\varepsilon\eta_0
 \quad(z\in\{0,1\}^s),\qquad
 q(w(\mathbf1_S))\le\kappa D_0 \tag{1}
\]
for at least one maximum-weight independent set \(S\). The second condition holds with \(\kappa=1\) if any such assignment supplies a homogeneous first-shell word. Only the graph, its weights, the \(D_i\) and \(\kappa\) are needed to run the algorithm. Bounds may replace \(s\) by \(s+1\).

**Theorem.** For \(\lambda_{ij}\ge\sqrt{\eta_i\eta_j}\) and \(\varepsilon\le1/(1000\kappa)\), exact maximum-weight independent set takes \(s^{O(\kappa)}\operatorname{poly}(\beta)\) deterministic time under (1). For exact scores, one need guess at most \(\lfloor(24+16\sqrt2)\kappa\rfloor\) vertices, at most 46 when \(\kappa=1\).

The four Boolean corners \(0,e_i,e_j,e_i+e_j\) give inner products within \(2\varepsilon\eta_0\) of \(\lambda_{ij}\) on edges and zero on nonedges. For a selected \(i\in S\), compare \(w=w(\mathbf 1_S)\) and \(w-v_i\). Independence makes the score difference \(\eta_i\), so
\[
 |2\langle w,v_i\rangle-(D_i-\eta_i)|\le2\varepsilon\eta_0 . \tag{2}
\]

In the proof put \(b_i=v_i/\sqrt{\eta_i}\). Their off-diagonal inner products have error at most \(2\varepsilon\) from the normalized edge coefficients. On the inexpensive set \(C_0=\{i:D_i/\eta_i<4/3\}\), an induced path \(i,j,k\) would give \(b_i-\tfrac32 b_j+b_k\) of squared norm at most
\[
 (17/4)(4/3)-6+16\varepsilon=-1/3+16\varepsilon<0 .
\]
Thus \(G[C_0]\) is a union of disjoint cliques. Otherwise a shortest path between nonadjacent vertices in a component begins with an induced three-vertex path.

For \(i\in T=S\setminus C_0\) let \(u_i=v_i/\sqrt{D_i}\). By (2),
\[
 \langle w,u_i\rangle\ge
 \tfrac12\sqrt{D_i}\big[1-\tfrac34(1+2\varepsilon)\big]\ge\sqrt{D_0}/9 .
\]
The off-diagonal Gram entries of these unit vectors have magnitude at most \(3\varepsilon/2\le1/(500\kappa)\) by independence. For \(j=|T|\) the row-sum bound gives maximum eigenvalue at most \(1+j/(500\kappa)\). Hence
\[
 jD_0/81\le\sum_{i\in T}\langle w,u_i\rangle^2
 \le(1+j/(500\kappa))\kappa D_0 ,
\]
so \(j<100\kappa\). Enumerate all independent subsets of the complement of \(C_0\) of size at most \(\lfloor100\kappa\rfloor\). For each, delete its neighbors in \(C_0\) and add a heaviest vertex from each surviving clique. Return the heaviest independent set found. The guessed sets include \(T\), and every compared solution is feasible. All algorithmic comparisons are rational.

For exact scores use \(C_0=\{i:D_i<\sqrt2\,\eta_i\}\), comparing squared rationals. The path test with \(b_i-\sqrt2 b_j+b_k\) gives a strictly negative squared norm. The expensive \(u_i\) selected in \(S\) are orthonormal and each squared reading is at least \(D_0(1-1/\sqrt2)^2/4\). Bessel's inequality proves the sharper count.

**An unconditional capped value.** For exact scores, the same procedure computes
\[
 \min\{\kappa D_0,\ \min_{z\in\{0,1\}^s}q(w(z))\}
\]
even when the retention condition in (1) is unknown or false. If the Boolean minimum is at most the cap, some independent optimum attains it and the enumeration recovers it. If it exceeds the cap, every evaluated word exceeds the cap. Return the smaller of the cap and the best enumerated word. At \(\kappa=1\) this gives the exact value on the union of the Boolean slice and the homogeneous single-bit flips. A nonzero tag ensures every affine word is an admissible nonzero candidate. This operation also holds at the weaker edge penalties below, with the corresponding runtime.

## Weaker edge penalties

The endpoint \(\lambda_{ij}\ge\tfrac12\sqrt{\eta_i\eta_j}\) still gives deterministic quasipolynomial time for polylogarithmic \(\kappa\). For unit weights this includes a total edge penalty equal to the reward for one vertex. Take \(\varepsilon\le1/(100000\kappa)\) and \(C_1=\{i:D_i/\eta_i<59/58\}\).

This inexpensive graph excludes the induced tree of three paths of three edges joined at a common endpoint. On that tree use coefficient 4 at the center and \(-3,2,-1\) along each arm. The sum of squares is 58, the sum of absolute coefficients 22, and the sum of absolute products over edges 60. All edge products are negative. The indicated linear combination of the \(b_i\) would have squared norm bounded by
\[
 (59/58)58-2(1/2)60+2\varepsilon\,22^2=-1+968\varepsilon<0 .
\]
For \(i\in S\setminus C_1\), (2) gives \(\langle w,u_i\rangle\ge\sqrt{D_0}/120\) since \((1-116\varepsilon)/118\ge1/120\). Mutual coherence is at most \(2\varepsilon\le1/(50000\kappa)\). The same row-sum argument gives \(|S\setminus C_1|<21000\kappa\). Enumerate these vertices and solve maximum-weight independent set on each surviving graph using the quasipolynomial algorithm for graphs excluding this fixed subdivided claw. This takes \(s^{O(\kappa)}\exp((\log(s+1))^{O(1)})\operatorname{poly}(\beta)\). Positive rational weights may be cleared to integers with polynomial total bit length. [Gartland, Lokshtanov, Masařík, M. Pilipczuk, M. Pilipczuk and Rzążewski, STOC 2024](https://arxiv.org/abs/2305.15738)

A path proof gives an explicit exponent when \(\lambda_{ij}\ge(1+\sigma)\sqrt{\eta_i\eta_j}/2\) for \(0<\sigma\le1\) and \(\varepsilon\le\sigma^2/(1000\kappa)\). Classify \(D_i/\eta_i<1+\sigma/2\) as inexpensive. On an induced path of \(t=\lceil8/\sigma\rceil+2\) inexpensive vertices, alternately add and subtract the \(b_i\). Dividing the squared norm by \(t\) bounds it by
\[
 (1+\sigma/2)-(1+\sigma)(1-1/t)+2\varepsilon t<0 ,
\]
using \((1+\sigma)/t\le\sigma/4\) and \(2\varepsilon t\le22\sigma/1000\). At each selected expensive vertex the reading is at least \(\sigma\sqrt{D_0}/8\), and mutual coherence is at most \(2\varepsilon\). Thus fewer than \(80\kappa/\sigma^2\) expensive vertices enter \(S\). The exact induced-path-free graph algorithm gives cost \(s^{O((\kappa+\log^3(s+1))/\sigma^2)}\operatorname{poly}(\beta)\). [Gartland and Lokshtanov, FOCS 2020](https://arxiv.org/abs/2005.00690)

## Fixed padding with a unique winning choice

For unit vertex and edge coefficients, up to common scale \(\eta>0\), adjoin a disjoint \(K_{7,8}\) to the source graph. It adds eight to the independence number and has the larger side as its unique optimum. For an exact affine realization every logical optimum costs at least \(8D_*/7\), where \(D_*\) is the cheapest homogeneous flip among the fifteen added vertices.

Within each part \(T\) the \(v_i\) are orthogonal. Put \(X_T=\sum_{i\in T}v_i\) and \(S_T=q(X_T)=\sum_{i\in T}D_i\). Across the parts the sum vectors have inner product \(56\eta\). Cauchy's inequality shows that one part has \(S_T/|T|\ge\sqrt{56}\eta>7\eta\). Fix an optimal original assignment and select all of this part in the padding. Its word \(w_T\) costs at most the logical optimum plus \(\eta\). Removing any selected vertex of \(T\) raises its cost by \(\eta\), so \(2\langle w_T,X_T\rangle=S_T-|T|\eta\). Thus the winning cost is at least
\[
 \frac{(S_T-|T|\eta)^2}{4S_T}-\eta
 \ \ge\ S_T\left(\frac{(6/7)^2}{4}-\frac1{49}\right)
 \ \ge\frac87D_* .
\]
Every original winning word stays above a homogeneous flip after any positive metric perturbation within factors \(1\pm\delta\) for \(\delta<1/15\).

## Scope

The Sidon-site instance realizes this Boolean objective with unit weights. The earlier reweighting argument assumes preservation of comparisons on the entire integral affine slice. The present proof uses only Boolean scores and allows different lengths at different vertices. Earlier binary-flat obstructions require a full collection of representatives below a common cap. The padding argument compares two scores differing by one vertex and has a unique winning choice in the added component. [Sidon reduction](../dyadic-single-row/HALF_CENTER_THERMAL_BIT_HARDNESS.md) · [Full-slice reweighting](SATURATED_SPAN_AFFINE_LIFT.md) · [Affine-floor bounds](EXACT_AFFINE_FLOOR_LIMITS.md)

The occupied-edge Boolean corner matters. On a star, take \(v_i=e_i\) and \(a=-\sum_i e_i\) in the standard integral lattice. Then \(q(w(\mathbf1_S))=s-|S|\) on every independent set, and the set of all leaves costs exactly \(1=D_0\). All vertices would be classified as inexpensive. On an occupied edge the required penalty is missing, so the three-vertex test would fail.

Any number of affine auxiliary lanes with a joint positive quadratic metric give another affine map and quadratic form in (1). A polynomial list of alternative presented maps can be treated by running the appropriate search on each and retaining the heaviest verified independent set. It is enough for one map to satisfy the theorem. For the elementary or fixed-claw branch, test the inexpensive graph for the forbidden graph first by enumerating three or ten vertex labels. This bounds the work even on invalid maps. A full tensor power with the tensor-product metric contains the tensor power of a cheapest homogeneous flip, raising the strict padding ratio to the corresponding power. The theorem leaves open nonlinear completions varying with the assignment, sublattices of tensor powers omitting these competing words, and transformations preserving only the winning decision. A uniform polynomial compiler satisfying the first theorem at \(\kappa=1\) on every graph would put ordinary Independent Set in polynomial time. The result does not decide the unrestricted first minimum of a marked lattice.
