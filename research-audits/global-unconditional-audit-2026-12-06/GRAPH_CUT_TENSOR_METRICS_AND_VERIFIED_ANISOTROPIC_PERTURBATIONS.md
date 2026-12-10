# Graph-cut tensor metrics and verified anisotropic perturbations

Published constructive note, 10 December 2026. This extends the weighted-path control to every written connected graph Dirichlet form and a measured class of perturbations allowing positive off-diagonal entries. The proof auditor supplied the two-tree-edge quadratic basis and explicit rational packing construction; root supplied the threshold-component argument and determinant scope, and the Socratic peer checked and simplified the packing analysis. The tree-packing/minimum-cut approach is classical, as credited in Section7. Every algorithm needed here is given at polynomial binary cost; no minimum-cut, first-shell or capped-value oracle is supplied.

## 1. Original words are graph cuts at the first grade

Let a connected undirected graph have vertices {0,1,...,N}, N>=2, and m positive rational edge weights w_e. Combine parallel edges, discard zero weights and loops, and ground x_0=0. Its actual source is Z^N with positive Gram C defined by

    q_C(x)=sum_{e={u,v}} w_e (x_u-x_v)^2.                    (1)

Let lambda be the smallest nontrivial cut weight, used only in the proof. For an integer word, put a=min_v x_v and b=max_v x_v, including x_0=0. The exact level-set identity gives

    q_C(x)>=sum_e w_e |x_u-x_v|
          =sum_{t=a}^{b-1} w(delta({v:x_v>t}))
          >=(b-a)lambda.                                    (2)

Every level set in that sum is nonempty and proper. Each nonzero word has b-a>=1, while a minimum-cut indicator attains lambda. Thus mu(C)=lambda. Equality forces b-a=1; the actual first words are precisely the signs of minimum-cut indicators whose cut side avoids the grounded vertex. Their acquisition is not assumed in the subsequent construction.

## 2. One tree gives an actual unimodular quadratic value basis

Fix a written spanning tree T and orient each edge away from vertex0. Let d_e=x_child-x_parent. This is an acquired unimodular integer coordinate change: the inverse sums differences along the rooted path. Write S_e for the descendant vertex set below edge e. A cut indicator crossing one tree edge is the indicator of S_e and has d=e_e.

For two distinct tree edges e,f, their descendant sets are either disjoint or nested. If disjoint, put s_ef=+1; if nested, put s_ef=-1. Up to an overall sign, the cut crossing precisely e,f has difference vector e_e+s_ef e_f: its support is the symmetric difference S_e triangle S_f. These are all cuts crossing at most two tree edges. There are

    P=N+binom(N,2)=N(N+1)/2                                  (3)

distinct original cut lines in this list.

The raw quadratic value lattice for Phi_2(d)=(d_e^2,d_e d_f for e<f) is ALL Z^P, as shown by values at the standard basis and pair sums. Form a matrix V_T whose first N columns are Phi_2(e_e) and whose remaining columns are Phi_2(e_e+s_ef e_f). In square/mixed row order it is block triangular with diagonal blocks I_N and diag(s_ef), hence unimodular. Equivalently its integral dual coordinate functions are

    f_ef=s_ef d_e d_f,
    f_e=d_e^2-sum_{f!=e} s_ef d_e d_f.                       (4)

They evaluate as the identity matrix on the P listed tags. The coefficient matrix A_T=V_T^(-1) is therefore integral, and H_T=A_T^t A_T is positive integral unimodular. Transport H_T through the degree-two map of the tree coordinate change to the original Phi_2(x) coordinates. Every listed cut tag remains a unit, and the entire unit set consists of their signs. All these statements concern the actual value lattice, not its rational saturation.

The tree, the cut words and all matrices have polynomial size and bit height in N. In original coordinates every cut word has only zero/one entries, up to an overall sign, so its quadratic tag does too. Exact inversion of the unimodular P-by-P matrix and formation of its Gram have polynomial bit cost. The metric depends on the tree and the written source coordinates, not on a winning cut or grade.

## 3. An elementary deterministic packing with polynomial support

The following rational algorithm acquires trees covering EVERY minimum cut. Logarithms in its proof are natural logarithms. Rescale the capacities by their smallest positive value, so min_e w_e=1. At the end the graph's cuts and trees are unchanged; multiply the returned packing weights by that original smallest capacity when using them with the original C and lambda, including in Section6. Since N>=2 and the graph is connected, m>=2. Fix

    epsilon=1/8,   delta=m^(-8),   ell_e=delta/w_e.

Start with an empty weighted tree list. While the minimum spanning-tree length in ell is less than1, choose such a minimum tree T, put alpha=min_{e in T} w_e, add weight alpha to T, and update

    ell_e <- ell_e (1+epsilon alpha/w_e)  for e in T.         (5)

All arithmetic and stopping comparisons are exact rational operations. Minimum spanning trees are obtained by sorting lengths and adding edges joining different components. For any threshold t, this rule leaves exactly k(t)-1 selected edges longer than t, where k(t) is the number of components using edges of length at most t. Every spanning tree needs at least that many long edges. Integrating over t proves both minimality and

    MST(ell)=integral_0^infinity (k(t)-1) dt.

The initial tree cost is at most N delta<1. In any update each selected edge has ell_e<1, and alpha/w_e<=1. Thus every length remains at most1+epsilon. At least one selected bottleneck edge is multiplied by1+epsilon; charge that iteration to one such edge. Edge e can receive at most O(log(w_e/delta)) charges because it starts at delta/w_e. The algorithm therefore stops after O(m(log w_max+log m)) iterations. Multiplying that many rational factors of polynomial written height keeps all lengths, tree weights and counters at polynomial bit height. There is no iteration over a numerical capacity or over all spanning trees.

Let D=sum_e w_e ell_e. For any positive lengths, the edges longer than t include all edges between the k(t) short-edge components. When k(t)>=2, each component has cut weight at least lambda, so those intercomponent edges have total weight at least lambda k(t)/2. Hence

    D=integral_0^infinity w({e:ell_e>t})dt
      >=(lambda/2) MST(ell).                                (6)

In one iteration, (5) gives D_new=D+epsilon alpha MST(ell)<=D exp(2 epsilon alpha/lambda). If W_raw is the sum of the added tree weights and D_f is the final D, then

    W_raw >= lambda/(2 epsilon) log(D_f/(m delta)).           (7)

Let rho be the maximum edge load divided by its capacity in the raw packing. The inequality log(1+epsilon z)>=z log(1+epsilon), 0<=z<=1, follows from concavity of log. Applying it to every update of an edge, and using w_e ell_e<=D_f, gives

    rho <= log(D_f/delta)/log(1+epsilon).                     (8)

At stopping MST(ell)>=1 and D_f>=MST(ell)>=1 because all capacities are at least1. Divide every raw tree weight by the acquired positive rational rho. This is a feasible packing, whose total W obeys

    W >= (lambda/2) [log(1+epsilon)/epsilon]
         [1-log m/log(D_f/delta)]
      >= (lambda/2)(15/16)(7/8)
       =105 lambda/256 > lambda/3.                          (9)

Here log(1+1/8)>=1/8-(1/8)^2/2 and delta=m^(-8) give the displayed constants. Logarithms appear only in the proof: the algorithm uses rational updates and the measured rational congestion. Its support has polynomial size; repeated trees may be merged or retained with their full cost.

For any fixed minimum cut, the weighted sum of its tree-edge crossing numbers is at most its capacity lambda. If every supported tree crossed it at least three times, that sum would be at least3W>lambda, a contradiction. Thus EVERY minimum cut crosses at most two edges of some acquired tree. The same computed support works simultaneously for all cuts; no union-bound sampling or minimum-cut count is required.

## 4. An acquired tensor bank and original reader

Apply Section2 to every tree in the support of Section3. This gives a polynomial-size bank of positive integral unimodular metrics on the SAME actual full quadratic value lattice. By (2) and (9), every original minimum has a unit tag in at least one bank member. No attained-cap values, minimum word, successful metric or first grade was supplied.

Ordinary unit listing in feature dimension P, followed by the full quadratic projective reader and original C-energy comparison, recovers the original minimum on the joint completeness event. All false units and the finite error allocation are charged. The ordinary quantum cost is P^(O(log P+log log(4P))) times a polynomial in original graph height and log(1/error); the bank size and all classical preprocessing are polynomial in that same input. In this class each metric's units are already explicitly known from V_T, so quantum listing is optional: enumerating the polynomial tree/cut portfolio and evaluating original energies is itself a deterministic polynomial algorithm. This is an exact positive tensor-metric acquisition result, not a new complexity claim for graph minimum cuts.

## 5. Verified perturbations retain an unknown original winner

Suppose now C_0 is an acquired INTEGER connected graph Dirichlet Gram. Put U=min_v sum_{e incident to v} w_e, including the grounded vertex. It is a positive integer, and lambda<=U. Let G be the original written rational positive Gram, and set epsilon_0=1/(4U+4). Check exactly

    (1-epsilon_0)C_0 <= G <= (1+epsilon_0)C_0.               (10)

These rational positive-semidefinite comparisons are polynomial-bit operations. Every nonzero word outside the C_0 first shell has q_(C_0)>=lambda+1. Its G-energy is at least (1-epsilon_0)(lambda+1), whereas any old minimum has G-energy at most (1+epsilon_0)lambda. The former is strictly larger because

    1-epsilon_0(2lambda+1)>0.

Therefore EVERY G-minimum lies in the original C_0 first shell. The tree bank acquired from C_0 already protects all those candidates, so minimizing the ORIGINAL G-energy after readout recovers the unknown perturbed winner. No numerical grade scan, first-shell evaluation oracle or assumption that all old minima tie in G is used.

There is a concrete source-only reference attempt, not just a supplied-reference theorem. In the submitted coordinates of G, choose c_ij=max(0,nearest_integer(-G_ij)) for i<j, put c_i0=nearest_integer(G_ii)-sum_{j!=i}c_ij, and fix a written deterministic nearest-integer tie rule. Reject negative root weights or disconnected positive support. Otherwise these weights define an acquired integer C_0; perform (10), and use the construction if it passes. It succeeds on every integer graph Dirichlet input and sufficiently small rational perturbations of one. A failure is only failure of this declared reference test; no general SVP conclusion follows. An independently acquired unimodular chart may be used with all its height and acquisition costs explicitly charged.

This includes perturbations with positive off-diagonal entries. If a reference graph has a missing edge between two nongrounded vertices i,j, let E=t(e_i e_j^t+e_j e_i^t), with positive rational t<min(1/4,epsilon_0/(4 tr(C_0^(-1)))). Then G=C_0+E has a positive off-diagonal entry, the rounding attempt returns C_0, and ||E||_op=t<epsilon_0 lambda_min(C_0), which proves (10). The winner among the reference minimum cuts is selected only by the final original-energy comparison.

## 6. Normalized scope: this is not a high-minimum advance

The graph family has normalized squared minimum at most2. Here is a proof from the same elementary packing argument. Replace epsilon by1/k and delta by m^(-k), k>=2. The same finite rational construction and analysis give a feasible packing with

    W >= (lambda/2)[k log(1+1/k)](1-1/k),

which approaches lambda/2 as k tends to infinity. This limiting argument is only for the bound; the acquired metric bank uses the fixed k=8 algorithm above.

For each unweighted tree T, its grounded Dirichlet Gram C_T has determinant1 because its difference matrix is unimodular. Feasible packing gives C>=sum_T tau_T C_T. Log-determinant concavity on positive matrices yields det(sum_T tau_T C_T)^(1/N)>=sum_T tau_T=W: apply concavity to the weighted average of the C_T, all of determinant1. For completeness its second directional derivative is -tr(C^(-1)E C^(-1)E)<=0, proving this concavity; determinant is also monotone in positive-semidefinite order. Taking the above limit proves det(C)^(1/N)>=lambda/2, and hence

    mu(C)/det(C)^(1/N)<=2.

For a verified perturbation (10), the normalized minimum is at most 2(1+epsilon_0)/(1-epsilon_0), in particular at most18/7 since U>=1. Thus the construction extends beyond weighted paths and includes some positive off-diagonal inputs, but does not reach the outstanding families of growing normalized minimum.

## 7. Prior work, proof scope and costs

The graph-cut/tree-packing strategy and cuts crossing at most two tree edges are classical: see [Karger, Minimum Cuts in Near-Linear Time](https://arxiv.org/pdf/cs/9812007), particularly the definition and overview in Section1.5. Multiplicative-update fractional packing is also classical; [Chekuri and Quanrud, Near-Linear Time Approximation Schemes for some Implicit Fractional Packing Problems](https://chekuri.cs.illinois.edu/papers/mwu-implicit-packing.pdf), introduction and Theorem1.1, discuss the capacitated spanning-tree setting and earlier work. Those opening passages were freshly read for attribution. Their faster algorithms, LP/separation theorems and numerical implementations are NOT imported here: Sections1–6 give the exact slower polynomial-bit construction and all constants used. No novelty is claimed for tree packing or minimum-cut algorithms.

The actual full-quadratic feature and reader conventions retain FULL review of [full-Veronese acquisition and reader](FULL_COORDINATE_VERONESE_VALUES_AND_PRIMITIVE_ORIGINAL_LINE_READOUT.md), historical private review SHA256 77171af525ec54b7242cbdef83cb2e8fd5991c5643768180d738170333c8eab7. Optional quantum unit listing retains [Fourier/bootstrap chapter](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), historical private review SHA256 0e56cf3349c6516e09f0b788bc43e1340a921b6526d345907d86e22ef7480502, and its complete reviewed predecessor chapters. This note does not expand those contracts. No mathematical program, test, build or numerical experiment was used.
