# Learning the inverse of a native filter on the physical graph

Let a written layered acyclic graph have one source and one terminal. Each path \(x\) is a complete physical record. On the tested grade let a rational filter \(F(x)\) equal one on the native records and lie in \([0,\epsilon]\) on the foreign records, with known \(0\le\epsilon<1\). Assume \(F\) has a written tensor train on this graph. Thus each edge has a rational matrix, and the ordered matrix product along the path, between the source and terminal vectors, gives its scalar value. A sum of polynomially many small-counter tests gives such a train by direct sum. More generally it suffices to price the constant-order products of the filter and candidate trains used below. Physical prefix pins restrict edges. Native prime filters of this kind are constructed in [Cyclic kernel tensor state](CYCLIC_KERNEL_TENSOR_STATE.md).

Put \(g=1-F\). Define a rational function on the paths by
\[
 U(x)=
 \begin{cases}
  1/g(x),&g(x)\ne0,\\
  0,&g(x)=0 .
 \end{cases}
\]
Even when the native grade is empty, this function is defined and is evaluable on any specified path. The algorithm below learns an exact train for \(U\) from its *actual* cut ranks. It needs neither a train for \(U\) as input nor a known occupied word. Once learned, \(1-gU\) is the exact native indicator. Exact prefix sums therefore give the native count, a witness whenever the count is positive, and the normalized uniform state when there is one path per physical word. For repeated paths these are path counts and a state on paths. Erasing a many-to-one path register to obtain a coherent state on physical words requires a separate completion or multiplicity procedure.

## An equivalence test that supplies a counterexample

For any proposed rational train \(C\), let \(A=1-gC\) and compute the unweighted sum
\[
                    D=\sum_x \big[(g(x)A(x))^2+(C(x)A(x))^2\big] .
\]
On a foreign path \(g\ne0\), so both defects vanish precisely when \(A=0\), or \(C=1/g\). On a native path \(g=0\) and \(A=1\), so both vanish precisely when \(C=0\). Consequently \(D=0\) proves \(C=U\) on the whole graph. If \(D>0\), sum the same expression on each next-edge prefix and follow one of positive sum until a counterexample path is reached. This finds a witness to failure without prior access to any path on which the two trains differ.

The test runs on one physical path variable. Pointwise sums and products of trains use direct sums and Kronecker products of edge matrices, respectively. The path sum is ordinary linear transfer. The expanded defect uses at most four filter factors and four candidate factors. These orders are independent of the number of paths and of the accuracy with which an inverse might otherwise have to be approximated.

## Learning by extending tables of prefixes and suffixes

Learning a rational weighted automaton from value queries and counterexamples is a classical construction. Here the squared defects above implement the counterexample query on the original guarded graph. This is essential when a native record is rare. [Bergadano and Varricchio, *Learning Behaviors of Automata from Multiplicity and Equivalence Queries*](https://epubs.siam.org/doi/abs/10.1137/S009753979326091X)

Remove vertices on no complete path. If the graph admits no path the count is zero. A depth-zero graph has one directly evaluable record. For each remaining vertex \(v\), the conceptual matrix \(H_v\) has rows indexed by all actual paths \(p\) from the source to \(v\), columns indexed by all paths \(s\) from \(v\) to the terminal, and entry \(U(ps)\). Write \(r_v=\operatorname{rank}_{\mathbb Q} H_v\). Any tensor train for \(U\) of width \(r\) at \(v\) gives \(r_v\le r\) by factoring the matrix at that cut. The following construction also realizes those rank bounds, with a possible extra source state. Its tables contain only selected actual prefixes and suffixes.

1. Keep prefix lists \(P_v\) and suffix tests \(S_v\). The source has the fixed representative \(\varnothing\); all other prefix lists start empty. Suffix lists start empty except for the terminal test \(\varnothing\). Entries for \(p\in P_v,\ s\in S_v\), and for candidate prefix extensions, are obtained by evaluating \(F\) on the concatenated path and applying the definition of \(U\).
2. In layer order, consider each incoming edge \(a:v\longrightarrow w\) and each \(p\in P_v\). At \(w\), keep the previous prefix representatives and append independent rows from these extensions \(pa\), using the tests \(S_w\). After this closure the rows of \(P_w\) are independent on \(S_w\) and span all available extension rows there. Express each extension row in that basis with coefficients \(\alpha_{p,a}\). Use these coefficients as the corresponding row of the edge matrix of \(C\). The source starts with coefficient one. At the terminal use the column of the actual values \(U(p)\) for the retained prefixes. An empty basis represents the zero vector and gives zero prediction along a path whose coefficient vector becomes empty. Recompute transitions after every closure.
3. Run the equivalence test. If it returns a counterexample \(x=a_1\cdots a_n\), let \(v_i\) be the vertex after \(i\) edges, \(s_i=a_{i+1}\cdots a_n\), and \(\lambda_i\) the row of candidate coefficients after these \(i\) transitions. Evaluate
   \[
                 h_i=\sum_{p\in P_{v_i}}\lambda_i(p)\,U(ps_i).
   \]
   Here \(h_0=U(x)\) and \(h_n=C(x)\), with the empty sum interpreted as zero. At some step \(i\ge1\) they change. By the edge update for \(\lambda\), there is a \(p\in P_{v_{i-1}}\) with
   \[
             U(pa_i s_i)\ne
             \sum_{p'\in P_{v_i}}\alpha_{p,a_i}(p')\, U(p's_i).
   \]
   Append \(s_i\) to \(S_{v_i}\). The displayed row relation was exact on every old test, so this is a new test. The row \(pa_i\) is now independent of the old representatives on the enlarged table. Add it and close forward again. The terminal's empty suffix was tested from the start, so a discrepancy never requires a new terminal suffix.

Each failed equivalence test increases at least one \(|P_v|\). The old independent rows stay independent when more tests are added. Every old representative remains an extension of a retained predecessor because no prefix representative is removed. Each non-source size is bounded by \(r_v\). These facts bound the failed equivalence tests by \(\sum_{v\ne\mathrm{source}} r_v\), even if all trains initially predict zero. Counterexample extraction, actual-label queries, and table closure all use the input graph. At any nonsource cut where the written width of \(F\) is \(w_v\), the exact indicator \(1-(1-F)U\) has cut rank at most \(1+(1+w_v)r_v\).

The work is polynomial in the graph and filter sizes, depth, \(\sum_v(1+r_v)\), and written rational bit lengths. For the bit bound, a common denominator for all entries of the written filter has polynomial bit length in its description. A path value uses at most the depth plus endpoint factors from this denominator; the log of the number of matrix-product summands is also polynomial. Thus both numerator and denominator of every queried \(U(ps)\) have a uniform polynomial bit bound \(H\), including reciprocal values. If \(r=\max_v(1+r_v)\), Cramer's rule on independent pivot rows and columns bounds the transition coefficient bit lengths by \(O(r^2 H+r\log(2r))\) after rowwise denominator clearing, also allowing one replacement column. They are recomputed from actual labels. The common denominator of a whole candidate has bit length polynomial in the number and sizes of its entries. A graph contraction multiplies only a fixed number of such entries per layer. Rational sums add at most the logarithm of the number of matrix-index paths to the numerator bound after common denominator clearing. These bounds apply to pinned counterexample contractions as well. In particular, quasipolynomial true ranks and quasipolynomial written costs suffice; a prescribed rank budget also permits a bounded search that reports a witnessed larger table rank.

## Charging an approximate inverse by its foreign error

The algorithm can use any rational train \(C\), including an intermediate learner candidate or an independently fitted approximation. Its \(A=1-gC\) equals one on *every* native path exactly. For a physical prefix \(\pi\) compute two additive masses
\[
     T_\pi=\sum_{x\succeq\pi}A(x)^2,\qquad
     R_\pi=\sum_{x\succeq\pi} g(x)A(x)^2 .
\]
If \(N_\pi\) is the native path count, then
\[
 T_\pi-\frac{R_\pi}{1-\epsilon}\ \le\ N_\pi\
       \le\ T_\pi-R_\pi .
\]
Indeed \(T_\pi-N_\pi\) is the foreign sum of \(A^2\), and \(g\in[1-\epsilon,1]\) there. This bound charges no error to native paths, whatever values \(C\) takes on them.

The interval width is \(W_\pi=\epsilon R_\pi/(1-\epsilon)\). These widths are nonnegative and additive across children. At each depth at most \(\lfloor W_{\varnothing}\rfloor\) prefixes can have width at least one. Expand such prefixes as needed; a smaller interval contains exactly one integer since it contains the actual count. At a terminal evaluate the original check directly. Equivalently, precompute the counts at all wide prefixes by exploring only their children and summing bottom-up. A prefix under a narrow ancestor is also narrow and can be evaluated directly when queried. With maximum outdegree \(b\), at most \(1+bn\lfloor W_{\varnothing}\rfloor\) prefix tests are needed in this precomputation. Conditional sampling or rank/unrank thereafter asks for at most \(bn\) additional prefix counts on a descent. When \(\epsilon=0\), every interval has width zero. These costs can remain small when \(C\) errs on exponentially many paths, provided the measured total width is affordable. A finite feature bank for \(C\) also permits exact rational least squares for \(R_{\varnothing}\), since \(g(1-gC)^2\) is quadratic in the coefficients and each Gram entry needs at most three factors of \(g\).

On a gate and physical graph invariant under signed cyclic rotations, an invariant filter can be obtained by averaging the original filter over the rotations. For an invariant \(g\), averaging \(C\) over the same group weakly decreases \(R_{\varnothing}\) by convexity. For a train written in physical coordinate order, a cyclic reordering has width at most the square of its largest bond width: each new cut crosses at most two old bonds when the train is closed by its rank-one endpoints. Wrapped digit signs are local substitutions. The finite group average and its squared residual can therefore still be contracted on one path variable with polynomial overhead. A train on a deterministic physical graph can be extended by zero to the ambient digit product by including the vertex in its state. For a gate that breaks the symmetry the monotonicity comparison requires restoring or separately charging the missing rotated records.

At the first occupied native grade exact counts prepare a state supported on all minima in that graph. Completeness of the original grade and the cost of any shell or window menu are separate requirements. The argument supplies two input-checkable ways to finish a grade via the discovered inverse ranks or the measured total width. It provides no bound forcing one of these costs to be small for every native input. Related moment-based physical prefix counts are given in [Foreign Gram restoration](FOREIGN_GRAM_RESTORATION.md).
