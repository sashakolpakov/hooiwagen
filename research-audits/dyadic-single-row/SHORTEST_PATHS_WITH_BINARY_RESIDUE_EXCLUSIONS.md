# Shortest paths avoiding affine residue classes of arbitrary binary size

Alexander Kolpakov

Let an explicitly given directed acyclic graph have a source and a sink. A path has additive rational cost and an additive label in a finite abelian group \(G\) given in Smith coordinates. Require the label to avoid \(h\) supplied cosets \(c_i+H_i\). An arc can be a single labeled edge or permit every point of a supplied affine lattice of ordinary rank at most \(a\). In the latter case its label is affine in the point, its cost is a positive definite rational quadratic plus an affine term and a constant, and every point has the same graph endpoints. The costs and labels of different arcs combine by addition.

For fixed \(a\), one can find a cheapest permitted path with its actual local words, or report infeasibility, in bounded-error time

\[
                 2^{O_a(h+1)}\operatorname{poly}(\beta,\log(1/\delta)),
                                                               \tag{1}
\]

with error at most \(\delta\), where \(\beta\) is the total written input length. Integer normal forms compute the quotient maps \(G\to G/H_i\). There is also a deterministic polynomial-bit algorithm for fixed \(a,h\). Neither algorithm scans up to the numerical order of \(G\). A previously priced graph-lattice procedure uses separation by a polynomial on its cut variables. Here the finite path graph can be an arbitrary DAG, and the bit cost of a character test is independent of its numerical conductor except through its written length. [Graph-lattice exclusion](GRAPH_CVP_WITH_SYNDROMES.md)

## A basis of actual paths at each vertex

First choose a character \(\chi_i\) of each quotient, pull it back to \(G\), and set \(\alpha_i=\chi_i(c_i)\). A path of label \(g\) passes these particular tests exactly when

\[
                   \prod_{i=1}^h(\chi_i(g)-\alpha_i)\ne0 .
\]

Put \(M=2^h\). This product is a fixed linear functional on the vector
\(\Phi(g)=(\prod_{i\in S}\chi_i(g))_{S\subseteq[h]}\in\mathbb C^M\). Translating a label by an edge label multiplies each coordinate by a fixed nonzero scalar. Identical characters among the coordinates cause no problem.

For finite arc alphabets, process vertices in topological order. Extend each retained path at the tail by each arc choice. At the head, order those extensions by cost and keep an extension precisely when its vector increases the linear span. Keep an actual predecessor and the last arc choice with each retained vector. Start with the empty path at the source. At every real cutoff \(B\), the retained vectors of cost at most \(B\) span the vectors of **all** paths to that vertex of cost at most \(B\). Indeed the assertion for a predecessor at cutoff \(B-w\), followed by diagonal translation, covers all extensions of a given arc choice of cost \(w\). Taking the union over choices and then the cheapest basis preserves the assertion at every cutoff, including ties. At the sink, the cheapest retained path with nonzero functional attains the least passing cost. At most \(M\) paths are retained per vertex.

## Affine arc alphabets

Fix a globally optimal permitted path and its local integer word on an arc. For each coset, choose a character nontrivial on the difference between this path's label and \(c_i\) in \(G/H_i\). Such a character exists for each nonzero difference. These characters are used to prove the following deterministic bound on every optimum.

Complete the square on the affine span of the arc and LLL-reduce its direction basis \(b_1,\ldots,b_s\), \(s\le a\), in the arc metric. Write \(g_j=\|b_j^*\|>0\) for the Gram–Schmidt lengths. Given the later coefficients \(t_{j+1},\ldots,t_s\), project the remaining real target into \(\operatorname{span}(b_1,\ldots,b_j)\), obtaining \(z_j\). Its orthogonal residual is independent of the first \(j\) coefficients. Let \(c_j=\langle z_j,b_j^*\rangle/g_j^2\).

After fixing all other arcs and these later coefficients, the product test is a sum of at most \(M\) multiplicative characters of \(\mathbb Z^j\), with complex coefficients. In each one-dimensional variable there are at most \(M\) distinct nonzero frequencies. A sum vanishing at \(M\) consecutive integers vanishes at every integer, by the Vandermonde matrix on its distinct frequencies. Applying this fact one coordinate at a time shows that vanishing on any translated \(M\)-by-\(\cdots\)-by-\(M\) integer grid implies vanishing throughout \(\mathbb Z^j\). The fixed optimum passes, so every such grid contains a permitted choice.

Center a grid by flooring the ordinary \(b_1,\ldots,b_j\) coordinates of \(z_j\) and adding \(0,\ldots,M-1\) in each coordinate. Its farthest point is at distance at most \(jM\max_{i\le j}\|b_i\|\). The optimal prefix costs no more than the permitted grid point, since the other costs and the orthogonal residual are fixed. With LLL parameter \(3/4\), size reduction and \(g_i\le2^{(j-i)/2}g_j\) give \(\max_{i\le j}\|b_i\|\le C_a g_j\) for an absolute constant at fixed \(a\). Its component along \(b_j^*\) therefore gives

\[
                     |t_j-c_j|\ \le\ a C_a M .                   \tag{2}
\]

Enumerate these short intervals in descending \(j\), using the actual later coefficients at each node. This visits at most \((2aC_aM+3)^a\) leaves per arc. Rank zero supplies its single public choice. The construction is independent of the proof characters, and includes the local word of every genuine optimum. It also applies to a cheapest path for any particular fixed character tuple. Gram–Schmidt centers are rational and (2) can use a larger integer constant. Rational LLL, projections, coefficient lifts, path comparisons, labels and predecessor records all have polynomial bit sizes in the original data and \(h\) at fixed \(a\).

## Rank tests and verified outputs

Take \(N\) to be a common multiple of the orders of the chosen characters, for example the exponent of \(G\) obtained from its Smith factors. Keep each feature coordinate as a binary exponent of \(\zeta_N\), computed from its path's actual group label. To test independence of \(l\le M\) columns of an \(M\)-by-\(l\) matrix \(U\), test whether \(\det(U^*U)\ne0\). Each entry of \(U^*U\) is a sum of \(M\) monomials with binary exponents reduced modulo \(N\). A polynomial-size division-free circuit of syntactic degree at most \(l\) in these powered leaves computes \(l!\det(U^*U)\). For example, write \(A=U^*U,\ D_0=1\) and use Newton's identities

\[
     D_k=\sum_{j=1}^k(-1)^{j-1}\frac{(k-1)!}{(k-j)!}\,
                            D_{k-j}\operatorname{tr}(A^j).
\]

The integer weights have \(O(l\log(2+l))\) bits. The powered leaves have syntactic degree one in the bounded cyclotomic identity test. Its degree bound \(l\) is supplied in unary. Theorem 2 of Balaji, Perifel, Shirmohammadi and Worrell gives unconditional randomized polynomial bit time in \(M\) and the written data for every such test. The theorem permits two-sided error. Amplify at each adaptive invocation, using a union bound over the number of arc extensions, vertices and trials. [Bounded-CIT, Theorem 2](https://arxiv.org/pdf/2007.13179#page=3)

If a forbidden quotient is trivial its coset is all of \(G\), so infeasibility is immediate. For a cyclic quotient use its faithful character. For arbitrary quotients choose independent uniform characters via their Smith coordinates. For a fixed nonzero element of order \(d\), a uniform character is nontrivial there with probability \(1-1/d\ge1/2\). Hence a specified optimal permitted path survives one tuple with probability at least \(2^{-h}\). Use \(O(2^h\log(2/\delta))\) independent tuples and take the cheapest verified result. Check its label, all forbidden cosets and its physical cost on the actual backtracked path. Thus every returned path is genuinely feasible. Missing a solution or returning a suboptimal feasible path has probability at most \(\delta\) after amplification. The calculations use binary exponents and the supplied Smith presentations throughout.

For deterministic fixed-\(h\) search, enumerate one faithful cyclic Smith-coordinate character per forbidden quotient. For some tuple every named permissible path passes. To decide independence exactly, expand the minors of \(U\) on the possible \(l\)-row subsets. Each determinant has at most \(l!\) signed root terms, and the number of subsets times \(l!\) is at most \(M!\). The deterministic sparse cyclotomic identity test has polynomial bit cost in this expanded size. Together with normal forms and the local enumeration this is polynomial in \(\beta\) at fixed \(a,h\). [Sparse-CIT, Theorem 3](https://arxiv.org/pdf/2007.13179#page=3)

For a word-level example take two successive rank-one arcs with \(x,y\in\mathbb Z\), costs \(x^2,y^2\) and label \(x+y\) modulo \(2^k\), \(k\ge2\). Forbid the label zero and the odd coset. All grade-zero and grade-one paths fail. The grade-two optimum is attained by \((1,1)\) and \((-1,-1)\), while both mixed-sign pairs fail. The alphabet and basis sizes in this calculation stay bounded as \(k\) grows.

## Learning a cover of incorrect dyadic readings

For a required equality in \(G=(\mathbb Z/2^k)^d\), translate its right side to zero. Use predicates excluding the affine cosets

\[
                E_{ij}=\{z:z_i=2^j\bmod 2^{j+1}\},
               \qquad 1\le i\le d,\quad 0\le j<k .
\]

All equality paths survive every such exclusion. At a search node, solve the path problem with its current exclusions. Through a supplied cap, an empty relaxed search proves emptiness of the equality search. A zero-labeled path returned at the relaxed optimum is also an exact equality optimum. For a nonzero label \(z\), branch on the at most \(d\) predicates containing it, one for each nonzero coordinate with \(j=v_2(z_i)\). The actual valuations take polynomial bit time to compute.

If \(h_*\) of the predicates cover all incorrect path labels through the cap, some branch terminates by depth \(h_*\). Whenever the current exclusions form a subset of that cover, the returned incorrect label must be removed by an unused member of the cover. The same argument works for exact minimization if the cover contains every incorrect path of cost **at most** the true optimum, including ties. One branch reaching the relaxed lower bound at a genuine equality supplies the global optimum. Infeasible uncapped instances can always use the cover of all \(dk\) coordinate valuations.

Run depth limits \(H=0,1,\ldots,dk\), with fresh randomness and the faithful characters of the individual predicates. Choose \(A=(2+d)^{O_a(1)}\) large enough that the cost of a complete depth-\(H\) trial, including the following amplification, is at most \(A^{H+1}\operatorname{poly}(\beta,\log(1/\delta))\). Allocate total error at most \(\min(\delta 2^{-H-2},1/(4A))\) to the trial, divided over its explicit bound on the number of rank tests. Correct tests terminate the search at every \(H\ge h_*\). Conditional on any earlier continuation, progressing past such a trial therefore has probability at most \(1/(4A)\). The geometric tail gives expected cost \((2+d)^{O_a(h_*+1)}\operatorname{poly}(\beta,\log(1/\delta))\), including all failed depths. A supplied limit \(H\) gives the stated deterministic run-length bound for a bounded-error search that can additionally report budget exhaustion. The deterministic fixed-parameter variant inherits the sparse-CIT cost above. Physical feasibility of a reported equality is directly verified, while optimality and absence under the randomized implementation inherit its stated error probability.

The parameter measures the incorrect labels at the relevant physical cost. It can be much smaller than the written number of residue bits. An application to the homogeneous marked minimum must also supply the cost-preserving path representation and control this cover or otherwise enforce the equality. [Earlier conflict-driven searches on glue partitions](CONFLICT_DRIVEN_GLUE_PARTITIONS.md)
