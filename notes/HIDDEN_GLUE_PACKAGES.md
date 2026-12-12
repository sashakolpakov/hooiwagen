# Finding coordinate groups for an exact ground-state preparation

Consider an affine lattice in integer coordinates with a separable positive definite rational quadratic energy. Write its membership condition as

$$
             \sum_{i\in E} a_i x_i=\gamma\quad\text{in }A,
             \qquad |E|=D,
$$

where the finite abelian group and its columns are given in a Smith presentation. A forbidden original point can be excluded. This covers a rational positive definite Gram matrix in a specified rational orthogonal frame. For example, rational LDL decomposition and clearing denominators coordinatewise maps the lattice injectively into integer coordinates with diagonal energy. Integer normal forms supply the image congruences and affine offset. The width below depends on the frame.

Suppose there exists a partition into sets of at most \(b\) coordinates and a binary tree on those sets. At every edge of this tree the common residue group of the two sides has size at most \(2^k\). The groups of cuts *inside* one set may be arbitrarily large. From the input alone one can find a tree with at most \(3b\) coordinates assigned at each node and at most \(2^{O(k+b)}\) compatible residues on each edge. The exact minimum, its multiplicity and the uniform state on the minimizing words cost \(2^{O((k+b+1)^2)}\operatorname{poly}(S)\) for input bit length \(S\), given the prime factors of the group order. Quantum factoring supplies those factors with polynomial overhead and a checkable factorization. State synthesis adds polynomial dependence on the requested precision in bits.

## The connectivity oracle

Write \(H_S=\langle a_i:i\in S\rangle\) and \(W_S=H_S\cap H_{E\setminus S}\). Test \(\gamma\in H_E\) first. Compatible partial sums on \(S\) form the coset

$$
                U_S=H_S\cap(\gamma-H_{E\setminus S})
$$

of \(W_S\). Normal form gives an origin, generators and a bijective enumeration at polynomial cost per key. For primes \(\ell\mid |A|\), set

$$
          f(S)=\sum_\ell\lceil\log_2\ell\rceil\,v_\ell(|W_S|).
$$

This integer lies between \(\log_2|W_S|\) and \(2\log_2|W_S|\). The subgroup product formula and \(H_{S\cap T}\subseteq H_S\cap H_T\) give submodularity of \(r_\ell(S)=v_\ell(|H_S|)\). Each summand before weighting is \(r_\ell(S)+r_\ell(E\setminus S)-r_\ell(E)\). Thus \(f\) is symmetric submodular and vanishes on \(\varnothing,E\).

## Finding the hidden groups

Choose \(c=\max(1,\lceil2k/b\rceil)\) and \(w=cb\). When the promised bound is on \(f\) itself, use \(c=\max(1,\lceil k/b\rceil)\). Query

$$
                   g(S)=\min_{T\subseteq E}\{f(T)+c|S\triangle T|\}.
$$

The objective on two copies of \(E\) is submodular. The second term is the cut cost of the matching joining corresponding coordinates. Minimizing over \(T\) preserves submodularity, by applying the inequality to two minimizing pairs. Complementing both sets preserves the objective, so \(g\) is a symmetric integer connectivity function. A value query takes polynomial time by submodular minimization. [Iwata, Fleischer and Fujishige](https://arxiv.org/abs/math/0004089)

Refine every leaf of the unknown tree into individual coordinate leaves. On old cuts take \(T=S\). At each new cut take the side contained in the old leaf and use \(T=\varnothing\). Hence \(g\) has branch-width at most \(w\). Find a tree of width at most \(w\), or certify larger width, in \(2^{O(w^2)}D^6\log(2D)\) oracle-time units. The cases of at most two leaves can be treated directly. [Korhonen and Oum](https://arxiv.org/abs/2601.04756)

Write \(T_-(S),T_+(S)\) for the smallest and largest minimizers. They exist since the minimizers are closed under union and intersection. Minimizing \((D+1)(f(T)+c|S\triangle T|)+|T|\) gives \(T_-(S)\). If \(S\subseteq S'\), the two-copy submodular inequality makes \(T_-(S)\cap T_-(S')\) an optimizer at \(S\), and their union an optimizer at \(S'\). Minimality gives \(T_-(S)\subseteq T_-(S')\). Also \(T_-(E\setminus S)=E\setminus T_+(S)\). Thus disjoint sets of leaves have disjoint smallest minimizers.

Root the tree by subdividing an edge. Replace each node's leaf set \(S_v\) by \(T_v=T_-(S_v)\). The root has \(T_v=E\). Every node satisfies \(f(T_v)\le w\) and \(|T_v\triangle S_v|\le b\). Assign \(P_v=T_v\setminus(T_l\cup T_r)\) to an internal node and \(P_v=T_v\) to a leaf. These sets partition the physical coordinates. A newly assigned coordinate outside \(S_v\) occurs in \(T_v\triangle S_v\). Every other newly assigned coordinate at an internal node occurs in \(S_l\setminus T_l\) or \(S_r\setminus T_r\). Therefore \(|P_v|\le3b\). At leaves \(|P_v|\le b+1\). The actual edge state is \(U_{T_v}\), of size at most \(2^w\). The displaced coordinates are priced at one node apiece.

## Physical energy and amplitudes

For each parent key \(u\) and child keys \(u_l,u_r\), the assigned coordinates obey

$$
               \sum_{i\in P_v}a_i x_i=u-u_l-u_r.
$$

At a leaf omit the child terms. Use normal form to find the affine integer preimage and minimize the original sum of local quadratic costs there. To exclude a point \(\xi\) with an integer representative, carry a flag recording whether any coordinate differs from \(\xi\). For a local true flag split into the at most \(2|P_v|\) disjoint cases given by the first differing coordinate and its sign. A false flag has one candidate.

Each case is a convex polyhedron in lattice coordinates with a positive definite quadratic objective. Test linear integer feasibility first. A feasible solution of polynomial bit length bounds the search, and clearing denominators permits exact energy bisection. At most \(2^h\) minimizers occur in any such convex case of lattice rank \(h\). Two distinct minimizers equal modulo twice the direction lattice would have a cheaper feasible midpoint. Coordinate bisection at the optimal energy therefore lists all ties in \(2^{O(h^2)}\operatorname{poly}(S)\) bit operations using fixed-dimensional convex integer feasibility. Coordinate bounds from a quadratic sublevel have polynomial bit length. [Fixed-dimensional quasiconvex integer minimization](https://doi.org/10.1016/j.disopt.2012.11.003)

Add the child and local energies. For each parent state retain its minimizing transitions, summing products of the three multiplicities over ties. Each physical word has exactly one parse because it determines all its partial residues, flags and local coordinates. The \(O(D\,2^{3w})\) key triples include every unsuccessful local solve. Counts have polynomial bit length. At the root the key is \(\gamma\). Split a uniform index below the root multiplicity into transition, local and child indices according to the stored counts. The inverse ranking map clears the index and intermediate registers. The resulting state is uniform on the physical minimizers. The same tables support classical unranking.

For unknown \(b,k\), test all bounds up to the stated resource cutoff. Any tree returned for \(g\) is a sufficient certificate in its own right. For the stronger task of preparing an entire energy sublevel, cumulative-count rounding supplies a separate normalization guarantee. [Cumulative energy counts](GLUED_ENERGY_QUANTILES.md)

The same discovered groups work at a physical cap. Translate each coordinate cost to have nonnegative minimum over the reals, adjusting the global threshold by the known constant. For each triple of keys treat its local affine coset as a full lattice in an ellipsoid. The fixed-dimensional construction in the linked note returns nested outer boxes indexed on the same lattice basis, with rounded CDF inflated by \(1+O(1/D)\). A local nonzero flag removes one specified point. If the true count including that point is one, inflation less than two implies exactness. If the count is at least two, removing the point at most doubles the relative error. Equivalently, delete that point from each outer query before constructing the geometric cardinality ladder. The opposite flag is a singleton. Apply the ordinary cumulative-count merge to the two children and the local table, then sum over compatible keys and flags. This consumes only \(O(D)\) inflation factors on any complete parse, including the local tables. Choose their common error small enough that the product is less than two. Uniform unranking and one test of the original energy then give every nonempty physical sublevel with acceptance greater than one half. Total cost is quasipolynomial in the input length for polylogarithmic \(b,k\). The ground-shell construction above has the stronger explicit dependence on coefficient bit lengths and prepares solely minimizing words.

## Replay

An eight-coordinate synthetic lattice uses four large primes and three coupled binary equations. The best ordinary coordinate tree needs an interface of order \(2(2^{127}-1)\). The discovered partition has four pairs and at most two actual keys per edge. With Euclidean energy it recovers all 24 shortest words at 8 using 111 local sphere points. With unequal diagonal weights it recovers both shortest words at 12 using 123 local sphere points. Independent sphere scans checked 21,697 and 24,597 ambient points respectively. The finite replay computes the logarithmic version of the objective by exact products of integers, using 65,536 comparisons and 3,025 unordered splits per subset tree search. The general acquisition proof uses the integer oracle and the fixed-parameter branch-decomposition algorithm. [Executable replay](../code/experiments/hidden_glue_packages.py)

## The remaining native case

In the coefficient frame of a single large split prime, every column acts nontrivially on the same \(\mathbb F_p\). With just that prime constraint every nonempty proper cut has \(W_S=\mathbb F_p\). A hidden partition with \(2^k<p\) would therefore have to contain all \(D\) coordinates in one set. More directly, a tree with \(f(T_v)<\log_2p\) at every edge has each \(T_v\) empty or all of \(E\), so some assigned set is all of \(E\). Coverage still requires an affordable choice of frame or a different contraction across this prime. The two-lattice first-residue isolation result applies to these inputs. [Tower isolation](DYADIC_TERNARY_SINGLETONS.md)
