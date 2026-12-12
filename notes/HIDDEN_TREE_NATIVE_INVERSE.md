# Choosing the tensor tree by exact counterexamples

Let \(X=\prod_{i=1}^n\mathcal D_i\) be the physical digit box. Put the tested energy and other guards in the filter. Its rational value \(K(x)\) equals one on true words and lies in \([0,\epsilon]\), \(\epsilon<1\), elsewhere, including excluded strings. An exact counterexample procedure on a chosen tree is needed below. On the native coefficient shell an additive energy guard, saturating at its cap, and each small-prime residue counter admit a bottom-up tensor on any coordinate split. Their separate resource costs are polynomial in the numerical energy cap and the individual small moduli. A direct sum over tests implements \(K\). For a coupled metric or a restricted physical graph, a tree implementation of the actual guard must also be priced. [Native filter construction](CYCLIC_KERNEL_TENSOR_STATE.md)

On fully specified strings compute the label
\[
 U(x)=\begin{cases}(1-K(x))^{-1}&K(x)\ne1,\\0&K(x)=1.\end{cases}
\]
For a set of sites \(S\), let \(r(S)\) be the rational rank of the matrix with entries \(U(z,c)\), where rows give all strings on \(S\) and columns all strings on its complement. This rank depends on the set and the filter alone. The algorithm needs no access to sums of the unknown labels.

**Selection theorem.** Let \(\mathcal S\) be an input-enumerable family of coordinate sets with a list of permissible disjoint binary splits \(S=L\sqcup R\), with singleton leaves and root \([n]\). Assume the filter has an affordable constructive representation on each selected tree. Given a rank cap \(r\ge1\), there is an algorithm polynomial in \(r\), the size of the split list, the alphabet and the tree representation costs and bit lengths, with either of the following outputs.

* An exact tensor for the native indicator on a selected tree. It gives the exact count and uniform native state, including the exact empty answer.
* A list of actual nonsingular \((r+1)\)-row minors, one per rejected set, together with a bottom-up proof that every permissible tree contains a rejected set.

In particular, a single unknown permissible tree with \(r(S)\le r\) at every node suffices for the first output. The algorithm charges every failed tree it tries. It need never enumerate all the trees.

## Learning on a fixed binary tree

Write \(g=1-K\). For any candidate tree tensor \(C\), form \(A=1-gC\). The exact test
\[
                   \sum_{x\in X}\big[(gA)^2+(CA)^2\big]=0
\]
holds exactly when \(C=U\). On a foreign word \(g\ne0\) forces \(A=0\); on a true word \(A=1\) forces \(C=0\). Each sum contracts a constant number of copies of the known tree tensors with **identical physical digits**. A positive sum can be restricted successively to digit values until an actual counterexample is found. The corresponding membership query just evaluates \(K\) on that word. This instantiates the value and equivalence queries used in learning weighted tree automata. [Marušić and Worrell, exact learning with counterexamples](https://jmlr.csail.mit.edu/papers/v16/marusic15a.html) · [Physical inverse and path learner](LEARNED_NATIVE_INVERSE_TENSOR.md)

Maintain at each node a list of actual representative subwords and a list of actual outside contexts. Start with empty lists and put the empty context at the root. Work upwards. At a leaf, the available subwords are all its digits. At an internal node, they are the Cartesian product of the two child representative lists. Keep any previous representatives and extend them to a basis of the rows of the available words on the current context list. For each available row express its restriction as a linear combination of the basis rows. At an internal node those coefficients form the bilinear map from the two child coefficient vectors to the parent vector. At a leaf they specify the vector for each digit. At the root multiply by the column of actual \(U\) values on its representatives. An empty basis has zero output. After each new context and representative, reclose the tables in bottom-up order. Old representatives stay independent and remain available because all child representatives persist.

Here is how a counterexample adds a row, including when both halves of the word are still unknown to the model. Write \(\lambda_v(x_v)\) for the coefficient vector returned by the current tensor on the subtree. At the root the actual value differs from \(\sum_t\lambda_v(t)U(t,c)\) with \(c\) the empty context; in this sum \(\lambda_v(t)\) denotes the coefficient indexed by representative \(t\), on the current input. Maintain this discrepancy at an actual context \(c\). For children \(L,R\), compare the four quantities
\[
\begin{split}
 &U(x_L,x_R,c),\\
 &\sum_p\lambda_L(p)U(p,x_R,c),\\
 &\sum_{p,q}\lambda_L(p)\lambda_R(q)U(p,q,c),\\
 &\sum_{p,q,t}\lambda_L(p)\lambda_R(q)\alpha_{pq}(t)U(t,c).
\end{split}
\]
Here \(p,q,t\) run over the respective representatives and \(\alpha_{pq}\) is the fitted transition for the child pair. A discrepancy in the first comparison descends left in context \((x_R,c)\). A discrepancy in the second gives a particular \(p\) and descends right in context \((p,c)\). A discrepancy in the last gives an actual pair \(p,q\) whose row relation fails on \(c\). Append \(c\) to the context list and that pair to the representatives. The relation was exact on the old contexts, so the augmented table has gained a full rank. At a leaf the failing row is its actual digit. This descent uses only polynomially many membership queries and never forms a sum over representatives at a large exterior frontier.

Each failed equivalence check increases a witnessed table rank. Stop if a rank would exceed \(r\), extracting independent columns for the nonsingular minor. Otherwise at most \(O(nr)\) such increases can occur before the equivalence test succeeds. Throughout, tabulated entries are true rational labels of polynomial bit length in the original filter evaluation. Coordinates come from table minors, so at rank \(r+1\) their bit lengths are polynomial in \(r\) and the label lengths. Candidate evaluation and constant-order tree contractions then have polynomial bit cost by common denominator clearing per core. The ranks here are rational table ranks; multiplicities of repeated rows are allowed.

An unknown completion on the native records also suffices. Suppose a tensor \(V\) agrees with \(1/g\) on every foreign string except at most \(k\), with arbitrary values on all native strings. Then \(U=gV^2\) except on those \(k\) strings. Each point correction adds at most one to each matrix rank, so \(r(S)\le r_g(S)r_V(S)^2+k\). This conclusion requires no native value, no completion and no exception locations from the user. The canonical learner prices the tree under this bound.

## Paying for every tree tried

Initially all sets are available. With any current forbidden set list, mark a singleton viable exactly when allowed. Mark a larger allowed set viable if some listed split has two viable children. This either produces an entire tree or certifies there is none. Run the fixed-tree learner on that tree. On a rank overflow at \(S\), the minor witnesses \(r(S)>r\) for *all* trees using \(S\). Forbid \(S\) permanently. There are at most \(|\mathcal S|\) such failures and one successful run. The learned \(C=U\) gives the true indicator \(1-gC\). Digit pins in this final tensor yield the counts used in reversible rank/unrank. An unsuccessful run excludes exactly the bounded-rank tree hypothesis, and gives no assertion of an empty shell.

For \(n=2^h\) label the coefficient sites by \(\mathbb F_2^h\). Use every affine flat and every division of that flat into the two cosets of a codimension-one subspace of its direction space. There are at most \(2^{O(h^2)}\) flats, by choosing an origin and a list of at most \(h\) spanning vectors. Each flat has fewer than \(2^h\) such splits, and ordinary elimination deduplicates their descriptions. Different branches may choose their splits independently. The interval tree for the usual bit order and the even/odd conductor tree are among the choices. At polynomial native cap and quasipolynomial \(r\) the theorem therefore gives quasipolynomial **total** tree selection, failure handling, exact counting and state preparation whenever any tree in this family has the required ranks. A menu of different filters or guards can be included by paying for each. The outstanding arithmetic step is to guarantee a successful tree or to use a genuine preserving cut when every allowed tree has a witnessed high-rank block. [Complementary residual-based procedure](PHYSICAL_TENSOR_ERROR_WINDOWS.md)
