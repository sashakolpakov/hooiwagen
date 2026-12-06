# Renewing a native kernel with bounded integer readings

Let \(W\subseteq\mathbb Q^n\) be a rational subspace and \(\Lambda=W\cap\mathbb Z^n\) its full integral lattice. Use the original coefficient energy \(q(x)=\sum_i x_i^2\) and a positive integer cap \(B\). Let \(d=\dim W\), choose an integral basis matrix \(V\in\mathbb Z^{n\times d}\) with columns generating \(\Lambda\), and put
\[
 H(W)=\sum_{\substack{I\subseteq[n]\\|I|=d}}|\det V_I|.
\]
Here \(V_I\) consists of the rows in \(I\). These determinants are the primitive Plücker coordinates, up to one common sign. Set \(H(\{0\})=1\).

There is an input-only alternative at each nonzero slice. If \(H(W)\ge B+2\), one can construct at most \(\binom{B+2}{2}\) proper rational subspaces of \(W\) whose union contains every \(x\in\Lambda\) through the cap. The procedure takes polynomial time in \(B,n\) and the written bit length. If \(H(W)\le B+1\), an exact coordinate dynamic program prices the saturated lattice in quasipolynomial time for polynomial \(B\). The procedure discovers which case applies without summing exponentially many minors.

For the native prime problem, enter the procedure on a slice with \(\Lambda\subseteq P=(p,X-\omega)\). Then every later integral point is already native. The rounded-character construction gives an initial covering menu with this property. There is also a simple first cut when \(p\ge B+2\). Take \(B+2\) distinct scales \(s\in\mathbb F_p\) and rows \(a_s=(\operatorname{center}_p(s\omega^i))_{i<n}\). At a native \(x\), the \(a_s\cdot x/p\) are integers in \([-B/2,B/2]\), since \(\|x\|_1\le q(x)\le B\). Two agree. Each resulting equality is proper, and reducing it modulo \(p\) makes every integral point of its kernel native. For \(p<B+2\) a direct residue-and-energy table has polynomial size in the numerical cap. On a slice still carrying additional congruences one must price those congruences as well. [Single-character kernel cover](SINGLE_CHARACTER_KERNEL_COVER.md)

## The available integer readings

Write \(C=[-1/2,1/2]^n\) and \(Z=V^\mathsf TC\). For \(y\in Z\cap\mathbb Z^d\) choose \(w\in C\) with \(V^\mathsf T w=y\). On \(x=Vz\), \(z\in\mathbb Z^d\), the reading is
\[
                   w^\mathsf T x=y^\mathsf T z\in\mathbb Z,
                   \qquad |w^\mathsf T x|\le B/2 .
\]
Distinct \(y\)'s are distinct functionals on \(W\). In Euclidean dual coordinates the available points are \(\Lambda^*\cap\operatorname{proj}_W C\). They can equally be viewed as centered normal rows. Saturation gives \(V^\mathsf T\mathbb Z^n=\mathbb Z^d\), by Smith form. Accordingly \(w=z_0+v\) for an integral \(z_0\) and a normal \(v\in W^\perp\). All admissible choices at a rounding tie are allowed. The construction below produces the integer \(y\) directly.

With \(B+2\) such readings and at most \(B+1\) possible integers, some equality holds for each capped word. For each pair \(y,y'\) form the child
\[
                  W'=\{Vz:z\in\mathbb Q^d,\ (y-y')^\mathsf Tz=0\}.
\]
Its dimension is exactly \(d-1\). Its integral lattice is \(V\ker_{\mathbb Z}((y-y')^\mathsf T)\), since the parent was saturated. The agreeing pair may depend on the word.

## Getting the probes without listing the zonotope

Write \(v_i\) for row \(i\) of \(V\), interpreted as a column of \(V^\mathsf T\). For each independent \(d\)-subset \(I\) one gets a translated parallelotope \(Z_I\) in \(Z\), with pairwise disjoint interiors. The translations can be computed from a single generic objective \(c\in\mathbb Z^n\). Minimize \(c^\mathsf T w\) on a fiber of \(V^\mathsf T w\) in \(C\). For the basis \(I\), solve \(v_i^\mathsf T u_I=c_i\) there. For each \(j\notin I\) set \(w_j=-1/2\) if \(c_j-v_j^\mathsf T u_I>0\), and \(w_j=1/2\) if it is negative. Let \(w_I\) range over its cube. Its image is \(Z_I\).

At an interior point of \(Z_I\) this preimage is the unique optimum. Indeed any other optimum has the same fixed coordinates by the strict reduced costs, and the remaining basis coordinates are determined by the fiber. Its strictly interior coordinates are exactly those of \(I\). This proves disjointness of interiors. The usual volume formula also follows. Outside the images of faces of dimension less than \(d\), an optimal vertex has exactly \(d\) independent free coordinates, so the parallelotopes cover up to their boundaries and the volume of \(Z\) in the \(\mathbb Z^d\) normalization is \(H(W)\).

For counting integer points at shared boundaries, fix a direction \(u\in\mathbb Z^d\) nonparallel to every tile facet. Assign an integer point to the tile whose interior contains \(y+\epsilon u\) for all sufficiently small positive \(\epsilon\). For tile \(I\), enumerate representatives of \(\mathbb Z^d/V_I^\mathsf T\mathbb Z^d\) by Hermite normal form with mixed-radix counters. For each representative shift it by \(V_I^\mathsf T\mathbb Z^d\) to put its perturbed coordinates in the open tile. In basis coordinates this just centers each entry, breaking boundary ties by the sign of \((V_I^{-\mathsf T}u)_i\). The unperturbed \(y\) lies in the closed tile. Thus each tile supplies exactly \(|\det V_I|\) assigned integer points, distinct also across tiles. This proves \(|Z\cap\mathbb Z^d|\ge H(W)\), including translated half-integral tile boundaries.

Both generic choices have polynomial bit length. For example use successive powers of a positive integer for the coordinates of \(c\) and of \(u\). Each test for a zero reduced cost or a parallel facet is a nonzero univariate integer polynomial after clearing the basis determinant. The coefficient of \(c_j\) in the reduced-cost test is a nonzero determinant; a row of the inverse basis in the facet test is nonzero. A base larger than twice the sum of the Hadamard bounds on the coefficients precludes cancellation of the leading term. No numerical perturbation is required.

Start at any independent coordinate basis from row reduction. Visit bases by single-element exchange using a queue and a visited set. Basis exchange makes this graph connected. Each visited basis has at most \(dn\) proposed neighbors. Stop after \(B+2\) assigned points, even if one tile contains far more. If the queue exhausts first, the determinant sum from the visited bases is the exact \(H(W)\le B+1\). Each tile contributes at least one point, so at most \(B+2\) bases need to be processed in either case. All determinant, HNF, centering and neighbor operations have polynomial bit cost per point or basis.

## Exact terminal search at small height

Choose one coordinate basis \(I\). Use it to express each coordinate outside \(I\) as a rational linear form on \(x_I\), and clear the common determinant. This yields an integral matrix \(D\) with \(n-d\) independent rows and \(\ker_{\mathbb Q}D=W\). Each entry is zero or a signed \(d\)-minor of \(V\), hence has magnitude at most \(H=H(W)\).

The number of column bases of \(D\) is at most \(H\). In fact, a set of \(n-d\) columns forms a basis precisely when projection of \(W\) to the complementary \(d\) coordinates is injective, equivalently when the corresponding minor of \(V\) is nonzero. The absolute value of each such minor is at least one.

At any cut of a physical coordinate order, write \(A,C\) for the processed and remaining column sets. The dimension of the rational intersection of their spans is
\[
 k=\operatorname{rank}D_A+\operatorname{rank}D_C-\operatorname{rank}D.
\]
The column matroid has at least \(2^k\) bases. To see this, choose a basis \(I_A\) of the columns in \(A\) and extend it with \(J_C\subseteq C\) to a full basis. Extend \(J_C\) by \(k\) further columns inside \(C\) to a basis of \(C\). For every subset of these \(k\) columns, its union with \(J_C\) is independent and extends to a full basis using columns only from \(I_A\). The resulting bases have different intersections with \(C\). In particular \(k\le\lfloor\log_2 H\rfloor\) at every cut.

A partial syndrome \(s=D_A x_A\) can reach zero only if it belongs to that intersection. Choose \(k\) row coordinates injective on the intersection by ordinary linear algebra. At cap \(B\) each coordinate of \(s\) is an integer of magnitude at most \(HB\), by \(\sum_i|x_i|\le B\). Consequently at most \((2HB+1)^k\) viable syndrome states remain per energy and cut. Start at zero. Append each allowed physical digit, update its squared energy and the syndrome, and reject energies above \(B\) and syndromes outside the new intersection. A full syndrome can either be stored or reconstructed from its \(k\) selected entries. Two prefixes at the same energy and syndrome have identical feasible completions. This gives exact counts and witnesses at every positive grade through \(B\), including exact empty grades. Predecessors give a shortest word, and conditional counts also give rank and unrank on an occupied grade.

The terminal bit cost is
\[
 (2HB+1)^{\lfloor\log_2 H\rfloor}
      \operatorname{poly}(n,B,\text{written bit length}) .
\]
Counts use at most \(O(n\log(2+B))\) bits. The argument works at any explicitly affordable \(H\). One may enumerate to a larger threshold than \(B+2\) when deliberately pricing more terminal slices.

## Bit heights and the remaining depth

At a cut let \(g\) be the positive gcd of the coordinates of \(y-y'\), and put \(t=(y-y')/g\), a primitive column in \(\mathbb Z^d\). Up to signs, the primitive \((d-1)\)-minors of the child are
\[
             \det\!\begin{pmatrix} V_L\\ t^\mathsf T\end{pmatrix},
                       \qquad |L|=d-1 ,
\]
because an integral basis of \(\ker t^\mathsf T\) has complementary minors given by the primitive vector \(t\). Cauchy–Binet gives the displayed determinants, and the composed child basis is saturated. Substitute \(y-y'=V^\mathsf T(w-w')\), with \(|w_i-w'_i|\le1\), and expand each last row. Summing over \(L\) counts each parent minor at most \(d\) times. Hence
\[
                   H(W')\le d\,H(W)/g\le d\,H(W).
\]
At depth \(j\), \(\log H(W_j)\le\log H(W_0)+j\log(2n)\). An integral basis of controlled height can be restored at every node. Project to a coordinate basis \(I\), where the projected lattice has index \(\delta=|\det V_I|\). Put the projected basis in column HNF with entries at most \(\delta\). The remaining coordinates are given by numerators bounded by \(H(W)\) divided by \(\delta\), so the restored basis has entries at most \(dH(W)\). The initial height has polynomial bit length by Hadamard on the written basis.

Let \(h\) be the maximum number of genuine branching steps before the terminal searches in the visited trees, and \(M=\binom{B+2}{2}\). After the initial native cover, the complete cost is bounded by \(\sum_{j=0}^{h}M^j\) times the largest per-node construction or terminal cost. Charge the number and construction of the initial kernels separately. Exhausting the complete trees certifies the least positive energy through the cap or proves the capped search empty. A uniform choice of a padded pair at each branching level followed by an exact terminal solve hits any covered minimum grade with probability at least \(M^{-h}\) on a winning initial kernel. No equality needs to be identified before that trial.

For polynomial \(B\), polylogarithmic \(h\) gives a quasipolynomial total bound when the initial cover also has that cost. Unconditionally the rank decreases at each branching step, which gives only \(h\le\dim W_0\). The zonotope argument proves a proper renewal or an affordable terminal at each node. It leaves open a polylogarithmic bound on the number of successive branching steps on arbitrary native inputs.
