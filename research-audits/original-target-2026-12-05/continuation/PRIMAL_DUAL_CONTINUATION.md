# Exact metric continuation from primal and dual spanning sets

Let $V$ be a rational positive semidefinite matrix and let $G(t)=I+tV$ on $\mathbb Z^N$, $0\le t\le1$. At time $t$, primal integer columns have squared cost $x^TG(t)x$ and integer covectors have squared cost $z^TG(t)^{-1}z$. Write $T(t)=\lambda_N^2(G(t))$ and $S(t)=\lambda_N^2(G(t)^{-1})$. These are the least squared cutoffs containing $N$ linearly independent primal and dual vectors, respectively.

**Theorem.** There is a deterministic exact algorithm that maintains witnesses for every successive minimum on both sides and returns both complete shortest shells at the endpoint. Its bit cost is
$$
 (N+1)^{O(1+P)}\operatorname{poly}(\beta),\qquad
 P=\max_j T(t_j)S(t_j),
$$
where $\beta$ is the written input length and $t_j$ are the stages below. The algorithm computes the two cutoffs as it runs. In particular $P=O(\log N)$ suffices for quasipolynomial time.

## Moving one step

Take an integer $U\ge\max(1,\|V\|_2)$, for example the ceiling of the maximum absolute row sum, enlarged to one. Start at zero, move to $1/U$, then repeatedly double $t$ and cap it at one. There are $O(1+\log U)$ steps. The coordinate axes give the initial spanning sets at $T(0)=S(0)=1$. The first move satisfies $G(1/U)\preceq2I$. Every pair of consecutive stages satisfies
$$
 G_j\preceq G_{j+1}\preceq2G_j,\qquad
 \tfrac12G_j^{-1}\preceq G_{j+1}^{-1}\preceq G_j^{-1}.
$$

Suppose the old exact cutoffs are $T,S$. For the new **primal** metric, the old dual covectors still have squared cost at most $S$. Use them to enumerate the original primal lattice through $2T$; the old primal span lies inside this cap. For the new **dual** metric, use the old primal words as covectors of squared cost at most $2T$ and enumerate the original dual lattice through $S$. Both calls have the product of squared cap and squared probe bound at most $2TS$. The old bases suffice for both calls.

Each call supplies a complete closed ball containing a full-rank set. Sorting by exact energy and retaining each vector that increases rank gives the exact new successive squared minima and witnesses. Every nonzero vector at the least energy is retained for the first shell. The two largest selected energies are the new values of $T,S$.

## Paying for all search nodes

For a target metric $Q$, let the integer covector columns $Z$ span and have squared dual cost at most $s$. Enumerate in the superlattice $Z^{-T}\mathbb Z^N$ and keep all leaves with integral original coordinates. Reverse the covector order to build the dual basis used in enumeration. Its squared Gram–Schmidt lengths are at least $1/s$, by the reciprocal relation to the Gram–Schmidt lengths of the probes. [Exact enumeration with dual probes](../../../DUAL_ORBIT_TRACE_SVP.md#enumeration-with-a-single-known-probe)

At an enumeration node, fixing the later digits determines the nearest-integer default for the next digit, with a fixed tie rule. A nonzero offset $k$ from that default costs at least $k^2/(4s)$. Thus through a cap $C$ every feasible prefix has total absolute offset at most $4sC$. In both stage calls set $L=\lceil8TS\rceil$. The depth and the signed offset list determine the entire prefix. Padding its magnitudes to length $N$ gives at most $\binom{N+L}{L}$ possible magnitude lists and at most $2^{\min(N,L)}$ sign choices. Each call therefore processes at most
$$
 (N+1)2^{\min(N,L)}\binom{N+L}{L}
$$
nodes, including nodes with an empty child interval and leaves rejected by original membership. Generate the feasible integer interval directly at each node. Testing an empty interval is charged to that node.

All matrices, coordinate bounds and energies use polynomial bit length. Indeed $I\preceq G_j\preceq(1+U)I$ gives $T_j\le1+U$, $S_j\le1$ by the coordinate axes; the Euclidean squared norms of the chosen primal columns and dual covectors are both at most $1+U$. For a feasible partial superlattice vector, complete the unspecified digits over the reals to squared cost at most $C$. Each assigned digit pairs this completion with a probe and is bounded by $\sqrt{sC}$. Exact rational elimination, rank, membership, and interval comparisons consequently cost polynomially many bit operations per node. The dyadic schedule length is polynomial in $\beta$. Sorting the complete balls preserves the stated asymptotic bound.

## Scope on cyclotomic inputs

When $N=n$ and the lattice has ring rank one over $\mathbb Z[\zeta_{2n}]$, assume the marked action is an isometry throughout the path. The $n$ rotations of any nonzero word are independent since $X^n+1$ is irreducible. The same holds for the dual action. Thus at rank one $T,S$ are already the two first squared minima, and a shortest orbit supplies each span. The algorithm still pays for the intermediate cap products.

On the supplied rank-two one-place family, the spanning product can grow exponentially in input bit height. In a frozen quartic binomial example it reached $2^{145.69}$ (rounded), and multiples of one kernel word alone contributed over $10^{22}$ points to the endpoint primal spanning ball. A smaller metric step controls the adjacent factor of two; the endpoint ball requiring this output is still large. [Exact frozen panel, lower bound, and witnesses](one-hot-continuation-products/README.md)

A different obstruction applies if the goal is one primal shortest vector with a full dual probe set. Its intrinsic squared product is $\lambda_1^2(G)\lambda_N^2(G^{-1})$. The separate class-counting and graph-transfer argument gives polynomial-bit rank-two instances where that product is $\Omega(n^2)$, matching the general quadratic order in the real dimension. This is an existential geometric result; the frozen quartic cases test the full-span product. Neither bounds the complexity of an algorithm that exploits the kernel or a different certificate. [Two transference products and their hypotheses](ONE_HOT_TRANSFERENCE_AUDIT.md)
