# Exact rank reduction from a phase symmetry in ring rank two

Let \(L\) have positive integral invariant Gram and an isometric action of \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge2\) dyadic. Its ring rank is two. From the Gram and action the published quantum module-isometry algorithm enumerates the finite group of \(R\)-linear isometries with high probability in quasipolynomial time. Factor their degree-two characteristic polynomials over \(K=\mathbb Q(\zeta_{2n})\). The following reductions make no size assumption on the numerical minimum. [Group enumeration and reference to Theorem 31.5](BLIND_SMALL_GLUE_FRAMES.md)

**Two eigenvalues in \(K\).** Let \(U\) be an enumerated isometry with distinct eigenvalues \(\alpha,\beta\in K\) whose ratio has order at least four. Both are dyadic roots of unity. Write \(P_1,P_2\) for the two Hermitian orthogonal projections on their eigenspaces. These spaces are orthogonal also in the given Euclidean metric, because the scalar trace pairing recovers the Hermitian metric and at each embedding the finite-order matrix is unitary. For instance
\[
        (\alpha-\beta)P_1=U-\beta I .
\]
If \(z=\alpha/\beta\), a positive integral power of \(z\) equals \(i\), so \(1-z\) divides \(1-i\) in \(R\). Thus \((1+i)P_j\) maps \(L\) into \(L_j=L\cap\mathrm{im}\,P_j\) for both \(j\). Both saturated lattices and their restricted Gram matrices and actions are obtained by integer linear algebra.

For a mixed vector \(x=u+v\), its cheaper component has squared length at most \(q(x)/2\). Multiplying that component by \(1+i\) gives a nonzero pure vector with squared length at most \(q(x)\). A pure vector needs no transfer. It follows that
\[
                    \mu(L)=\min(\mu(L_1),\mu(L_2)).
\]
This is a search reduction to two homogeneous rank-one instances; the smaller witness is already in the original lattice. It also holds for any available orthogonal split satisfying the two integrality tests for \((1+i)P_j\). The pure-word argument on paired even neighbors is one instance. [Native example and paired-neighbor theorem](EVEN_NEIGHBOR_CENTRALIZERS.md)

The two child shortest shells determine the entire parent shortest shell as well. A mixed shortest vector necessarily has \(q(u)=q(v)=\mu(L)/2\). Its images \((1+i)u,(1+i)v\) are shortest in their respective children, both with energy \(\mu(L)\). Test each sum of two such words divided by \(1+i\) for membership in \(L\); add the pure shortest vectors with the parent energy.

**Nonsplit eigenvalues.** If the characteristic polynomial of a group element is irreducible over \(K\), the algebra it generates over \(K\) is a field \(K'\) of degree \(2n\) over \(\mathbb Q\). Choose an eigenvalue \(\lambda\); it is a root of unity of order \(h\), and \(K'=\mathbb Q(\zeta_{2n},\lambda)=\mathbb Q(\zeta_{\mathrm{lcm}(2n,h)})\). The ratio of Euler totients is two. Since \(2n\) is a power of two divisible by four, the conductor is either \(4n\) or \(6n\). The given scalar and the new group element commute and generate all of \(\mathcal O_{K'}\) on \(L\): the roots they represent generate the cyclic group of order \(\mathrm{lcm}(2n,h)\), and an integral primitive root generates the full cyclotomic ring. Orders, products and a primitive root can be found by bounded search and exact equality, since the lcm here is at most \(6n\). Hence the original instance itself has ring rank one over this explicit larger conductor, with the same metric, shortest vectors and integer basis. The conductor \(6n\) falls outside the dyadic-only input format.

If \(L\) is even and unimodular the \(4n\) alternative is impossible: it would be a rank-one even unimodular lattice with a dyadic root action, contradicting the perfect alternating pairing on \(L/(1-\zeta_{4n})L\). [Parity proof](EVEN_RANK_TWO_GRAPH.md)

**Scope.** If neither branch applies, every group element is scalar or has two split eigenvalues of ratio \(-1\). The projective image then has exponent at most two, hence is abelian. This remaining case includes scalar-only groups. Noncommuting lifts of commuting projective elements can still give useful quadratic measurements for small shells. [Quadratic measurements](SYMMETRY_SHELL_MEASUREMENTS.md) The reductions above yield a quasipolynomial solver when their rank-one children have such solvers; arbitrary rank-one exact SVP remains open.
