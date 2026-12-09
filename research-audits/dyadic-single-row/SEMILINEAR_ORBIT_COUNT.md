# Counting short scalar orbits using integral semilinear isometries

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge2\). The input gives a full marked lattice \(L\) of \(K\)-rank \(r\), its positive rational Gram, and its integral scalar isometry \(J\) acting by \(\zeta_{2n}\). Write \(\mu\) for its positive squared minimum. Consider the positive ball through squared length \(T\le C\mu\) for fixed \(C\ge1\), or the outer shell of that ball. Write \(N(T)\) for the number of orbits in the chosen set under \(\langle J\rangle\).

Let \(\mathcal N\) consist of integral isometries \(U\) with \(UJU^{-1}=J^v\) for some odd \(v\), and let \(\rho(U)\) be this automorphism of \(K\). Put \(h=[\operatorname{Gal}(K/\mathbb Q):\rho(\mathcal N)]\). For precision \(b\ge1\), a bounded-error quantum algorithm computes \(N(T)\bmod 2^b\) in
\[
 2^{O_r(\log^2(2n))+O_C(\min\{rn,rh\,2^{b-1}\})}
 \operatorname{poly}(\beta,b)
\]
bit work, with written input size \(\beta\). This gives the target bound when \(rh\,2^{b-1}=O_r(\log^2 n)\). The actual dimensions of the computed kernels can be used in the cost. The construction applies to arbitrary invariant Grams and projective modules. It extends the fixed-orbit calculation for a supplied isometry to several bits and prices acquisition of the group. [Earlier fixed-orbit test](../../SPLIT_CHECK_ORBIT_SYMMETRY.md) · [Reduction using one near-minimum bit](../../NEAR_MINIMUM_ORBIT_PARITY.md)

## Which words to count

Clear the Gram denominators. For each of the \(n\) possible \(v\), apply the marked-isometry theorem to \((L,J)\) and \((L,J^v)\). Each nonempty coset has at most \((rn)^{O(r^3)}\) elements by the finite-trace bound. Amplify the calls for constant overall success probability. Verify each matrix and expand the cosets up to the size bound. Integral isometries have polynomial bit height by the extreme eigenvalue bounds for the original Gram. One can truncate the expected-time routine after amplification for bounded error. [Marked-isometry theorem, Part Five, Theorem 31.5](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L338) · [Group size and enumeration](../../REFLECTIVE_VECTORS.md)

Use a Sylow 2-subgroup \(P\) of \(\mathcal N\). The normal 2-subgroup \(\langle J\rangle\) lies in \(P\), and \(\rho(P)=\rho(\mathcal N)\) because the latter is a 2-group. All operations can use the multiplication table. A subgroup of a group of size \(m\) has a generating list of at most \(\lfloor\log_2 m\rfloor\) elements, as each strict extension at least doubles its size. Enumerating these lists and closing by multiplication finds a largest 2-subgroup and every required subgroup of it within \(2^{O_r(\log^2 n)}\) work.

On the set of scalar orbits, a \(P\)-orbit of size at least \(2^b\) contributes zero modulo \(2^b\). The others have a stabilizer of index at most \(2^{b-1}\). For every subgroup \(H\le P\) of such index, take generators \(U_1,\ldots,U_k\). For every tuple of residues \(e_i\bmod 2n\) compute the saturated lattice
\[
 L_{H,e}=L\cap\bigcap_i\ker(U_i-J^{e_i}).
\]
The union of these lattices within the queried set consists exactly of the words in the surviving orbits. A generator fixes the scalar orbit of \(x\) precisely when \(U_i x=J^{e_i}x\) for some \(e_i\). The generator conditions suffice since each normalizes the scalar action. Trying all phases fits the same quasipolynomial bound.

Put \(E=K^{\rho(H)}\). The rational kernel is closed under \(E\) and its \(E\)-dimension is at most \(r\). Indeed, take a minimally \(K\)-dependent subset of \(E\)-independent kernel vectors and normalize a dependence to have first coefficient one. Applying \(J^{-e_i}U_i\) fixes every vector in the relation and transforms its coefficients by \(\rho(U_i)\). Uniqueness of the normalized dependence puts every coefficient in \(E\), a contradiction. Thus the ordinary dimension is at most \(r[E:\mathbb Q]\le rh[P:H]\).

In a positive-dimensional kernel \(M\), use one exact closest-vector calculation in each coset of \(aM\) in \(M\), with \(a=\lfloor2\sqrt C\rfloor+1\). Two distinct words through \(T\) in a single coset would have distance at least \(a\sqrt\mu\) and at most \(2\sqrt T\). Recover the closest representative and test its grade. Remove zero and deduplicate across all kernels using the lexicographically least \(J^j x\) among the \(2n\) rotations. Reduce the number of keys modulo \(2^b\). Only one representative per coset is computed even on calls outside the radius promise. Exact rational-Gram CVP in dimension \(d\) costs \(2^{O(d)}\operatorname{poly}(\beta)\). If the group is supplied, counting for that group is classical. [CVP cost and rational-Gram implementation](PHYSICAL_GLUE_TREE_COST.md)

If the number of first-shell scalar orbits is not divisible by \(2^b\), a kernel contains a minimum. Running exact SVP on each nonzero kernel and returning the cheapest candidate then recovers a shortest word without knowing its length. The divisibility condition is sufficient for this witness guarantee.

## A restriction on the universal one-prime check

Consider \(L=\{x\in R^r:\sum_i a_i x_i(\omega)=0\bmod p\}\) with coefficient norm, \(R=\mathbb Z[\zeta_{2n}]\), a nonzero row, \(p\equiv1\bmod 2n\), and \(\omega\) of order \(2n\). In the written coordinates its determinant ideal is \(\mathfrak p=(p,\zeta-\omega)\), since the quotient of \(R^r\) is the residue field at this place with local length one. Write a native semilinear isometry as \(M\sigma\). Every field automorphism preserves the coefficient norm. Its rational polarization, applied also to all scalar multiples, therefore gives \(M^\ast M=I\) by nondegeneracy of the field trace pairing. Taking determinant ideals and multiplying by the conjugate yields
\[
 (\det M)\sigma(\mathfrak p)=\mathfrak p,\qquad
 \sigma(\mathfrak p\bar{\mathfrak p})=\mathfrak p\bar{\mathfrak p}.
\]
Here \(\det M\,\overline{\det M}=1\) and the Galois group is abelian. Complete splitting makes the action on the primes above \(p\) free. The stabilizer of this pair consists of the identity and conjugation. Consequently \(h\ge n/2\) in every rank. Each nonzero rational kernel above is a vector space over \(K^+\), so its ordinary dimension is at least \(n/2\). Other integral isometries can still make every kernel zero, and a large child can have a separate efficient solver.

A principal determinant ideal can exhibit the same restriction. Put \(\mathfrak b=pR\,\mathfrak p^{-1}\subset R\) and append \(t\mathfrak b\) as an orthogonal track. Choose an integer \(t\) larger than \(\sqrt T\) and every length in a written basis of \(L\). The new determinant ideal is \(tpR\). All vectors of length less than \(t\) lie in the original tracks, and they span those tracks over the rationals. Every integral isometry preserves that span. A semilinear one restricts to an isometry of the original split check with the same field action. This proves the degree restriction also for this padded lattice while retaining every word through \(T\).

A degree-64 unary split-prime check realizes the first-shell divisibility issue with the ordinary coefficient metric. Exactly two scalar orbits attain squared minimum \(66{,}089{,}977\). An integral reversing isometry exchanges them. Thus the parity is zero and no first-shell scalar orbit is fixed by this isometry. The coefficient list, prime and root permit deterministic verification without searching for a generator. [Prime-ideal certificate](PRIME_IDEAL_PHASE_PAIR_CHECK.md)
