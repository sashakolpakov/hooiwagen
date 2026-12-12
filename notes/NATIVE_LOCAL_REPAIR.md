# Local conductor readings on affine native sectors

At degree eight and \(p=3217\), each of the two odd physical parity sectors makes two field-valued readings integral after division by a fixed donor. The same donor fails this integrality test on the full native lattice for every reading. A reciprocal sum of two positive weights forces a zero reading at a native minimum. The sector's rotation symmetry selects one specific zero section without guessing a finite-field label. Three reduced affine calls and one unreduced fallback recover the entire minimum shell on this input. [Replay](../code/experiments/native_local_repair.py) · [Conductor readings and their spectral bound](NATIVE_SYNDROME_SPECTRAL_CUT.md)

## A local certificate

Keep the native coefficient metric \(q\), original ideal \(P\), tower \(K/F\) of degree \(d\), donor \(G\), and readings \(c_k(f)=\operatorname{slot}_0(X^kGf)\) of the linked construction. Start with a physical affine source and intersect it with \(P\) by integer linear algebra. Write a nonempty result as \(C=f_0+M\), with the complete integral basis \(v_1,\ldots,v_s\) of \(M\). For a given \(t_k\ne0\), checking
\[
 t_k c_k(f_0)/G\in P,\qquad t_k c_k(v_i)/G\in P\quad(1\le i\le s)
\]
certifies the same property at every point of this affine sector. Write \(\kappa_k=\max_\sigma\alpha^{t_k}_\sigma/w_\sigma\) for the squared-norm distortion. If \(f\in C\) attains the original minimum \(\mu\), any nonzero repaired reading has lower-field cost \(Q_w(c_k(f))\ge\mu/\kappa_k\). As \(\sum_k Q_w(c_k(f))\le\mu\), a set of repaired indices with \(\sum_k1/\kappa_k>1\) must contain a zero on this \(f\). Testing the basepoint matters when \(C\) is inhomogeneous.

If a subgroup of the signed rotations preserves \(C\) and is transitive on a chosen set of indices passing this threshold, one designated zero section retains a rotation of each original minimum in \(C\). Sectors without a sufficient repaired set still require an explicit price or a separate sound cut.

## Four physical parity sectors

Allowing a translation also gives nonzero targets when only the increments have native images. On this same input an exact two-dimensional closest-vector calculation selects a Gaussian reading and certifies it on an entire energy cap. [Translated target and blind scan](TRANSLATED_CONDUCTOR_TARGETS.md)

Take \(n=8\), \(p=3217\), \(\omega=279\) and \(d=4\), so \(F=\mathbb Q(i)\). Split physical words \(f\) according to the sum of their even-indexed coefficients and the sum of their odd-indexed coefficients, each modulo two. This preselected pair of coordinate parities partitions the full native lattice into four affine sectors of index four. Ordinary native LLL gives an energy cap of eleven. The donor is the third row of the integer kernel LLL construction in the linked note. Its coefficients in increasing order are
\[
 G=(-12,14,9,13,-6,1,-7,0).
\]
The donor position was found in an exploratory search. It uses \(t_k=1\) at every index, and the spectral check gives \(\kappa_k<1.992304<2\). Globally, every \(c_k/G\) fails native integrality on some native word. On the four sectors the actual basepoint and difference-generator tests give the following exact results.

| Parities (even lane, odd lane) | Repaired indices | Designated zero | Integral rank priced | Enumeration nodes | Words through 11 |
|---|---|---:|---:|---:|---:|
| (0,0) | 0, 1, 2, 3 | 0 | 6 | 15 | 1 |
| (0,1) | 1, 3 | 1 | 6 | 35 | 8 |
| (1,0) | 0, 2 | 0 | 6 | 37 | 8 |
| (1,1) | none | full sector | 8 | 35 | 0 |

In each of the first three rows take the designated index and its translate by two. Their combined weight exceeds one. Rotation by \(X^2\) preserves both coefficient parities and interchanges the two readings up to the field unit \(Y=X^4\). Thus each such sector needs just the one indicated zero section. The last sector is priced in full before the minimum or its parity is known. Exact unshifted and affine enumerations take 122 recursion nodes in total. All 16 nonzero words found have squared length eleven, and zero is the only lower-energy word in the reduced union. Minimum preservation excludes a cheaper physical word everywhere. A separate full native enumeration after the search visits 137 nodes and returns the same 16 words plus zero. These node counts exclude the separately stated HNF, LLL and small spectral computations.

Neither odd sector imposes an identically zero reading. For example the native words \((0,3,1,-2,-3,0,0,0)\) and \((-2,1,2,-1,-3,-2,0,0)\) have squared length 23, lie in opposite odd sectors, and have all four readings nonzero. The proof uses the energy of a global minimum. As a separate comparison, the true first shell occupies 16 distinct original even-child residues, so one uniformly random residue has probability \(16/3217\) of hitting it. The experiment supplies an input-checkable local rule on both odd sectors. Coverage and total cost on unrestricted families remain open.
