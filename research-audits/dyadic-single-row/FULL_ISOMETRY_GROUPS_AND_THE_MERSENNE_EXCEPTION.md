# Full isometry groups of indecomposable dyadic ideals

Alexander Kolpakov

Let \(n\ge16\) be a power of two. Let \(L=(I,\alpha)\) be an ordinarily indecomposable unary ideal lattice in \(K=\mathbb Q(\zeta_{2n})\), with the normalized trace metric, and let \(J\) multiply by \(\zeta_{2n}\). Assume the fractional ideal \((\alpha)I\bar I\) has valuation zero above two. Write \(G\) for the full ordinary integral isometry group and \(S\) for the normalizer of \(\langle J\rangle\).

The normalizer \(S\) is the **full ordinary isometry group**, with at most \(4n\) elements. Its deterministic polynomial-bit enumeration therefore includes every ordinary isometry. Across all dyadic degrees and on decomposable inputs, this gives polynomial-bit algorithms to compute generators of the full ordinary group and to decide ordinary isometry between two marked unary inputs satisfying the valuation condition. The odd discriminant and the bit height of the rational metric are unrestricted.

The group-theoretic reduction singles out one candidate with \(q=n-1\) a Mersenne prime and \(G/\{\pm I\}\cong\operatorname{PGL}_2(q)\). Its signed permutation representation has a unique proper nonzero invariant subspace modulo \(q\). We compute that subspace and show that a compatible dyadically unitary lattice would be a scaled cube.

The source theorem identifies \(S\) as the Sylow 2-subgroup through the mark and computes \(S\) in the input basis by at most \(n\) deterministic prescribed-generator tests. It proves that \(J\) normalizes no nontrivial odd-order cyclic subgroup of \(\operatorname{GL}_n(\mathbb Q)\) and that every abelian isometry group normalized by \(J\) is cyclic. The cyclic Sylow case already gives \(G=S\). [Dyadic symmetry and orthogonal descent](DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md) · [Prescribed generators](https://doi.org/10.1137/17M115390X)

## The projective group

Suppose \(S\) is noncyclic. The Roquette classification makes it dihedral, generalized quaternion or semidihedral of order \(4n\), with \(\langle J\rangle\) as its cyclic subgroup of index two. The quaternion case would give an element acting on \(J\) by inversion and squaring to \(-I\). Such an isometry acts on \(K\) by \(x\mapsto c\bar x\), where \(c\bar c=1\), so its square is \(I\). In both remaining cases the Sylow subgroup of \(H=G/\{I,-I\}\) is dihedral of order \(2n\). Its marked rotation \(j\), the image of \(J\), has order \(n\). [Bouc, §2.6](https://ems.press/content/serial-article-files/32080#page=4)

An odd-order subgroup downstairs lifts to a unique odd-order subgroup in its full preimage. Indeed Schur–Zassenhaus gives a complement to the central kernel of order two. The extension is then a direct product with a unique odd complement. Thus any nontrivial odd subgroup of \(H\) normalized by \(j\) would lift to one normalized by \(J\). Inside that odd subgroup a Sylow subgroup at any dividing prime can be chosen \(J\)-invariant, since \(J\) permutes its odd number of conjugates. Its nontrivial center would be abelian of odd order and normalized by \(J\). The source theorem precludes this. In particular \(H\) has trivial normal odd-order subgroup.

The Gorenstein–Walter theorem for groups with dihedral Sylow 2-subgroups now gives three possibilities. The 2-group case yields \(G=S\), and \(A_7\) has Sylow order eight. In the remaining case, for an odd prime power \(q\),
\[
             \operatorname{PSL}_2(q)\ \le H\le\operatorname{P\Gamma L}_2(q).
\]
[Gorenstein and Walter, Theorem 1](https://www.sciencedirect.com/science/article/pii/002186936590027X)

The upper unipotent subgroup \(U\cong(\mathbb F_q,+)\) lifts to an odd subgroup of \(G\). Its action on \(\mathbb C\otimes L\) is faithful, so it contains a nontrivial additive character. The diagonal torus of \(\operatorname{PSL}_2(q)\) acts on \(U\) by multiplication by the nonzero squares. Their orbit on this character has \((q-1)/2\) members, since multiplication by any \(a-1\ne0\) is surjective on \(U\). Lifts of the torus permute these character spaces by uniqueness of the odd lift. Hence \(q\le2n+1\).

## Locating the mark in a torus

Suppose the field-automorphism component of \(j\) has order \(r>1\). Replacing \(j\) by a suitable odd power preserves its order and generated group and makes this component the \(q_0\)-power Frobenius for \(q_0=q^{1/r}\). Here \(r\) is a power of two and \(r\le\log_3(2n+1)<n\). The linear element \(j^r\) has order \(n/r\) and two distinct eigenlines in the algebraic closure. Its eigenvalue ratio \(\lambda\) has order \(n/r\). Semilinear conjugation by \(j\) preserves \(j^r\), whence \(\lambda^{q_0}\in\{\lambda,\lambda^{-1}\}\). This implies
\[
 n\le r(q^{1/r}+1)\le r((2n+1)^{1/r}+1).
\]
The right side is convex in \(r>0\). On \(2\le r\le\log_3(2n+1)\) the endpoint values are \(2\sqrt{2n+1}+2\) and \(4\log_3(2n+1)\). Both are strictly below \(n\) for \(n\ge16\). Therefore \(j\in\operatorname{PGL}_2(q)\).

A split semisimple \(j\) would normalize an upper unipotent subgroup of \(\operatorname{PSL}_2(q)\), already excluded. Thus \(j\) belongs to a nonsplit torus \(\mathbb F_{q^2}^\times/\mathbb F_q^\times\) of order \(q+1\). Its intersection with \(\operatorname{PSL}_2(q)\) has index at most two, so an odd divisor of \(q+1\) would give a nontrivial odd subgroup centralized by \(j\). Consequently \(q+1\) is a power of two divisible by \(n\). The inequality \(q\le 2n+1\) leaves \(q+1=n\) or \(2n\). In both cases \(q\) is prime. Indeed an even power of an odd prime is \(1\bmod8\), and an odd power \(p^a\) with \(a>1\) makes \((p^a+1)/(p+1)>1\) odd. There are now no field automorphisms.

At \(q=2n-1\), the order \(q(q^2-1)/2\) of \(\operatorname{PSL}_2(q)\) has 2-part \(2n\). Therefore \(H=\operatorname{PSL}_2(q)\). Its involutions form one conjugacy class. In the dihedral Sylow downstairs the element \(j^{n/2}\) has two lifts of order four. In that same Sylow a reflection has a lift of order two, because both dihedral and semidihedral Sylows upstairs have an involution outside their cyclic subgroup. Multiplying either lift by the central sign preserves its order. Conjugacy downstairs must preserve the orders of the two lifts, a contradiction. At \(q=n-1\), the 2-part of \(|\operatorname{PSL}_2(q)|\) is only \(n\), which forces \(H=\operatorname{PGL}_2(q)\). [Guralnick and Zieve, Appendix A](https://doi.org/10.4007/annals.2010.172.1315)

## A signed permutation basis

Suppose the remaining group \(H=\operatorname{PGL}_2(q)\) occurs, with \(q=n-1\) prime. Choose an involution \(T\in S\) outside the marked cyclic subgroup. All involutions of \(\operatorname{PSL}_2(q)\) have order-four lifts, since \(j^{n/2}\) lies in that subgroup and lifts to \(J^{n/2}\). Thus the image of \(T\) is outside \(\operatorname{PSL}_2(q)\). At \(q\equiv3\bmod4\) these projective involutions are split. Indeed a trace-zero matrix of nonsquare determinant has split characteristic polynomial because \(-1\) is a nonsquare.

Take a rational projective point fixed by the image of \(T\). Write \(B\subset G\) for the preimage of its stabilizer, and \(U\subset B\) for the unique odd lift of its order-\(q\) unipotent subgroup. On the rational physical space, a generator of \(U\) has one nontrivial cyclotomic constituent of degree \(q-1=n-2\). Thus its fixed space \(F\) has dimension two. The trace of \(T\) on the entire space is zero. Indeed \(T\) is semilinear for a nonidentity automorphism of \(K\), which moves every complex embedding. Its trace on the moving part of \(U\) is also zero, since the split involution conjugates each translation to its inverse and pairs up all nontrivial character spaces. Consequently \(T\) acts on \(F\) as a reflection. The action of \(B\) on \(F\) factors through \(B/U\), a central extension of the cyclic group \(\mathbb F_q^\times\) by \(\{\pm I\}\). This group is abelian, so both rational eigenlines of the reflection are \(B\)-invariant.

Choose \(0\ne w\) on one of those rational lines. The \(n\) lines \(\mathbb QJ^i w\), \(0\le i<n\), afford the projective-line permutation action of \(H\). The nonsplit element \(j\) of order \(q+1\) acts regularly on the projective line, so these lines are the image of \(G/B\) under its equivariant map onto the orbit of \(\mathbb Qw\). They are independent by irreducibility of the mark, hence the map is bijective. That action is doubly transitive. Since \(J^{n/2}\) is an isometry squaring to \(-I\), the lines of \(w\) and \(J^{n/2}w\) are orthogonal. All distinct lines in the orbit are therefore orthogonal. The power-basis trace equations give \(\alpha w\bar w\in\mathbb Q\), and \(G\) acts on \(w,Jw,\ldots,J^{n-1}w\) by signed permutations.

The orthogonal projector onto \(\mathbb Qw\) is
\[
                 \frac{1\pm T}{2q}\sum_{u\in U}u
\]
with sign chosen for its eigenline. Hence \(2q\) clears the denominators of all its marked translates on \(L\). The sum of the coordinate projections of \(I\) is \(waR\) for a positive rational \(a\), since the projection of \(I\) onto \(\mathbb Qw\) is a rank-one fractional lattice and the mark cycles the coordinates. In the chart \(x\mapsto wax\) the physical module and metric therefore have the form
\[
                    2qR\subset D=(wa)^{-1}I\subset R,
              \qquad g=\alpha(wa)\overline{(wa)}\in\mathbb Q_{>0}.
\]
The signed permutation basis is now the ordinary power basis of \(R\).

## The invariant subspace modulo the Mersenne prime

Use the fixed coordinate \(e_\infty=1\) at the chosen point. \(U\) acts by a single signed \(q\)-cycle on the other coordinates and trivially on this one. Along the cycle choose signs so the orbit of one coordinate vector under \(U\) consists of signed unit vectors \(e_t\), \(t\in\mathbb F_q\). Put \(v=\sum_t e_t\). The \(U\)-fixed rational plane is spanned by \(e_\infty\) and \(v\). Since \(B\) preserves that plane, the first coordinate line and the coefficient metric, it also preserves \(\mathbb Qv\). The same double-transitivity argument makes all \(n\) rotations of this line mutually orthogonal. Hence \(v\bar v=q\) in \(K\), by the power-basis trace equations and \(\|v\|_0^2=q\).

In \(V=R/qR\) with its nondegenerate coefficient dot product, put \(S_0=vR/qR\). The identity \(v\bar v=q\) gives \(qR\subset vR\), and \(|N_{K/\mathbb Q}v|=q^{n/2}\) gives \(\dim_{\mathbb F_q} S_0=n/2\). The rotated signed vectors \(J^i v\) span \(S_0\). They have Gram matrix \(q\,\mathrm{Id}\) over the integers, and \(G\) acts on them by signed permutations. Thus \(S_0\) is \(G\)-invariant and \(S_0^\perp=S_0\).

We claim that \(S_0\) is the only proper nonzero \(G\)-invariant subspace of \(V\). The fixed space \(V^U\) in characteristic \(q\) is still spanned by \(e_\infty,v\), from the permutation action. Since \(v\in S_0\) and \(e_\infty\) has norm one, \(S_0^U=\mathbb F_qv\). Every nonzero \(G\)-subspace of \(S_0\) has a \(U\)-fixed vector, since a generator of \(U\) acts unipotently. It therefore contains \(v\) and all its marked rotations, hence equals \(S_0\).

Now let \(C\subset V\) be \(G\)-invariant and not contained in \(S_0\). Since \(S_0=S_0^\perp\), some word of \(C\) pairs nontrivially with a rotate of \(v\). After rotating the word it pairs nontrivially with \(v\). On the \(q\)-cycle the operator \(\sum_{u\in U}u\) sends a word to its dot product with \(v\) times \(v\), and on the fixed coordinate it acts by zero modulo \(q\). Thus \(v\in C\), giving \(S_0\subseteq C\). Applying the preceding paragraph to \(C^\perp\subseteq S_0\) leaves only \(C=V\) or \(C=S_0\).

Apply this result to the image of \(D\) modulo \(qR\). Its \(q\)-part \(D+qR\) is exactly \(qR\), \(vR\), or \(R\). Write \(\mathfrak p=(1-\zeta)\). The bounds on \(D\) give \(D=\mathfrak p^a(D+qR)\) with \(0\le a\le n\). All three possibilities for \(D+qR\) have generators of constant squared magnitude at every embedding. At the dyadic prime the hypothesis becomes \(0=n v_2(g)+2a\), so \(a\) is a multiple of \(n/2\). Since \((1+i)R=\mathfrak p^{n/2}\), the dyadic factor also has a generator of constant magnitude. Thus \(I\) has a generator whose physical squared magnitude is a positive rational constant at every embedding. Its \(n\) rotations exhibit \(L\) as a scaled cubic lattice. This contradicts ordinary indecomposability and rules out the remaining projective group.

## Returning generators and testing ordinary isometry

Run deterministic unary orthogonal decomposition. The mark permutes the indecomposable factors transitively. With \(h\) factors, a representative \(uA\) has the lower mark \(J^h\) of degree \(b=n/h\), weight \(\alpha u\bar u\) in the lower field, and \(I=uAR\). Therefore the lower Hermitian ideal \((\alpha u\bar u)A\bar A\) extends to \((\alpha)I\bar I\), so its dyadic valuation is zero as well. At \(b\ge16\) compute the full factor group by the normalizer algorithm. At \(b\le8\) use fixed-dimensional lattice reduction and basis-image enumeration. The \(b\) independent rotations of a shortest factor word give \(\lambda_b=\lambda_1\). An LLL-reduced basis then has lengths at most a fixed constant times \(\lambda_1\), uniformly in the written Gram. The ball containing all its possible basis images has at most a bounded number of points by packing. Exact Gram and unimodularity tests on the integral basis maps give the group in polynomial bit time.

Transport a generating set for the representative to each factor by the explicit isometries \(J^i\), and include adjacent swaps using the same identifications. Uniqueness of ordinary orthogonal decomposition gives exactly the wreath product of the factor group with the symmetric group on the factors. This specifies polynomially many matrices even for a cubic input with exponentially many isometries. On an indecomposable input of degree at least sixteen, the normalizer algorithm lists every group element. [Deterministic unary decomposition](DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md) · [Mark action on ordinary summands](../../INDECOMPOSABLE_REDUCTION.md)

Given two marked unary inputs meeting the dyadic valuation condition, one can also decide ordinary isometry in deterministic polynomial bit time. On indecomposable factors of degree \(b\ge16\), the rotations form the unique cyclic subgroup of order \(2b\), since elements outside it have order at most four. Any isometry between such factors must conjugate their rotation groups, hence has the form \(x\mapsto c\sigma(x)\) in the field charts. For every \(\sigma\) test the fractional ideal \(I_2/\sigma(I_1)\) with prescribed value \(c\bar c=\sigma(\alpha_1)/\alpha_2\). For small factors, compare the covolumes first. At equal covolume, bounded dimension and well-roundedness bound the ratio of the two first minima by an absolute constant, so the same basis-image enumeration applies. On decomposable inputs compare the factor counts and test one pair of representatives, then transport a successful isometry to all factors. Selecting a shortest word on arbitrary large indecomposable inputs remains open.
