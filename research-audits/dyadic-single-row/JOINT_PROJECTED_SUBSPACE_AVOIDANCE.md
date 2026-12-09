# Joint subspace avoidance in a marked half-field projection

Alexander Kolpakov

Let \(P\) be a marked lattice, \(E\) a standard dyadic subfield, \(Z\) a rational \(E\)-subspace, and \(T=\operatorname{proj}_Z P\) its projected lattice with the physical metric. Fix two tuples of \(E\)-linear readings \(a,b\) on \(Z\). The **mixed minimum** is the least \(q(z)\) for \(z\in T\) with \(a(z)\ne0\) and \(b(z)\ne0\). If it exceeds the cap \(B\), every affordable parent word lies in one of the two homogeneous sections cut out by \(a\circ\operatorname{proj}_Z\) and \(b\circ\operatorname{proj}_Z\). The converse need not hold, since an affordable projected word may have an expensive integral completion.

## Two short tests and an exact finite algorithm

* **Addition.** If \(u,v\in T\) realize the two opposite pure patterns, then \(u\pm\eta^jv\) are mixed, where \(\eta\) generates the roots of unity of \(E\). Testing their actual costs gives a mixed witness through \(B\) whenever
  \[
   q(u)+q(v)-2\max_j|\langle u,\eta^jv\rangle|\le B.
  \]
  In particular \(q(u)+q(v)\le B\) suffices. In \(E\)-rank two with distinct one-dimensional kernels, two homogeneous unary minima supply the best-cost pure inputs separately. The same test with actual parent vectors gives actual parent witnesses.
* **At the projected first grade.** Compute \(\mu(T)\). If \(\mu(T)>B\), there is no mixed point. If \(\mu(T)=B\), try the signed invariant quadratic readings
  \[
    h_{ijl}(z)=\operatorname{Tr}_{E/\mathbb Q}
                 \bigl(\eta^l a_i(z)\overline{b_j(z)}\bigr),
       \qquad 0\le l<[E:\mathbb Q].
  \]
  All vanish on both forbidden subspaces. At a mixed point some product is nonzero and some trace against this basis is nonzero. Thus some sign and reading expose a mixed word exactly when a minimum of \(q-\epsilon h_{ijl}\) is strictly below \(B\). For rational \(\gamma>0\) giving a grade grid for \(q\), take \(C\ge1\) with \(|h_{ijl}|\le Cq\) and \(0<\epsilon C<\gamma/(2(B+\gamma))\). No original grade above \(B\) then enters the perturbed cap. A Gram norm bound and common denominator give polynomial bit sizes. All calls are homogeneous on \(T\); in particular they have smaller ordinary dimension when \(Z\) is proper.

For an arbitrary cap one can compute the exact mixed minimum through \(B\) by named lower-dimensional affine searches. Clear reading denominators on \(T\) and choose one scalar component of each tuple to be nonzero. Put \(m=[E:\mathbb Q]\), \(\pi=1-\eta\). If \(c\in O_E\) is one such nonzero reading and \(q_0(c)\le U\), then \(v_\pi(c)\le (m/2)\log_2 U\) by the absolute norm and AM–GM. One may bound \(U\ge1\) from \(B\) and the written rational operator norms. Enumerate the two valuations. A valuation \(j\) gives the single congruence \(c=\pi^j\bmod\pi^{j+1}\), because the residue field has size two. Solve the two congruences together by integer normal forms. Each attainable system is one nonzero, marking-fixed order-two coset of an \(O_E\)-submodule of \(T\). Its norm minimum is an ordinary affine CVP, with no promise comparing it to its kernel.

For tuples of lengths \(k_1,k_2\), this costs \(O(k_1k_2(1+m\log(2U))^2)\) affine calls plus polynomial bit work per call. Each call has a deterministic \(2^{O(\dim_{\mathbb Q}Z)}\operatorname{poly}(\beta)\) implementation. Alternatively, split its kernel orthogonally over the next half field, enumerate the finite glue group, and for each label solve its two translated pure fibers recursively and add their costs. The two child ranks over the next field equal the parent ring rank for an equal split. A certified coarsening of minimum at least the cap can use the split-prime subdivision of the homogeneous recursion. Differences of points in a translated arm class obey the same norm and prime-divisor bounds, and affine CVP on each hash fiber retrieves its cheap representative. An integral lift of that exact representative, found by normal form, supplies the *matching* target for the opposite affine child. Both arms are tried as the cheaper one. This recursion charges the **visited** glue indices, with the ordinary algorithm as an unconditional alternative. [Exact lattice algorithms](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf) · [Glue tables and finite label costs](PHYSICAL_GLUE_TREE_COST.md) · [Homogeneous half-degree recursion](HALF_DEGREE_HOMOGENEOUS_RECURSION.md)

## Hardness at the actual parent minimum

The exact mixed decision is NP-hard on an actual half-degree projection of a homogeneous rank-four coefficient submodule. The cap is the known parent minimum. Each independent nonvanishing condition is attained by a publicly given shortest parent word.

Use exact coefficient CVP on a nonzero principal ideal \(I=gO_E\) with integral target \(\theta\) and integer squared cutoff \(\Delta\). This is NP-hard under a deterministic reduction from X3C. Cases \(\Delta=0\) or \(\theta\in I\) are decidable by membership and may be sent to fixed YES/NO instances; hence take \(\Delta\ge1,\ \theta\notin I\). [Liu–Feng–Pan, Theorem 1.1 and rank-two tagging in §5](https://arxiv.org/html/2608.23828v2)

Choose \(t=4(1+\Delta+\lceil\sqrt{q_0(g)}\rceil)\), and set
\[
       \lambda=2t,\qquad s=\Delta t^2-1,\qquad d=\Delta t^2+1,\qquad C=d^2 .
\]
Then \(C=s^2+\lambda^2\Delta<2s^2\), and \(\lambda^2 q_0(g)<C\). With the literal coefficient metric put
\[
     T_0=\{(\lambda(x-f\theta),s f):x\in I,\ f\in O_E\}.
\]
Any word through \(C\) with nonzero tag must have \(q_0(f)=1\), so \(f\) is a signed root. Its first coordinate is nonzero since \(\theta\notin I\). Dividing by \(f\) therefore identifies mixed words through \(C\) with source residuals through \(\Delta\), up to root rotation.

Take the quadratic dyadic extension \(F=E(\zeta)\), \(\zeta^2=\eta\), and \(N=d+2\). In \(O_F^4\) use the homogeneous submodule
\[
       P=(N-\zeta)(T_0\oplus\zeta T_0)\ \oplus\ dO_F^2 .
\]
The first summand is \(O_F\)-stable, since the root acts on its even/odd pair as \((u,v)\mapsto(\eta v,u)\). The even projection of \((N-\zeta)(u+\zeta v)\) is \(Nu-\eta v\), ranging over all of \(T_0\). The complete even and odd halves are rational orthogonal \(E\)-subspaces exchanged by the parent mark. Multiplication by \(N-\zeta\) has least singular value at least \(N-1\) and the integral lattice \(T_0\oplus\zeta T_0\) has squared minimum at least one. Thus every nonzero word in the payload summand costs more than \(C\). The full parent first shell consists exactly of the signed root axes on the last two tracks, at squared grade \(C\).

On the even half the attainable lattice is \(T_0\oplus dO_E^2\). For coordinates \((z,e,u,v)\), read \(a=(z,u)\), \(b=(e,v)\). These are two orthogonal coordinate projections. Each reading separately is nonzero on its own even anchor, a genuine parent minimum of cost \(C\). Measuring only the two **readout values** yields strict inequalities: the attainable values \((\lambda g,0)\) and \((s,0)\) have squared lengths below \(C\) in their respective spaces. A mixed point through \(C\) must have \(u=v=0\), since one nonzero anchor consumes the whole budget and occupies only one reading. The projected mixed decision is therefore exactly the source CVP decision. In the X3C instances of Liu–Feng–Pan the YES distance squared is exactly \(\Delta\); thus YES gives mixed minimum exactly \(C\), whereas NO gives mixed minimum strictly above \(C\). Every projected point has an integral parent lift. Both the marking and the full integer presentation have polynomial bit size.

The pure addition test can miss by an arbitrarily small relative amount. The first pure minimum is \(\lambda^2\mu(I)\); the second is \(C\). Indeed a tag-only payload word would require \(f\theta\in I\), so a nonzero such \(f\) has \(q_0(f)\ge2\). Every mixed point costs at least \(s^2\), and adding the second anchor to a shortest first pure point attains \(C+\lambda^2\mu(I)\). For any written \(0<\epsilon\le1\), increase \(t\), for instance by doubling, until \(\lambda^2\max(q_0(g),\Delta)\le\epsilon C\). This adds \(O(1+\log(1/\epsilon))\) bits. The mixed minimum is now known to lie in \([(1-\epsilon)C,(1+\epsilon)C]\), and the explicit sum using \(g\) gives the upper guarantee. Distinguishing the two sides of \(C\) still decides the original CVP instance.

Consequently a uniform deterministic quasipolynomial algorithm for this projected decision would put NP in quasipolynomial time. Bounded-error randomized or quantum algorithms give the respective bounded-error quasipolynomial inclusions. The ordinary projected decision has polynomial-size witnesses. The construction leaves the unrestricted homogeneous parent minimum public on every instance. Earlier work proved hardness of matching two projected *energy caps* for a common affine word at an affine minimum; here the test concerns *nonzero readings* on one attainable projection at a homogeneous parent minimum. [Common affine caps at the cube minimum](COMMON_AFFINE_CAP_AT_THE_CUBE_MINIMUM.md)
