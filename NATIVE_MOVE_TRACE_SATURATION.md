# Relative trace readings after physical energy cuts

Let \(n=2m\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), \(Y=X^2\), \(S=\mathbb Z[Y]\), and \(q(x)=\sum_i x_i^2\). Let \(p\equiv1\bmod 2n\), let \(\omega\) have order \(2n\) modulo \(p\), and put \(P=\{x:x(\omega)=0\bmod p\}\).

Suppose physical affine equations have reduced a candidate to \(x_0+M\) in \(P\). A legal translation by \(d\) changes relative norm by
\[
 N(x+d)-N(x)=N(d)+\operatorname{Tr}_{K/F}(x\,\tau d),\qquad
 K=\mathbb Q(X),\quad F=\mathbb Q(Y),\quad \tau X=-X .
\]
For any tuple \(\Phi\) of these linear trace readings, its smallest affine \(S\)-module containing the readings has direction \(\Phi(SM)\). Here and below \(SM\) denotes the additive \(S\)-span, computed by integer HNF on \(Y^jM\). The reference module is \(\Phi(P)\), which already includes the native prime. The results also apply to any \(F\)-linear tuple. They concern the affine equations in the original physical coordinates. Keeping the energy inequalities or the underlying integer span can retain more information.

## Exact calculation from the free physical sites

For a set \(U\) of physical sites put \(H=P\cap\bigoplus_{i\in U}\mathbb Z X^i\), and set \(U_b=\{j:2j+b\in U\}\) for \(b=0,1\). Assume both are nonempty. Choose \(r_b\in U_b\) and set
\[
 d=\gcd\bigl(m,\ \{j-r_b:j\in U_b,\ b=0,1\}\bigr),\qquad \eta=\omega^2 .
\]
Then \(SH\) consists of **exactly** the \(x=a(Y)+Xb(Y)\) satisfying the following \(d\) linear congruences:
\[
 \xi^{-r_0}a(\eta\xi)+\omega\,\xi^{-r_1}b(\eta\xi)=0\bmod p
 \qquad (\xi^d=1).
\]
In particular \([P:SH]=p^{d-1}\). At \(\xi=1\) this gives the original condition. Each remaining line projects onto both scalar slots. Thus joint conditions can survive even when the two individual scalar projections are full.

Indeed \(pR\subset SH\) by shifting a free site of each parity. Modulo \(p\), the \(S\)-span is the direct sum of the images of \(H\) on the \(m\) child root blocks, by the Chinese remainder theorem. In the block \(\rho=\eta\xi\) the two evaluation rows have disjoint nonempty supports. The native row is in their span exactly when \(\xi^j\) is constant on each \(U_b\), equivalently \(\xi^d=1\). When this fails the native kernel maps onto the full block. When it holds the image is the stated line. The integral supported kernel reduces onto its modular kernel because one coefficient of the native row is a unit modulo \(p\).

For any actual direction \(H\subset M\subset P\), \(SM\) contains \(SH\). At each of the \(d-1\) extra blocks test whether a basis row of \(M\) violates the displayed congruence. Remove those blocks. This leaves the complete joint module \(SM\) with one index-\(p\) factor for every retained extra block. It costs polynomial time in \(n,\log p\) and the integral basis height. If \(|U|>n/2\), then \(d=1\), since \(d>1\) would confine \(U\) to only \(n/d\) sites.

For \(k\) translations \(f\mapsto f+d_i\), a tight scalar energy reading at \(f\) has normal \(2d_i\). Suppose \(q(f)\le B\), \(q(f+d_i)\le B_i\), and \(t\) literal coordinates were pinned. The supports of all the normals are contained in the union of those \(k+1\) words, so at least \(n-t-B-\sum_i B_i\) sites remain free. If this exceeds \(n/2\), **every joint lower-field module of relative norm differences is already the full native image**. This also holds when all of these energy equalities occur at the actual minimum. The criterion on the measured free sites itself holds for arbitrary physical linear rows.

## A bound independent of the support of the move normals

Let \(A\) have \(k\ge1\) independent integral rows of Euclidean norms \(D_i\), \(D=\prod_iD_i\), \(C=(kn)^{k/2}D\), \(N=\ker_\mathbb Z A\), and \(M=N\cap P\). For any subfield \(E\subset K\) of relative degree \(b=[K:E]\), write \(O=\mathcal O_E\). If
\[
 (b+1)k<n,\qquad p^{n-(b+1)k}>C^n ,
\]
then
\[
 p\nmid [P:OM],\qquad [P:OM]\ \le\
 D\bigl(b\sqrt{k+1}\,D\bigr)^k.
\]
For the original child \(E=F\) there is a sharper bound \(D^{k+1}\). In particular, simultaneous polynomial-height moves of polylogarithmic number do not acquire even one further split block at the native prime in the exponential-\(p\) regime. The total logarithm of the normalized index is \(O(k^2\log(n\max D_i))\). A tuple of \(E\)-linear readings induces a quotient of \(P/OM\) and obeys the same bounds.

To see the assertion at \(p\), write \(A\) in the basis of evaluations at all \(n\) primitive \(2n\)-th roots. Up to the invertible factor \(1/n\), entries of its transformed rows are the evaluations of the physical normal polynomials at the reciprocal roots. Some \(k\)-column minor \(\Delta\) is nonzero over \(K\), and Hadamard gives \(|\sigma\Delta|\le C\) for every complex embedding. The Galois group acts regularly on the columns. For any set \(J\) of at most \(b+1\) columns, at most \((b+1)k\) of the \(n\) translates of the chosen column set meet \(J\). If the complementary columns had rank less than \(k\) modulo the native place, every other translate of \(\Delta\) would vanish at this place. They give distinct prime ideals over \(p\) dividing \(\Delta\). This contradicts the displayed bound on its integer norm. Hence the reduction of \(N\) surjects onto **any** such set of evaluation coordinates. Reduction of the integral kernel is valid because \(A\) has full row rank modulo \(p\).

Each \(O\)-block at \(p\) consists of \(b\) evaluation coordinates. Prescribe these and the native coordinate simultaneously, with its value fixed to zero. This realizes the complete native image in every block using \(M\). The same argument without the native requirement shows \(ON\) is full at \(p\), by reduction modulo \(p\) and Nakayama's lemma. Since \(pN\subset M\), \(OM\) contains \(pR\) locally. Chinese remaindering over the \(O\)-blocks now gives \(OM\otimes\mathbb Z_p=P\otimes\mathbb Z_p\). At every prime \(\ell\ne p\), the inclusions \(pN\subset M\subset N\) give \(OM\otimes\mathbb Z_\ell=ON\otimes\mathbb Z_\ell\). Thus \([P:OM]\) divides the full integral index \([R:ON]\).

For the global bound, \(N\) is the primitive orthogonal lattice to the row space, so its covolume is the covolume of the primitive integral row lattice, at most \(D\) by complementary minors. Its rational span has codimension \(k<[E:\mathbb Q]\), hence its \(E\)-span is all of \(K\). Using a nonsingular \(k\)-column minor of \(A\), the usual free-coordinate solutions by Cramer's rule span \(N\) over \(\mathbb Q\) and have norms at most \(\sqrt{k+1}\,D\). The integral elements \(\operatorname{Tr}_{K/E}X^j\) span \(E\) over \(\mathbb Q\) and multiply with operator norm at most \(b\) in the physical Euclidean metric. Thus at most \(k\) such trace multiples of the free-coordinate solutions complete \(N\) to a full-rank sublattice of \(ON\). Each increases its covolume by a factor at most \(b\sqrt{k+1}D\).

For \(E=F\), the isometries \(Y^j\) span \(F\). As long as the accumulated rational span is proper, some original rotated copy \(Y^jN\) lies outside it because their total rational span is \(K\). Its addition raises the rank by at least one. The initial rank is \(n-k\), so at most \(k\) additions suffice. For integral sublattices \(L,L'\), \(\det(L+L')\det(L\cap L')\le\det L\det L'\) in Euclidean covolumes. Indeed put \(U=\operatorname{span}L\), \(J=L'\cap U\). The index of \(L\) in \((L+L')\cap U\) is \([J:L\cap L']\). The projection of \(L'\) onto \(U^\perp\) has covolume at most \(\det L'/\det J\), by projecting first off \(\operatorname{span}J\) and then contracting volume. Multiplying the two factors proves the inequality. Every integral lattice has covolume at least one, so each rotation increases covolume by a factor at most \(D\).

## Replay

At \(n=16,p=65537,\omega=2\), use the two full-support normals \(A_{1j}=1\), \(A_{2j}=(-1)^j\). They meet the strict Fourier bound with \(C=512\). Their rational kernel enforces zero sums on the two parities, and \(SN=(1-Y)R\) has index four. Starting from an integral basis of \(P\), the replay forms the two exact integer kernels and the span of their rotations. Independent integral row operations give \([R:SM]=262148=4p\). The surviving index is dyadic.

Run `python3 experiments/native_move_trace_saturation.py`. Direct modular row reduction checked every one of the 225 two-parity supports at \(n=8,p=17\). At \(n=64,p=67073,\omega=1266\) the replay verifies that the native word \(-1-X^{18}-X^{41}+X^{44}\) has energy four and exhausts the lower grades. Two independent translations to rotated minima leave 52 free coordinates. Six such translations leave 36. Both joint modules have normalized index one. At the same prime, eight free sites in two prescribed lanes modulo 16 yield seven additional independent native-prime checks. This last calculation illustrates the positive branch of the module test. The fixed support is supplied for that example.
