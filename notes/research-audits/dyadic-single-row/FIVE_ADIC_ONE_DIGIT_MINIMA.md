# Exact minima along the two primes above five

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\) with \(n\ge2\) dyadic, \(i=\zeta_{2n}^{n/2}\), \(\pi=2+i\), and \(\bar\pi=2-i\). The powers \(1,\zeta,\ldots,\zeta^{n/2-1}\) are an orthonormal Gaussian basis for the ordinary squared coefficient norm \(q_0\). The two primes \(\pi R,\bar\pi R\) have residue degree \(n/2\). Fix a dyadic \(Q\ge2\) and the reference lattice \(L_0=\{(x,y):y=x\bmod QR\}\). In the physical coordinates of \(L_0\), let \(C_{j,k}\) impose
\[
 a_+x+b_+y=0\bmod\pi^jR,\qquad a_-x+b_-y=0\bmod\bar\pi^kR.
\]
Each positive-precision normal has a unit entry at its prime. Take compatible truncations when the levels vary. This includes the two-track [fixed-five transport](FIXED_FIVE_UNITARY_TRANSPORT.md), since its reference basis is invertible at five. In that application the minimum at full precision must be divided by the squared similarity factor to recover the original grade.

## The diagonal and all its translates

Put \(j_+=j,\ j_-=k,\ p_+=\pi,\ p_-=\bar\pi\). Compute
\[
 t_\pm=\min(j_\pm,v_{p_\pm}(a_\pm+b_\pm)),\qquad
 D=\pi^{j-t_+}\bar\pi^{k-t_-},\qquad h=\pi^{t_+}\bar\pi^{t_-}.
\]
A zero precision gives \(t_\pm=0\). A zero sum has infinite valuation. The diagonal words are precisely \((Dx,Dx)\) for \(x\in R\). Their least nonzero grade is \(B_{\rm diag}=2|D|^2\). Any off-diagonal word has \(y-x\in QR\setminus\{0\}\), so its grade is at least \(Q^2/2\). Thus \(4|D|^2\le Q^2\) certifies a global minimum on the diagonal. Strict inequality puts the full first shell there. In particular every level with \(4\cdot5^{j+k}\le Q^2\) has a polynomial-bit solution, regardless of the normals.

For the full search write \(y=x+Qu\). At one prime the equation becomes \((a+b)x=-Qbu\bmod p^{j_p}\). When \(t_p>0\), primitivity of the normal makes \(b\) a unit. Therefore solvability is exactly \(p^{t_p}\mid u\), including when \(t_p=j_p\); for \(t_p=0\) it is automatic. A solvable equation specifies one class of \(x\bmod p^{j_p-t_p}\). The simultaneous feasible differences are consequently \(u=hz\) with \(z\in R\), and the allowed first arms form a single translate \(x_0+DR\). These ideals and a representative are computable by integral Hermite normal form or local division and CRT at polynomial written cost.

The physical grade is
\[
            2q_0(x+Qu/2)+(Q^2/2)q_0(u).
\]
For \(u\ne0\), coefficientwise Gaussian rounding of \((-Qu/2-x_0)/D\) gives an exact minimizer on the entire fiber. Either choice at a tie gives a minimizer. All ties can be produced by taking the product of the nearest Gaussian-coordinate choices. For \(u=0\) use the nonzero diagonal minimum. Given any checked incumbent \(B\), including \(B_{\rm diag}\), it suffices to enumerate
\[
                  q_0(z)\le K=\left\lfloor\frac{2B}{Q^2|h|^2}\right\rfloor .
\]
Every such integer coefficient vector is a sum of at most \(K\) signed coordinate units. Enumerating their sparse representations, pricing each fiber, and retaining the least nonzero cost takes \((2n+1)^{O(1+K)}\operatorname{poly}(\text{written bits})\), including unsuccessful candidates. This gives strict quasipolynomial work when \(K=O(\log n)\). Alternatively double a cap from one and stop at the first nonempty nonzero ball, then minimize over it. This final cap is below twice the true minimum except for the harmless starting endpoint. The completion is polynomial at *every* precision because the diagonal period is a Gaussian scalar ideal. [Earlier determinant-fiber search](GAUSSIAN_EXTERIOR_FIBER_SEARCH.md)

## Two exact one-prime transitions

Incrementing \(j\) gives \(\mu(C_{j,k})\le\mu(C_{j+1,k})\le5\mu(C_{j,k})\), since \(\pi C_{j,k}\subseteq C_{j+1,k}\) and multiplication by \(\pi\) scales squared lengths by five. The analogous statement uses \(\bar\pi\) at the other prime.

Both examples use an actual special unitary \(V=A/5\), with
\[
                         A=\begin{pmatrix}-3&4\\-4&-3\end{pmatrix}.
\]
Its minimal common denominator is five. Modulo \(25\), the image of \(A\) has slope \(4/3\), as its first entry is invertible and its determinant is \(25\). Modulo \(\pi^2\), \(i=18=4/3\bmod25\) under the Gaussian residue identification. Modulo \(\bar\pi^2\), \(-i=18\). The two conditions are thus \(y=ix\bmod\pi^j\) and \(y=-ix\bmod\bar\pi^k\) for \(0\le j,k\le2\). All calculations separate in the Gaussian coefficient basis, so a first word occupies one Gaussian site; it suffices to compute in \(\mathbb Z[i]\).

* At \(Q=4\) keep \(k=0\) and increase \(j\) from zero to two. Write \(z=(x+y)/2,\ u=(y-x)/4\); these are arbitrary Gaussian integers before imposing the odd prime. The grade is \(2|z|^2+8|u|^2\), and \(z=-2iu\bmod\pi^j\). The minimum at \(j=0\) is two. At \(j=1\) the diagonal (\(u=0\)) costs at least ten. For a Gaussian unit \(u\), the congruence is \(z=-u\bmod\pi\), with unique nearest representative \(-u\), since \(|\pi|>2\). A nonzero nonunit \(u\) costs at least sixteen. Hence the full minimum is ten, attained on the diagonal and on the line of \((-3,1)\). At \(j=2\) the diagonal costs fifty. For unit \(u\) the unique nearest representative is \(-2iu\), since \(|\pi^2|=5>4\). A nonunit with \(|u|^2=2\) cannot tie at sixteen: equality would require \(z=0\), hence \(\pi^2\mid u\). The minimum is sixteen and its line is \(y=ix\). Both former winning lines now have minimum fifty. On the line \((-3,1)R\) the residual \(1+3i\) has exact \(\pi\)-valuation one, so a further factor of \(\pi\) is required.
* At \(Q=16\) keep \(j=2\) and raise \(k\) from zero to one. Now \(u=(y-x)/16,\ z=(x+y)/2\), with grade \(128|u|^2+2|z|^2\). One needs \(z=-8iu\bmod\pi^2\), and at the new level also \(z=8iu\bmod\bar\pi\). Before the increment only the diagonal attains the minimum fifty. Afterwards the diagonal costs at least \(250\), and a nonzero nonunit \(u\) costs at least \(256\). By rotation normalize a unit \(u\) to one. CRT gives exactly \(z=6\bmod5\pi\). The nearest representative is six, since \(6/(10+5i)=0.48-0.24i\) lies strictly inside the Gaussian rounding square. Thus the new minimum is \(200\), attained by \((-2,14)\) and its rotations. This word also satisfies the final \(\bar\pi^2\) constraint. The source slope mapped to the reference by \(V\) is \(H=-1/7=9\bmod16\). Its squared minimum is eight, as also follows by dividing \(200\) by \(25\). Here the fiber search at \((2,1)\) has \(K=1\) from the checked diagonal cap.

The first transition at \(Q=4\) attains the factor five. The later transitions in both examples require a new field line even if all former shortest lines and their scalar multiples are available. These calculations concern the supplied gate and particular level schedule. They leave open other ways of acquiring a winning line.

## One affine price for the discarded part

For a single positive increment the residue of the old normal divided by its old prime power defines \(\chi:C_{\rm old}\to R/pR\), with kernel \(C_{\rm new}\). Use any lift of the compatible normal at the new precision to define this map. It is onto: the local old lattice permits every last digit by primitivity, and the other prime and the dyadic graph impose coprime conditions. Fix a nonzero \(\mathbb F_5\)-linear functional \(\lambda\) on the residue field. For each \(c\ne0\), the elements \(\zeta^j c\), \(0\le j<n/2\), are a field basis. One has a nonzero \(\lambda\)-reading, and the Gaussian units \(\{\pm1,\pm i\}\) realize all nonzero scalars modulo \(p\). These rotations preserve the old lattice and the physical grade. It follows that
\[
      \min_{w\in C_{\rm old}\setminus C_{\rm new}}q(w)
        =\min_{w\in C_{\rm old}:\ \lambda(\chi(w))=1}q(w).
\]
The right side is one ordinary affine closest-vector price in an index-five sublattice. Its direction is stable under \(i\). For residue degree greater than one it fails \(R\)-stability, since \(\ker\lambda\) is a nonzero proper subspace of the irreducible residue field module. The formula prices the complement and gives no fixed-rank solution of the retained kernel by itself.
