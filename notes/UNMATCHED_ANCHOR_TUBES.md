# Pricing perturbations of foreign anchors without a prescribed syndrome ratio

In the native cyclotomic ideal \(P=(p,X-\omega)\), use the ordinary squared coefficient norm \(q\). Take \(F=\mathbf Q(Y)\), \(Y=X^{n/d}\), of dyadic degree \(d\). Supply \(r\) integral, \(F\)-independent anchors \(a_s\), an integral word cap \(B\), and a joint edit budget \(E\ge0\). Consider *all* integral trials \(x_s=a_s+\delta_s\) with \(\sum_s q(\delta_s)\le E\). The following pricer needs no prescribed ratio of the anchor or trial syndromes and does not construct all trial tuples. Its first statement uses a necessary angular condition. In a scaled orthogonal family over the rationals or Gaussian rationals the angular condition is also sufficient, and the pricer optimizes exactly over the integral edit planes.

## A necessary angular bound and native readout

Stack the physical coefficient columns of \(Y^j a_s\), \(0\le j<d\), into the \(n\)-by-\(k\) real matrix \(A\), where \(k=rd\). Let \(W=\operatorname{im} A\) and \(\sigma>0\) be its smallest singular value. The rotations of \(Y\) are signed permutations, so the corresponding trial matrix \(X_0\) satisfies \(\|X_0-A\|_{\mathrm{op}}^2\le \|X_0-A\|_F^2\le dE\). For every word \(f\) in the trial plane,
\[
       q(f_\perp)\le \rho\,q(f),\qquad
       f_\perp=f-\operatorname{proj}_W f,\qquad
       \rho=\min(1,dE/\sigma^2).
\]
Indeed if \(\sqrt{dE}<\sigma\), the two matrices have the same full column rank. Every unit vector \(Ac\) in \(W\) has \(\|c\|\le1/\sigma\), so its distance to \(\operatorname{im}X_0\) is at most \(\sqrt{dE}/\sigma\). The largest sine of the principal angles is symmetric: for orthonormal basis matrices \(U,V\) of the two spaces, the two squared cosines at the minimum are the least eigenvalues of \((U^tV)(V^tU)\) and \((V^tU)(U^tV)\), hence equal. The other case uses \(q(f_\perp)\le q(f)\). This proof requires independence of the original anchors. Discarding a dependent anchor can change the perturbed family.

A certified rational lower bound on \(\sigma^2\) suffices. For instance dyadic bisection on the rational test \(A^tA-sI\succeq0\) gives a lower bound within a factor two in polynomial bit time; determinant and trace bound its positive starting scale. Use the resulting rational \(\rho\) and put \(T=B\rho\). The following deterministic enumeration lists every nonzero native word in the indicated cone through \(B\).

* Orthogonalize the written columns rationally to \(v_1,\ldots,v_k\). Choose dyadic \(s_i\in[\|v_i\|,2\|v_i\|)\), and put \(h=\lceil\sqrt k\rceil\). Form centers \(w=\sum_i j_i v_i/(h s_i)\) with \(|j_i|\le\lceil2h\sqrt B\rceil+1\). The projection of any affordable word is within distance \(1/2\) of a center, by orthogonality and rounding its coordinates on that grid.
* Round the chosen center coordinatewise to \(w_0\in\mathbf Z^n\). For a word whose projection it approximates, \(q(f-w)\le T+1/4\). In a coordinate where the integer \(f-w_0\) has magnitude \(t\ge1\), the distance to \(w\) is at least \(t-1/2\) and \(t\le4(t-1/2)^2\). Consequently \(\|f-w_0\|_1\le4T+1\). Enumerate signed unit steps through this bound. Check exact cap, cone inequality, nonzero condition and original evaluation on every proposed word.

The cost is at most
\[
 (1+O(\sqrt{kB}))^k (2n+1)^{\lfloor4T+1\rfloor}\operatorname{poly}(S),
\]
where \(S\) includes the bit heights of the anchors, budgets and native check. Thus binary-height edits can be handled at polylogarithmic \(T,k,\log(2+B)\). If the catalogue is empty, no affordable vector on any of these trial planes is native. If some plane contains a global minimum, the smallest reported word is a global minimum. For general anchors proposed words belong to the enclosing cone and their membership in a particular trial plane needs a separate test. The search already verifies their membership in the original native lattice.

## An exact union of integral planes with two or three foreign anchors

Take \(F=\mathbf Q\) or \(F=\mathbf Q(i)\), with its power basis and the ordinary real or complex Euclidean norm. In the Gaussian case the coefficients are \(f_j+if_{j+n/2}\). Write \(\langle v,w\rangle=\sum_j\bar v_j w_j\). Supply mutually orthogonal integral columns \(u_s\) of the same squared length \(C>0\). For a positive integer \(B\), choose a common multiple \(L\) of all integers from 1 through \(CB\), and use anchors \(a_s=L u_s\). The least common multiple is computable in polynomial time in the *numerical* \(CB\), with \(O(CB\log(2CB))\) bits. Alternatively any suitably divisible scale supplied by the input works. The theorem permits any number of columns with the stated orthogonality.

For \(0\le E<CL^2\), a physical integral word \(0<q(f)\le B\) lies on at least one edited plane if and only if
\[
                    \frac{q(f_\perp)}{q(f)}\le\frac{E}{CL^2}.
\]
For necessity, repeat the principal-angle proof directly in the real or complex Hilbert space with columns \(Lu_s\). Its smallest singular value is \(\sqrt C L\); its Frobenius perturbation norm is at most \(\sqrt E\), including for Gaussian edits. This removes the redundant real-rotation factor \(d\).

For sufficiency put \(e=q(f)\), \(k_s=\langle u_s,f\rangle\) and \(K=\sum_s|k_s|^2\). Then \(q(\operatorname{proj}_W f)=K/C\). The assumed inequality forces \(0<K\le Ce\), and both \(e\) and \(K\) are positive rational integers, also for Gaussian coefficients. With \(z=\sum_s k_s u_s\), form the integral trial columns
\[
       x_s=L u_s-\frac{L}{K}\bar k_s z+\frac{L}{e}\bar k_s f .
\]
Their \(k_s\)-weighted sum is \(LKf/e\). Their aggregate squared edit cost is exactly
\[
   L^2 K\,q(f/e-z/K)
       = L^2(C-K/e)=CL^2 q(f_\perp)/e,
\]
using \(q(z)=CK\) and \(\langle z,f\rangle=K\). They preserve the directions in the old plane orthogonal to \(z\) and replace its remaining direction by \(f\). The sufficiency formula constructs actual witnesses *after* a physical answer has been priced. It also gives their actual syndromes, with no predetermined pairwise projective relation required. If one wants all trial endpoints nonnative, verifying these constructed residues supplies a sufficient witness; the exact union equivalence itself allows all integral edits.

For these scaled directions there is an alternative exact implementation when \(C\) has a modest numerical value. Enumerate the integral \(k_s\), or their real and imaginary parts, with each component of magnitude at most \(\sqrt{CB}\). For one reading, the cone gives
\[
      e\le \min\{B,\lfloor K/(C(1-E/(CL^2)))\rfloor\}.
\]
The projection is known rationally. Enumerate the integral physical digits in the resulting residual ball about that projection, then check the readings and the retained original prime equation. The grid construction above gives a height-independent alternative when its intrinsic tube parameter is small.

## Native checks

The [dependency-free replay](../code/experiments/unmatched_anchor_tubes.py) uses the first three Walsh directions \(u_i(j)=(-1)^{\operatorname{popcount}(i\mathbin\& j)}\) with \(i=0,1,2\), a single relative edit budget and no supplied target vector. The caps, direction choice and relative budgets were selected on previously studied fixtures. The decoder uses the cap and input prime and performs a fresh search before any integral edits are constructed. A separate enumeration of the full coefficient ball checks that the reported catalogue is the complete native cone and verifies each first shell. All original anchor evaluations are nonzero.

| Field and native input | Budget \(E/(CL^2)\) | Best squared sine at three arms | Best at any two of those arms | Native first shell |
|---|---:|---:|---:|---:|
| Rational, \(n=8,p=337,\omega=191\) | \(1/4\) | \(1/4\) | \(1/3\) | 6 |
| Rational, \(n=8,p=97,\omega=8\) | \(1/4\) | \(1/4\) | \(3/8\) | 4 |
| Gaussian, \(n=8,p=337,\omega=191\) | \(1/12\) | \(1/12\) | \(1/6\) | 6 |

The squared sines are minimized over every actual shortest word. The unedited triple and all three edited two-arm families miss every minimum within the trial budgets. At 337 the rational decoder visited 33,140 physical prefix states and returned two opposite minimum words through a 139-bit edit budget. For \((0,-1,0,0,0,-2,1,0)\) the three constructed foreign syndromes are \((323,120,127)\). At 97 the 96-bit budget cost 7,358 prefix states and returned two minimum words; one witnessing triple has foreign syndromes \((87,52,25)\). The Gaussian decoder visited 258,532 prefix states and returned four words. For the minimum \((0,-2,1,0,0,1,0,0)\), coefficient weights proportional to \((-1+i,3-i,-3+i)\) combine the three constructed foreign syndromes \((235,120,242)\). The replay checks the nonreal scalar reconstruction, exact joint integral edits and original evaluation of each trial column. These comparisons concern the specified directions; they give no lower bound on the worst-case angle between a minimum and a small-dimensional subspace acquired from an arbitrary prime.
