# A square dual orbit frame with a polynomial energy counter

Let \(L\) be a full lattice with positive rational Gram matrix \(G\) in a written integer basis. Suppose \(J\) is an integral isometry, \(J^n=-I\), and its rational representation consists of \(r\) copies of the dyadic field \(K=\mathbb Q[X]/(X^n+1)\). Set \(d=rn\). Write \(q(x)=x^tGx\) and let \(\mu\) be the least nonzero energy. We construct **exactly \(r\) integral dual rows**, whose \(n\) signed rotations each give a square rationally invertible reading matrix \(A\). The output includes a positive dyadic rational \(\sigma\) with
\[
       \frac{9}{16}\sigma^2G\preceq A^t A\preceq
       \frac{25}{16}\sigma^2G,\qquad \sigma\sqrt U\le 8 d^{5/2}\Phi_d^2 .
\]
Here \(U\) is the input-derived feasible incumbent below and \(\Phi_d=O(d)\) is the released independent-vector approximation factor for fixed ring rank. This supplies a bounded **integer** sum of reading squares even when \(G\) has large bit height. The earlier Gaussian construction provides a highly redundant orbit frame with a probabilistic spectral guarantee. Squareness here gives a unique rational physical inverse for every full array. [Gaussian orbit frame](GAUSSIAN_ORBIT_FRAME.md) · [Scope of the module algorithms](PUBLISHED_BOUNDARY.md)

## Short dual rows and a continuous model

Use the independent-vector algorithm on \(L\) and its dual. It gives an incumbent \(\mu\le U\le\Phi_d^2\mu\) and \(d\) independent integral covectors \(v_i\) of dual norm at most \(\Phi_d\lambda_d(L^*)\). Set \(b=\max_i\|v_i\|_{G^{-1}}\). The Euclidean transference inequality \(\sqrt\mu\,\lambda_d(L^*)\le d\) yields \(b\sqrt U\le d\Phi_d^2\). The covectors can generate a proper finite-index sublattice. Their rational basis is enough for rounding. Matrix heights and the approximation guarantee here have the same requirements as in the original prefix algorithm. [Independent vectors and transference in the prefix construction](TRANSLATED_PREFIX_PREPARATION.md#paying-for-every-attempted-comparison-on-the-module-input)

First find any rational orbit basis of the dual. Scan rational coordinate rows, adjoining the entire orbit of each row outside the current invariant span. Each addition raises rational dimension by \(n\), since a nonzero vector in a quotient of \(K\)-spaces has a free one-dimensional \(K\)-span. Let \(C\) have those \(r\) sets of \(n\) rows in orbit order. Under the dual action, realized on row coordinates by right multiplication by \(J^{-1}\), we have \(CJ^{-1}=J_0 C\) for a block signed permutation \(J_0\). The positive matrix
\[
                           H=C G^{-1}C^t
\]
satisfies \(J_0HJ_0^t=H\), so every rational function of \(H\) commutes with \(J_0\) wherever it is defined. The ideal model \(H^{-1/2}C\) has orthonormal rows in the dual metric and consists of precisely \(r\) orbits.

## Rational spectral approximation

Compute \(l=1/\|H^{-1}\|_\infty\) and \(u=\|H\|_\infty\) with the maximum absolute row-sum norm. All eigenvalues lie in \([l,u]\). Set \(\eta=1/64\). Choose dyadic powers at the two ends, the largest \(t_0\le\eta\sqrt l\) and the smallest \(t_N\ge\sqrt u/\eta\), by squared rational comparisons. Divide each intervening dyadic octave into 64 equal intervals. Successive endpoints satisfy \(t_{j+1}/t_j\le1+\eta\). Compute exactly
\[
           T=\sum_{j=0}^{N-1}(t_{j+1}-t_j)(H+t_j^2 I)^{-1}.
\]
For \(\lambda\in[l,u]\), the corresponding Riemann sum dominates the integral of \((\lambda+t^2)^{-1}\) over \([t_0,t_N]\). On each interval it is at most \((1+\eta)^2\) times the integral. The two omitted integrals are bounded by \(t_0/\lambda\) and \(1/t_N\), hence sum to at most \(2\eta/\sqrt\lambda\). The whole positive-axis integral is \(\pi/(2\sqrt\lambda)\). Thus
\[
          \frac\pi2-2\eta\le\sqrt\lambda\,T(\lambda)
               \le(1+\eta)^2\frac\pi2 .
\]
With \(V=(2/3)TC\), the singular values of \(VG^{-1/2}\) lie in \((0.97,1.09)\), using \(3<\pi<22/7\) only to verify those constants. \(V\) still has exactly the orbit structure of \(C\). No eigenbasis or evaluation of \(\pi\) is used by the construction.

## Integer rounding and certification

Choose the least dyadic power \(\sigma\ge4d^{3/2}b\); negative powers are permitted. For each of the \(r\) generating rows of \(\sigma V\), express it in the rational basis \(v_1,\ldots,v_d\), round its coefficients to nearest integers, and take that integer combination as the new generator. The dual-norm error of each generator is at most \(db/2\). All of its rotations have the same error norm. Consequently the Frobenius norm of \((A-\sigma V)G^{-1/2}\) is at most \(d^{3/2}b/2\le\sigma/8\). The operator norm satisfies the same bound. Applying the triangle and reverse triangle inequalities to each unit vector puts the singular values of \(AG^{-1/2}\) in \((3\sigma/4,5\sigma/4)\). This proves the stated inequalities and exact rational invertibility. The upper estimate \(\sigma<8d^{3/2}b\) gives the claimed numerical scale bound.

The two displayed Loewner inequalities are **exact rational output certificates**. They may be checked by positive-definiteness tests using the strict margins. Trial smaller dyadic scales or other integral roundings are also valid whenever those certificates pass and the numerical scale is within the prescribed bound. For any \(B\le U\) use the additive score cap
\[
                           M_B=\left\lfloor25\sigma^2 B/16\right\rfloor .
\]
All true words of energy at most \(B\) pass. For any integer reading array \(y\) with \(\|y\|^2\le M_B\), its unique rational inverse \(x=A^{-1}y\) has \(q(x)\le25B/9\). Integral membership in \(L\) is a separate exact image test. The score counter has \(M_B+1=\operatorname{poly}(d)\) states, independently of the numerical energy height. It can be included in the signed-walk graph before identifying diamonds or computing its physical index. [Signed walk and membership correction](RECTANGULAR_PREFIX_OVERFLOW.md)

## Bit cost and finite checks

All orbit-basis ranks, matrix entries and endpoints have polynomial bit length in the original input and the independent-vector outputs. For example \(J^{-1}=-J^{n-1}\) and all powers through \(n\) have polynomial bit height by matrix multiplication bounds. Rational inversion has polynomial bit growth by the minor bounds. The quadrature takes \(N=O(1+\log(u/l))\) rational matrix inversions with the absolute constant 64 in the subdivision. Each summand has polynomial bit height, and the sum has at most the sum of their denominator bit lengths plus polynomial overhead. Dual coefficient rounding, orbit formation, certification and scale selection use polynomial bit cost. The released fixed-rank lattice calls carry their quasipolynomial cost.

The executable uses the original physical coefficient metric, an LLL-acquired prime-dependent orbit row for \(C\), and exact LLL followed by nearest-plane on the scaled native dual. For this replay it rounds rational quadrature terms onto a common fine dyadic grid and tries scales from \(1/16\) upward. It independently tests both spectral bounds on the seed approximation and the two final rational matrix inequalities on the rounded frame. It also computes the full image exponent as the least common denominator of the inverse of the integral image basis. [Executable replay](experiments/rational_tight_orbit_frame.py)

| Native input | Rational resolvent solves | Dyadic scale trials | Accepted \(\sigma\) | Score cap | Full image exponent |
|---|---:|---:|---:|---:|---:|
| \(n=8,p=3217,\omega=279,B=12\) | 960 | 6 | 2 | 75 | 1,946,114 |
| \(n=16,p=1153,\omega=194,B=4\) | 960 | 7 | 4 | 100 | 4,223,691,213,442 |

The small score counter is unconditional for the stated fixed-rank invariant metric. These two exponents illustrate the separate cost of turning formal diamond differences into native words. The realized difference subgroup and its individual element orders can be smaller than the full image exponent.
