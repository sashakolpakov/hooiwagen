# Continuous tensor sectors on integral unimodular ideals

Alexander Kolpakov

On canonical unitary ideals with linear squared minimum, the continuous inequalities from all integral injective endomorphisms and all translation comparisons admit exponentially many separated tensor images at the exact minimum grade. Their embedding magnitudes can all have large geometric mean. A disjunction on two original readings removes the explicit positive-definite examples. A separate packing lies in the convex hull of an actual orbit of shortest words and applies to all common linear cuts. [Source Gram and rotation sectors](TENSOR_TUBE_CERTIFICATES_FROM_THE_ORIGINAL_GRAM.md)

Let \(n\) be a sufficiently large dyadic degree, \(K=\mathbb Q(\zeta_{2n})\), and \(L=I\) a fractional ideal with \(I\bar I=R=\mathbb Z[\zeta_{2n}]\) in the canonical coefficient metric. Then \(L=L^\#\) is integral unimodular. Take \(\kappa n\le\mu=\mu(L)\le n\) with fixed \(\kappa>0\). Such ideals exist in arbitrarily large degree. Use ordinary real orthonormal coordinates. The tensor map \(\Phi(xx^t)=x\,\tau x\), with \(\tau(\zeta)=\zeta^5\), has target ideal \(J=I\,\tau I\) of norm one and first squared normalized determinant one. [Canonical classes and minima](../../IDEAL_CLASS_MINIMUM.md) · [Two-factor tensor metric](GALOIS_TENSOR_READOUT_WITHOUT_NORM_ALLOCATIONS.md)

## A trace gap for integral endomorphisms

For an injective integral \(T:L\to L\), write \(k=\operatorname{tr}(T^*T)-n\ge0\). A nonisometry satisfies \(4k(k+1)\ge\mu^2/n\). Indeed, \(S=T^*T-1\) is a nonzero integral endomorphism by self-duality. For any nonzero integral endomorphism \(S\) of rank \(h\), put \(U=L\cap\operatorname{im}S\), \(V=L^\#\cap(\ker S)^\perp\). Projection of \(L\) to \((\ker S)^\perp\) is \(V^\#\) in that subspace. Thus the product of the nonzero singular values of \(S\) is \([U:SL]\det(U)\det(V)\), with determinants denoting Euclidean covolumes. Both sections have squared minimum at least \(\mu\). With the ordinary Hermite constant \(\gamma_h\le h\), AM–GM gives
\[
              \|S\|_{\rm HS}^2\ge h(\mu/\gamma_h)^2\ge\mu^2/n .
\]
If \(\lambda_i\) are the eigenvalues of \(T^*T\), their product is at least one, so \(\sum_i(\lambda_i-1-\log\lambda_i)\le k\). Integration gives \(t-1-\log t\ge(t-1)^2/(2\max(1,t))\) for \(t>0\), hence \(\max_i\lambda_i\le2(k+1)\). Summing yields \(\|S\|_{\rm HS}^2=\sum_i(\lambda_i-1)^2\le4k(k+1)\).

In fact \(k\ge\mu/11\). On the \(h\) indices with \(\lambda_i\ne1\), the product of the \(\lambda_i-1\) is a nonzero integer up to sign, by the characteristic polynomial of \(S\) on \(L\). Write \(f(t)=t-1-\log t\). The preceding inequality, the product bound and \(\sum_{\lambda_i\ne1}\lambda_i=h+k\) give
\[
   \frac{k}{h}\ \ge\ \operatorname{GM}_{\lambda_i\ne1} f(\lambda_i)
     \ \ge\ \frac{1}{2\operatorname{GM}_{\lambda_i\ne1}\max(1,\lambda_i)}
     \ \ge\ \frac{1}{2(2+k/h)} .
\]
This implies \(h<5k\). Apply AM–GM to the singular values themselves in the same covolume formula to get \(\sum_i|\lambda_i-1|\ge h\mu/\gamma_h\ge\mu\). Their sum is also at most \(k+2h\), because the sum of the negative deviations in absolute value is at most \(h\). This proves the linear trace gap.

## Separated tensor images

Take an integer \(8\le b\le\kappa^2 n/32\), allowing \(b=8\) for all sufficiently large \(n\). Put \(c=(\mu-b)/n\). For every physical real unit vector \(w\) form \(U_w=c\,1+b\,ww^t\). It is positive definite with trace \(\mu\), so it satisfies all positive semidefinite direction tests, the ordinary coordinate bounds for a cap \(B\ge\mu\), and any valid cost lower bound. Every injective integral \(T\) has \(\operatorname{tr}((T^*T-1)U_w)\ge0\). Isometries give zero, and otherwise the trace is at least \(ck-b\), nonnegative since \(c\ge\mu/(2n)\) and \(k\ge\mu/11\). For every \(0\ne v\in L\), \(4v^tU_wv\le4(c+b)\|v\|^2\le\|v\|^4\), since \(4(c+b)\le\mu\) for large \(n\). This covers every ordinary translation comparison.

The identity operator is invariant under a root rotation. Equivariance makes \(\Phi(1)\) invariant under scalar multiplication by \(\zeta^6\), which has no nonzero fixed vector, so \(\Phi(1)=0\). Take \(d=n/2\) complex embeddings in one \(\tau\)-cycle, representing conjugate pairs. The physical norm squared is \(d^{-1}\sum_i|w_i|^2\). Set \(w_i\) independently to \(1\) or \(-1\) and extend by complex conjugation. Then \(\Phi(U_w)_i=b w_i w_{i+1}\). As \(w\) varies these signs range over exactly the even-parity sign vectors, since the cycle product is one and any such vector reconstructs the successive \(w_i\).

A greedy Hamming packing of the even sign vectors has \(\exp(\Omega(d))\) members at mutual distance at least \(d/4\): a ball of radius \(\lfloor d/4\rfloor\) has at most \(2^{H_2(1/4)d}\) elements, where \(H_2\) is binary entropy. The corresponding tensor images have length \(b\) and mutual Euclidean distance at least \(b\). Every embedding magnitude is \(b\), so the mean-absolute and geometric-mean tests both pass, including \(\prod_i|\Phi(U_w)_i|^2=b^n\ge NJ=1\). Integrality in \(J\) remains an additional condition.

Fix \(0<\rho<1\). For a tube of radius \(\rho\) around an affine \(t\)-plane, orthogonal projections of its covered points have mutual distance at least \(\sqrt{b^2-4\rho^2}\). Their projections lie within \(b\) of the plane point closest to the origin. Ball packing in the plane therefore bounds the count by \((1+2b/\sqrt{b^2-4\rho^2})^t\), also valid at \(t=0\). Allow arbitrary anchors and closed sectors as in the source certificate. Every root rotation of \(U_w\) still satisfies all source cuts, so some rotation lies in a nearest-anchor sector. Covering every surviving sector by a bank of tubes would cover the original packing by all root rotations of that bank. This adds a factor at most \(2n\). For \(2^{O(\log^2 n)}\) tubes of dimension \(O(\log n)\), the resulting bound is \(2^{O(\log^2 n)}\), below the packing size. A cost cutoff strictly above \(\mu\) cannot remove these points. An actual incumbent equal to \(\mu\) may of course already settle a one-witness search.

## Even the convex hull of an actual first orbit can be wide

There are canonical unitary ideals as above for which every \(0\ne x\in I\) also has \(|N_K x|>n^{n/10}\). Indeed \((x)I^{-1}\) is an integral ideal of norm \(|N_K x|\) determining \([I]\). The number of ideals of norm at most \(X\) is at most \(X^2\zeta_K(2)\le X^2\zeta(2)^n\) by the Euler product. At \(X=n^{n/10}\) this excludes at most a fraction \(n^{-n/20}\exp(O(n))\) of the \(n^{n/4}\exp(-O(n))\) canonical unitary classes. The linear minimum condition holds on a proportion tending to one. [Class and minimum estimates](../../IDEAL_CLASS_MINIMUM.md)

Fix any first word \(x_0\) in one such ideal, set \(Y_0=x_0\tau x_0\), and put \(s=\lfloor n^{1/6}\rfloor\). The first \(d=n/2\) powers of \(\zeta^6\) are linearly independent over \(\mathbb Q\): \(\zeta^6\) has order \(n\) and field degree \(d\). For each \(s\)-element subset \(A\) of their indices, average the ordinary first-word squares of \(\zeta^j x_0\) over \(j\in A\). The resulting tensor image is
\[
                      y_A=\frac{Y_0}{s}\sum_{j\in A}\zeta^{6j}.
\]
The root sum and every difference of two distinct such sums are nonzero algebraic integers. Their geometric mean magnitude is at least one. Hence \(\operatorname{GM}|y_A|>n^{1/5}/s\), and the distance between any two distinct \(y_A\) is at least \(\operatorname{GM}|y_A-y_{A'}|>n^{1/5}/s>4\) for large \(n\). The common upper bound on their lengths is \(\sqrt n\,\mu\le n^{3/2}\), by convexity and the mixed-product bound. There are \(\binom{d}{s}=\exp(\Omega(n^{1/6}\log n))\) such images. Projecting to a \(t\)-plane as above now gives at most \((1+O(n^{3/2}))^t\) covered by one subunit tube. Even after including every root rotation of every plane, a quasipolynomial bank with \(t=O(\log n)\) cannot cover them.

Every matrix in this argument lies in the convex hull of an actual first orbit, so it satisfies **all common linear inequalities** valid on that orbit, irrespective of how they were acquired. This also applies after rotating the average, and hence after choosing the nearest-anchor sector. If some first orbits are set aside as known words, choose an orbit for which every rotation is still admitted by the common cuts. The mixtures have exact first grade and pass the lower geometric-mean gate. They can be fractional. Constraints valid only for individual branches of a disjunction need not contain an average of points from different branches. No lower bound on finding a single original winner follows from this convex coverage count.

## A disjunction on two original readings

The two-reading test suggested in the Socratic exchange uses ordinary source geometry and has rational coefficients. Take two independent rational linear readings on the original lattice. Orthogonalize them in the dual Gram, then rescale by rational powers of two so their dual lengths lie in \([1,2)\). Call the resulting map \(P\) and its ordinary two-by-two compression \(V=PUP^t\). These operations have polynomial bit cost in the written Gram. For a positive integer \(M\), try both orderings of the two readings and all \(a=j/M\), \(-M\le j\le M\). In each branch impose the single linear inequality
\[
                    V_{22}-2aV_{12}+a^2 V_{11}
                                 \ \le\ M^{-2}\operatorname{tr} V .
\]
Every true \(U=xx^t\) passes a branch. Order the readings \(y=Px\) so \(|y_1|\ge |y_2|\); round \(y_2/y_1\) to the nearest grid point. Both-zero readings pass as well.

For \(U_w\) above, \(V\succeq c\,1\), and \(\operatorname{tr}V\le4(2c+b)\). Every left side is at least \(c(1+a^2)\). Thus \(M>2\sqrt{(2c+b)/c}\) rejects the entire packing in every branch. For fixed \(b,\kappa\) a constant-size grid suffices. An input-only choice \(M=\lceil4\sqrt{n+1}\rceil\) works eventually even for the growing \(b\): \(\operatorname{tr}V\le4\mu\) and \(c\ge\mu/(2n)\). The same \(M\) works for any positive semidefinite \(U\) of trace \(\mu\) with \(U\succeq\mu\,1/[2(n+1)]\), including a half mixture of an actual first-word square and the isotropic construction with \(c=\mu/(n+1)\). Charge both orderings and all \(2M+1\) LP branches. For first-orbit coverage, first rotate the source word to its anchor sector and then choose the two-reading branch on the rotated word. This removes the positive-definite family from the first packing. The argument gives no general width bound on the surviving sectors or on branchwise portions of the actual first-orbit hull.
