# One Fourier component determines the signed rotation direction

Let \(L\) be an integral lattice with positive rational metric \(G\), integral isometry \(J\), and \(J^n=-I\) for dyadic \(n\ge2\). Use rational module coordinates \(L_{\mathbb Q}\simeq K^r\), \(K=\mathbb Q(\zeta_{2n})\), in which \(J\) acts as multiplication by \(\zeta_{2n}\). Such coordinates are found by adjoining a vector and its \(n\) rotations until they span. For an unknown nonzero \(f\in L\), put \(u=f\otimes f\) and consider the rational space
\[
                  \mathcal V_f=\operatorname{span}_{\mathbb Q}
                       \{(J^j f)\otimes(J^j f):0\le j<n\}.
\]
Its dimension is \(n\): the rotations of \(f\) are independent, and their tensor squares remain independent after applying any dual coordinate selector. In particular \(\mathcal V_f\) is the range of the fourth orbit matrix \(T_f\). The following search can work with unbounded excess trace in a failed upper Gram.

## A one-dimensional frequency measurement

Diagonalize \(J\) over \(K\) using the \(n\) embeddings \(\sigma_a(\zeta)=\zeta^a\) with \(a\) odd modulo \(2n\). For an even \(k\), the \(J\otimes J\) frequency \(\zeta^k\) selects all products
\[
     \sigma_a(f_i)\,\sigma_{k-a}(f_j)
          =\sigma_a(f_i)\,\overline{\sigma_{a-k}(f_j)}
           \quad (a\text{ odd},\ 1\le i,j\le r).
\]
The nonzero block is a single vector up to scalar: the \(k\)-projections of all rotated tensor squares are its scalar multiples. Suppose the *projective line* of this vector is supplied, for example by a one-dimensional projection of a known rational \(J\otimes J\)-stable space containing \(\mathcal V_f\). Take any nonzero \(K\)-representative of the line. Its entries are the products above times one unknown common factor \(\lambda\in K^\times\). Find a nonzero pivot physical block \(b\) from a nonzero diagonal product; every embedding of a nonzero field entry is nonzero. Set \(F_a=\sigma_a(f_b)\) and denote the observed diagonal products by \(Y_a=\lambda F_a\overline{F_{a-k}}\). The ratios of the \((i,b)\)-products to the \((b,b)\)-products at \(a=1\) give all \(f_i/f_b\), including zero blocks.

Take \(k\ne0\bmod 2n\). Put \(g=\gcd(2k,2n)\), \(m=2n/g\), and
\[
                     R_a=Y_{a+2k}/\overline{Y_{a+k}} .
\]
Then \(F_{a+2k}/F_a=\theta R_a\), with \(\theta=\overline\lambda/\lambda\). Multiplication around one additive \(2k\)-cycle gives \(\theta^m=(\prod_{j=0}^{m-1}R_{1+2kj})^{-1}\). Factor the resulting univariate polynomial over \(K\). For each of its at most \(m\) roots solve the rational homogeneous linear system on \(z\in K\)
\[
                      \sigma_{a+2k}z=\theta R_a\,\sigma_a z
                      \quad(a\text{ odd}).
\]
A nonzero solution \(z_0\) identifies the entire solution space as \(z_0 E\), \(E=\mathbb Q(\zeta_g)\). Indeed the ratio of any two nonzero solutions takes equal embedded values throughout each \(2k\)-cycle. At the cycle of \(1\) it is fixed by every \(\sigma_b\) with \(b=1\bmod g\), whose fixed field is \(E\). Conversely multiplication by any element of \(E\) preserves the system. Use the observed physical block ratios to turn each solution space into a line over \(E\) in the original module. Intersect with the original \(L\), using rational elimination and HNF. An exact original-metric SVP in each nonzero intersection includes a shortest word if the supplied block came from one. Its rational dimension is at most \(\varphi(g)\), whatever \(r\) was. Univariate factorization over a written number field and the displayed linear algebra have polynomial bit complexity in \(n,r\) and the data; the dimension-dependent final lattice solve is charged separately.

At a primitive \(n\)-th frequency \(k=2\ell\), \(\ell\) odd, \(g=\gcd(4\ell,2n)\le4\), so the residual solve is at most binary. There is also an exact rational-line reconstruction. Write \(F_j=\sigma_{\ell(1+2j)}(f_b)\), indexing modulo \(n\), and \(Y_j=\lambda F_j\overline{F_{j-1}}\) in this paragraph only. Here \(F_{n-1}=\overline{F_0}\) and \(Y_0=\lambda F_0^2\). Set \(c_0=1\) and \(c_j=(Y_j/Y_0)/\overline{c_{j-1}}\) for \(1\le j<n\). If \(\eta=F_0/\overline{F_0}\), induction gives \(F_j/F_0=\eta^j c_j\). The terminal conjugacy gives \(\eta^n=c_{n-1}^{-1}\). For each norm-one root in \(K\), solve \(\sigma_{1+2j} z=\eta^j c_j z\) for all \(j\). Any two nonzero solutions have rational quotient since the Galois indices run over every odd unit. Undo \(\sigma_\ell\), restore the other blocks by their observed ratios and take the \(L\)-primitive vectors of the resulting rational lines. Up to sign a genuine shortest vector is primitive on its line.

## A rank threshold independent of the measured trace

Suppose a computed rational space \(W\) contains \(\mathcal V_f\). Replace it with the intersection of its \(n\) rotations under \(J\otimes J\). Multiple upper Grams on the same unknown orbit may be intersected here, because \(S\succeq T_f\) implies \(\operatorname{im}T_f\subseteq\operatorname{im}S\). Work only with matrices whose common-orbit coverage has been justified. Form each frequency projection of this rational invariant \(W\) by exact linear algebra over \(K\). Its dimension is constant on the Galois conjugates of a frequency. Every one of the \(n\) even frequency projections has dimension at least one if a nonzero \(f\) is covered, by any nonzero pivot block. For \(1\le v\le\log_2 n\), the number of nonzero frequencies \(k\) with \(v_2(k)\le v\), represented in \([0,2n)\), is \(n-n/2^v\). Consequently
\[
       \dim_{\mathbb Q} W < 2n-n/2^v
\]
forces dimension one at some such frequency. Take every rank-one frequency offered by the input, without supplying a winning frequency. If \(v_2(k)\le v\) then \([E:\mathbb Q]=\varphi(\gcd(2k,2n))\le 2^v\). In particular rank below \(3n/2\) forces primitive-frequency readout, and rank below \(2n-n/2^v\) for \(2^v=\operatorname{polylog}n\) gives quasipolynomial original-metric SVP on the covered branch, with no numerical bound on the eigenvalues of the upper matrix. If some frequency projection vanishes, no nonzero covered orbit can exist. Rank beyond the threshold does not rule out a useful measured individual block.

## Reading a word with a positive residual

Use the signed-rotation average \(\ell\) of an original cap query with positive semidefinite moment matrix. In a tight integral frame choose \(r\) rows whose rotation orbits span. Each row gives a field lane with coefficients \(a(J^jz)\in[-H,H]\) on the cap. Write \(x_t\in\mathbb C^r\) for their values at \(\zeta^{2t+1}\), \(0\le t<n\). The quadratic array \(B_t=x_{t+1}x_t^*\) gains the same phase at every site under rotation. Put \(X=\max(2,nH)\). Each nonzero lane has integral norm of absolute value at least one, so its embeddings have modulus at least \(\rho=X^{1-n}\). Choose a positive dyadic \(\epsilon\) within a factor two below \(\rho^2/(128nX)\). Approximate the array in real and imaginary coordinates by a rational quadratic array \(y\) to Euclidean error \(\epsilon/32\) throughout the cap. [Tight integral readings](TIGHT_ORBIT_READINGS.md)

Compute \(S=\ell(yy^\mathsf T)\). For \(s\) selected coordinates \(I\), the plane \(S_{:I}S_{II}^{-1}u\) has squared residual \(R(z)\) at \(u=y_I(z)\). Weighting \(s\)-subsets by \(\det S_{II}\) gives mean residual \((s+1)e_{s+1}(S)/e_s(S)\), where \(e_j\) is the elementary symmetric function of the eigenvalues. Conditioning these bordered-minor sums selects \(I\) deterministically. Taking \(s=2k\) costs at most twice the eigenvalue tail after \(k\); if the rank is smaller use its exact range. [Volume sampling and column reconstruction](https://arxiv.org/abs/1104.1732)

Try each pivot lane \(i\) and two complex starting values. From a point on the plane within \(\epsilon\) of \(B\), the ratios \(B_{t+1,ii}/\overline{B_{t,ii}}\) propagate the pivot along the two parity cycles. Each ratio has relative error at most \(3\epsilon/\rho^2\) for a nonzero pivot. Cross-lane ratios restore the other entries. After at most \(n\) steps the inverse Fourier readings are within \(1/4\) of their original integers. Sample every half-integer sign cell in the \(s+4\) real parameters and verify the rounded words. If no word passes, every capped nonzero word has \(R(z)>\epsilon^2/4\). Its cyclic average then strictly separates the same query whenever \(\ell(R)<\epsilon^2/4\). With \(N=nr\), the search costs \((2+NH)^{O_r(s+1)}\) times a polynomial in the input and query bit lengths. A mixture on \(K\) signed orbits has exact array span at most \(2K\). Even a full-rank \(S\) within \(\epsilon^2/(64\dim y)\) in operator norm of its rational-array second moment passes at \(s\le4K\). [Real parameter searches near an original word](research-audits/dyadic-single-row/REAL_PARAMETER_FAMILIES_NEAR_AN_ORIGINAL_SHORTEST_WORD.md)

Sixth moments give inverse-polynomial tolerance in the same frame. Use the cubic products \(x_{j,l}x_{k,i}\overline{x_{j+k,i}}\), all with rotation character \(\zeta\). In a nonzero pivot lane at least \(8n/9\) sites have modulus at least \(X^{-8}\), by its integral norm. Thresholding the largest observed diagonal triple at each site at \(X^{-8}/2\) includes these sites and bounds the selected pivot moduli below by \(X^{-8}/(4X^2)\) at sufficiently small error. Ratios of triples with equal summed index cancel their conjugate factors. Four translates of the selected set intersect, so these ratios propagate relative transitions between selected sites from two complex starting values in \(O(n)\) steps. For every remaining site \(j\), choose \(k,j+k\) selected and divide its triple by those two recovered factors. All used denominators are polynomially bounded away from zero. Sampling the threshold signs first fixes the sites, and sampling the reading signs then gives the same word or residual cut at \(\epsilon=(nH)^{-O(1)}\). The threshold is on the measured array moments; a general cap query can have a larger residual. [Bispectrum reconstruction](https://arxiv.org/abs/1705.00641) · [Conditional orbit measurements](WINDOW_CONDITIONAL_GRAMS.md)

## Recovering a projective component from an integral pair lattice

Use calibrated integer \(y_j=AJ^j f\) and any real rational \(S_y\succeq\sum_j (y_j\otimes y_j)(y_j\otimes y_j)^\mathsf T\). At primitive frequency \(\xi=\zeta_n\) take the column
\[
                 z=\sum_{j=0}^{n-1}\xi^{-j}(y_j\otimes y_j)
                        \in\mathcal O_{E_0}^{N^2},
                 \qquad E_0=\mathbb Q(\xi),\quad d=[E_0:\mathbb Q].
\]
It is nonzero and differs by the known chart and a scalar from the primitive projection above. Every conjugate obeys \(z^\sigma(z^\sigma)^\dagger\preceq n S_y\) by Cauchy–Schwarz. A principal submatrix can be used on any desired pivot-entry pair of coordinates. The following is a sufficient input test for the exact projective ratio on such a pair, including when the rational upper matrix is full rank.

Compute a containing rank-at-most-two \(\mathcal O_{E_0}\)-module \(\Lambda\subseteq\mathcal O_{E_0}^2\) for the projected \(z\). In particular evaluate these two integral quadratic functions on input basis vectors of \(L\) and on sums of pairs of basis vectors; the diagonals and mixed coefficients generate a containing module under \(\mathcal O_{E_0}\)-multiples. This step is valid at all integer physical coordinates; it needs no occupied sample. A rank-zero or rank-one module already gives the corresponding linear condition. In rank two form the ideal \(I\) generated by all two-row determinants of module generators. Its norm is computed by integer HNF on its multiples by an integral basis of \(\mathcal O_{E_0}\). For nonproportional \(u,v\in\Lambda\), the nonzero determinant belongs to \(I\), so its algebraic norm has absolute value at least \(N I\).

Let \(P_\sigma\) be a positive definite archimedean two-by-two Hermitian upper matrix for the actual pair, with
\[
                 (z^\sigma)^\dagger P_\sigma^{-1}z^\sigma\le1 .
\]
Here and below \(z\) in a two-coordinate inequality means its projected pair. One choice is \(P_\sigma=n(S_y)_{\rm pair}\) for all \(\sigma\); a known finite common-orbit bank can also supply different explicit bounds. Singular upper matrices give a linear range restriction directly. Assume the conjugate data define a positive rational metric
\[
            q(x)=d^{-1}\sum_\sigma (x^\sigma)^\dagger P_\sigma^{-1}x^\sigma
\]
on the written basis of \(\Lambda\), with polynomial arithmetic cost. Multiplication by \(\xi\) is an isometry. If the true pair is nonzero then \(q(z)\le1\). The released independent-vector theorem on this rank-two field module produces a nonzero \(v\in\Lambda\) of \(\sqrt{q(v)}\le 32d\) on success. Membership, nonzeroness and this upper bound can be checked. In a chart with a zero pair one must cap retries, or use the unconditional verified short-vector output as below. At each embedding,
\[
 |\det(v^\sigma,z^\sigma)|\le
         \sqrt{\det P_\sigma}\,
         \|v^\sigma\|_{P_\sigma^{-1}}\,
         \|z^\sigma\|_{P_\sigma^{-1}} .
\]
Multiplication over \(\sigma\) and AM–GM on the squared lengths show that the determinant vanishes when
\[
             \sqrt{\prod_\sigma\det P_\sigma}\; q(v)^{d/2}< N I.       \tag{1}
\]
This version uses the actual computed and verified \(v\); it is sound even from a suboptimal lattice reduction. The promised bound with \((32d)^d\) improves the search guarantee at a nonzero true pair. Equation (1) can be compared after squaring by rational arithmetic for the common rational \(P\), or with certified number-field data in the stated embedding model. Independent retries for all the polynomially many pairs can use the usual union bound. Directions with \(v\) not spanning a selected nonzero pivot provide no hit for that pivot trial.

Try the at most \(N^2\) possible nonzero pivot entries. If every other entry has its incident projective ratio forced on one such trial, the candidate vector \(z\) is specified up to one common \(E_0\)-scalar. Apply the rational coordinate inverse \(A^{-1}\otimes A^{-1}\), the stated embedding transforms, and primitive-frequency decoding. It is sufficient to know the products required for that decoding; a full star is a convenient guarantee for an arbitrary physical coordinate basis. The costs are the polynomial-size star bank, the rank-two available reductions, the number-field work and final original verification. The determinant ideal is intrinsic to the known pair lattice. The inequality can hold with large individual eigenvalues by a narrow transverse width or a large integral index. Neither (1) nor the one-dimensional frequency condition is assured on all full inputs. [Full-metric calibrated frames](INVARIANT_METRIC_ORBIT_READOUT.md) · [Released reduction theorem](PUBLISHED_BOUNDARY.md)

The same test consumes modular information at several places without finding a common unit pivot there. At any ideal \(\mathfrak a\) where the reported containing image of \(z\) is a single generated module in \((\mathcal O_{E_0}/\mathfrak a)^{N^2}\), every determinant on a pair of coordinates of compatible vectors vanishes modulo \(\mathfrak a\). Intersect the containing pair lattice with these restrictions by integer HNF. Coprime ideals contribute their product; overlapping ones retain the actual determinant ideal test. All possible physical pivots are still tried. The elementary calibrated coefficient bound gives \(|z_i^\sigma|\le H=n C^2\) at every embedding. With \(P_\sigma=2H^2 I_2\), the norm threshold \(N I>(64dH^2)^d\) therefore suffices for each incident rank-two pair, using the verified reduction guarantee. This application works without any trace-excess upper bound. It requires the stated modular restrictions on the true projected component.

In the coefficient prime-ideal model there is always one modest source of intrinsic divisibility. Choose the split embedding above the native prime corresponding to \(\zeta\mapsto\omega\). The single-component product \(F_aF_{k-a}\) vanishes modulo that prime at \(a=1\) and \(a=k-1\). When \(k=2\), these indices coincide and \(F_1^2\) belongs to the square of the native prime. These constraints come from the known native equation alone. They generally affect only some embedding coordinates and do not imply the norm bound on every required pair. A higher observed price or further shared constraints still have to supply the remaining index.
