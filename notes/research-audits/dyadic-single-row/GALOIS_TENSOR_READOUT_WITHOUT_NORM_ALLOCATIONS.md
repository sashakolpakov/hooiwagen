# Reading a shortest word from a product with a Galois conjugate

Let \(L\) be a marked lattice of fixed ring rank \(r\) over \(R=\mathbb Z[\zeta_{2n}]\) with its given positive rational invariant metric. For dyadic \(n\ge8\) take \(\tau(\zeta)=\zeta^5\) and \(E=K^{\tau^2}=\mathbb Q(\zeta_8)\), where \(K=\mathbb Q(\zeta_{2n})\). The order \(m\) of \(\tau^2\) is \(n/4\). Smaller degrees admit direct fixed-dimensional search. Form \(N_\tau=L\otimes_R\tau L\), transporting the metric by \(\tau\) on the second factor and using the Hilbert tensor metric on the product.

A polynomial-bit algorithm on a named field matrix \(Y\) returns a list of genuine source words. If \(Y=\lambda x(\tau x)^t\) for \(0\ne x\in L,\ 0\ne\lambda\in E\), one returned word has grade at most \(q_L(x)\). In particular, a product of this kind for a shortest word suffices for exact SVP. A false matrix costs polynomial time too.

## Linear equations over the fixed field

Reject zero or field rank different from one. In a genuine product, \(x_j\ne0\) implies \(h'=Y_{jj}\ne0\). Choose a nonzero diagonal or reject. Set \(v=Y_{\bullet j}/h'\), so \(v_j=1\), and check \(Y=h'v(\tau v)^t\). For a genuine product \(x=t v\) with \(t=x_j\). Put \(\rho=\tau(h')/h'\). Then
\[
   \rho=\delta\,\frac{\tau^2t}{t},\qquad
   \delta=\frac{\tau\lambda}{\lambda}\in E,\qquad
   \delta^m=N_{K/E}\rho .
\]
Factor \(T^m-N_{K/E}\rho\) over \(E\) and try every linear root \(\delta\). For each solve the rational linear system \(\tau^2u=(\rho/\delta)u\) on \(K\). The ratio of nonzero solutions is fixed by \(\tau^2\), so any nonzero kernel is \(u_0E\), of ordinary dimension four. The correct kernel contains \(t\). At most eight roots need to be tried, since their ratios are roots of unity in \(E\).

Intersect \(v u_0 E\) with the actual \(L\) by HNF and solve ordinary SVP in its restricted Gram on every positive-rank intersection. A false section can give a valid competitor. The true section contains \(x\). The product of \(m\) conjugates has polynomial bit size, and polynomial factorization over the fixed-degree number field and rational linear systems price every matrix. For a centered variable in a known feasibility coset and a translated physical objective, intersect its section with that original coset and use fixed-dimensional CVP with the actual translation. Pay for empty intersections as well. This readout needs no integral norm allocation. [Earlier descent from multiplicative guides](../../TORUS_COLLISION_DESCENT.md) · [Exact lattice optimization](https://doi.org/10.1137/100811970)

## Obtaining the matrices from the input

The first-scale argument for Hermitian tensors works with \(\tau L\) in the second slot. Its embeddings permute those of \(L\), so \(s_1(\tau L)=s_1(L)=s\) and \(s_1(N_\tau)\ge s^2/r\). For the unscaled product \(Y_x=x(\tau x)^t\), write \(t_\sigma=H_\sigma[x]\). Cauchy–Schwarz gives
\[
    q_{N_\tau}(Y_x)=\operatorname{av}_\sigma(t_\sigma t_{\sigma\tau})
       \le\operatorname{av}_\sigma(t_\sigma^2)\le n\,q_L(x)^2 .
\]
In particular every shortest product has length at most \(rn^{3/2}s\). Fix \(0<\rho_0<1\). Use orthogonal rational meshes and shifted lists to recover all products through this radius at distance at most \(\rho_0\sqrt{s_1(N_\tau)}\) from any tried rational affine subspace of ordinary dimension \(O_r(\log(2n))\). The outer radius in normalized tensor lengths is polynomial in \(n\) on every input. A multiple \(\lambda Y_x\) also suffices if it belongs to \(N_\tau\), lies in a searched tube and satisfies the chosen radius. An outer radius enlarged by a fixed polynomial in \(n\) retains the same complexity; an arbitrary multiplier need not satisfy these conditions. [Mesh and slope proof](TENSOR_PROFILE_TUBES_IN_THE_ORIGINAL_METRIC.md) · [Bost and Chen, Theorem A](https://webusers.imj-prg.fr/~huayi.chen/Recherche/bost_chen.pdf#page=17)

Trying all odd powers of \(\tau\) gives a smaller outer radius for at least one branch per winner. In conjugate pairs the \(n/2\) real embedding energies form one cycle under \(\tau\). Average over the odd shifts of that cycle. If \(a_0,a_1\) are the mean energies on its two parity classes, the average shifted product grade is \(a_0a_1\le[(a_0+a_1)/2]^2=q_L(x)^2\). Every odd power still has the same order and degree-four fixed field for its square. Thus some branch has product length at most \(\mu(L)\le nr s\). For a specified shift retain the prior larger radius. A homogeneous ball theorem with radius greater than the first normalized determinant may be used as a separate source of products.

For a bank of \(2^{O_r(\log^2(2n))}\) subspaces generated within that budget, in time polynomial in the original written height per operation, all lists and all original-word solves cost bounded-error quantum \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\). A single adequate product already suffices. The outstanding universal requirement for this algorithm is an input-generated bank that covers such a product of at least one shortest word.

## What the product retains on unary unitary ideals

In fixed field coordinates \(I\bar I=R\) erases the source ideal from the ordinary Hermitian tensor lattice. By contrast \(N_\tau=I(\tau I)\) has class \((1+\tau)[I]\) in additive notation. This map is a permutation of the dyadic ideal class group. Indeed, if \((1+\tau)c=0\), then \(\tau^2c=c\). Extending its norm to \(E\) back to \(K\) gives \(m c\). The field \(E=\mathbb Q(\zeta_8)\) has class number one, and the class number of \(K\) is odd. Since \(m\) is dyadic, \(c=0\). Injectivity on the finite group gives bijectivity. The same proof applies on its Galois-stable unitary subgroup. This shows why a counting argument based on a single common tensor lattice \(R\) does not transfer. It also implies that a uniform unitary class maps to a uniform unitary class: inexpensive search only through a fixed multiple of the determinant in \(N_\tau\) cannot generally be expected to reach a nonzero word. [Dyadic class arithmetic](DETERMINISTIC_HALF_FIELD_FACTORS.md) · [Typical class minima](../../IDEAL_CLASS_MINIMUM.md)

## Other small scalar fields

Let \(b\) be dyadic and suppose \(\tau^{2b}\lambda=\lambda\); this includes a scalar in any subfield of degree dividing \(b\). The subfield need not be named. Form \(u=\prod_{i=0}^{b-1}\tau^{2i}\rho\). Then \(u=\eta\,\tau^{2b}t/t\) where \(\eta=\prod_{i=0}^{b-1}\tau^{2i}(\tau\lambda/\lambda)\) belongs to \(E_b=K^{\tau^{2b}}\). With \(m_b=\operatorname{ord}(\tau^{2b})\), factor \(T^{m_b}-N_{K/E_b}u\) over \(E_b\). For each linear root solve \(\tau^{2b}w=(u/\eta)w\) and optimize the resulting section. Each section has ordinary dimension at most \([E_b:\mathbb Q]=4\gcd(m,b)\). For \(b=O(\log^2(2n))\), single-exponential ordinary SVP/CVP and polynomial-bit number-field arithmetic retain strict quasipolynomial cost. Membership and outer-radius conditions still apply to scaled products acquired by a mesh.

## A finite residue interface

Choose a polynomial numerical prime \(\ell\equiv5\bmod 2n\) with \(\ell>\gamma^2 rn\). To enforce the lower cutoff take a dyadic modulus \(M=O_{r,\gamma}(n)\) divisible by \(2n\) and an odd residue \(u\equiv5\bmod 2n\) between the cutoff and \(M\). Linnik's bound puts a prime in that progression below a fixed power of \(M\). Scanning and primality testing is polynomial at fixed \(r,\gamma\). At either prime \(P\) over \(\ell\) the residue field \(k\) has degree \(f=n/2\), and \(\tau\) induces \(z\mapsto z^\ell\). Factor the cyclotomic polynomial modulo \(\ell\) to construct \(k\). [Earlier high-degree residue completion and prime bound](FROBENIUS_READOUT_ON_THE_QUARTIC_VALUE_IDEAL.md)

Use the attained module \(L/PL\), a free \(k\)-space of rank \(r\). Compute \(PL\) by HNF. From the ordinary basis greedily take independent \(k\)-classes to obtain a basis, testing the residue spans using powers of the mark. Use their \(\tau\)-images as the local basis for \(\tau L/P\tau L\). A residue \(\xi\) has product matrix \(\xi(\xi^\ell)^t\). For each rational field subspace \(V\), localization gives \(PL\cap V=P(L\cap V)\). Multiplication by \(P\) raises every such squared normalized determinant by \((NP)^{2/n}=\ell\), so \(s_1(PL)=\ell s\). A shortest word has nonzero residue because its grade is at most \(rn s<\ell s\).

Suppose a named matrix over \(k\) equals \(\lambda\xi(\xi^\ell)^t\) with nonzero \(\lambda\in\mathbb F_{\ell^e}\), \(e\mid f\). Choose a nonzero diagonal \(h'\), normalize its column to \(v\), and check \(Y=h'v(v^\ell)^t\). Then \(\xi=t v\) for a root in \(k\) of
\[
       T^{(\ell+1)(\ell^e-1)}=(h')^{\ell^e-1}.
\]
Factor and try all roots, including on false matrices. Finite-field factoring has expected polynomial cost in the numerical degree and the written field size. For each \(tv\), construct an original lift to \(L\) from the local module basis and run the shifted decoder on its \(PL\)-coset. The radius \(\sqrt{\ell s}/\gamma\) covers the whole ball through squared grade \(rn s\). Reprice in the original Gram. For \(e=O(\log(2n))\), a quasipolynomial bank and all its false matrices and lifts fit strict quasipolynomial time at fixed rank. This applies to fractional nonfree \(L\). Producing one suitable residue from the input remains necessary. A full-field projective class would discard the scalar information needed for this bound.

## Exact arithmetic check on a scaled product

In degree \(16\), let \(w=(1+\zeta,1-\zeta)\) and \(L=Rw+R(0,16)\) with its coefficient metric. The squared length on \(Rw\) is \(4\|t\|^2\) for \(tw\). An exterior word has a nonzero determinant with \(w\) in \(16R\); its determinant length is at most twice its physical length since the sum of the two squared embedding magnitudes of \(w\) is always four. Thus all \(32\) signed rotations of \(w\) constitute the entire minimum shell at grade four.

For \(Y=(1+\zeta^4)w(\tau w)^t\), the multiplier belongs to \(E\) and is moved by \(\tau\). An exact PARI/GP run factored the norm polynomial from the matrix, found four \(E\)-roots, computed four linear kernels of ordinary dimension four, and verified that each section contains eight of the grade-four rotations. The multiplier is used only to construct the test input. This checks the field readout; the experiment supplies the matrix and makes no claim about finding it on a general input. [Replay](../../../code/research-audits/dyadic-single-row/check_galois_tensor_readout.gp)

The finite-field part of the replay takes \(n=8,\ell=37,e=1\). In a degree-four residue field it normalizes a matrix scaled by \(2\), finds all \(1368=\ell^2-1\) scalar roots and checks that the planted two-coordinate residue occurs exactly once. This tests the residue reconstruction, prior to the shifted list call.

## Using one folded scalar relation

The finite interface also permits one scalar reading of the product at fixed rank. Construct the degree-\(r\) extension \(k_r/k\) and a basis \(b_1,\ldots,b_r\). Encode \(\xi\in k^r\) as \(u=\sum b_i\xi_i\). A known \(k\)-linear combination of the entries of \(\xi(\xi^\ell)^t\), with coefficients in \(k_r\), is \(w=u^{\ell+1}=\sum_{ij} b_i b_j^\ell \xi_i \xi_j^\ell\). Thus a scalar candidate for \(w\) gives at most \(\ell+1\) roots for \(u\), and each \(u\) yields one source residue by coefficient extraction. The finite norm or residue class of a proposed root need not be separately realized. Use the original \(PL\)-coset completion.

A nonzero polynomial relation \(F(w,w^\ell,\ldots,w^{\ell^{j-1}})=0\) over \(k_r\) suffices if the specialized polynomial \(F(T,T^\ell,\ldots,T^{\ell^{j-1}})\) is formally nonzero and its numerical degree is within the search budget. Individual exponents below \(\ell\) suffice for formal nonvanishing by base-\(\ell\) expansion. For \(j=O(\log n)\) and individual degrees below \(\ell\), the root list and all source completions fit the strict quasipolynomial bound. Even a polynomial inducing the zero function on the finite field has at most its numerical degree many roots if formally nonzero. This applies to a bank of relations generated within budget and asks it to cover a product from one winning word. No relation is supplied by the inequality on \(\mu(L)\) alone. [Earlier consecutive Frobenius reader on a unary value ideal](FROBENIUS_READOUT_ON_THE_QUARTIC_VALUE_IDEAL.md)

A constructive weighted unary family uses the separate homogeneous \(5/2\) ball algorithm on \(N_\tau\). A decoded candidate certifies its entire first shell by a test on its original rotation Gram. Its normalized minimum has order \(n^{1/4}/\log n\). [Growing minima from two factors](GROWING_MINIMA_FROM_A_TWO_FACTOR_GALOIS_TENSOR.md)

An input-derived test uses ordinary endomorphism and competitor inequalities to certify widths sector by sector. Its runtime includes every surviving sector. The convex hull of a single genuine first orbit can already have large tube covering number on canonical unitary ideals, so a uniform proof through this route needs additional constraints that distinguish words within the orbit. [Gram-based certificate](TENSOR_TUBE_CERTIFICATES_FROM_THE_ORIGINAL_GRAM.md) · [Convex coverage test](CONTINUOUS_TENSOR_SECTORS_ON_UNITARY_IDEALS.md)
