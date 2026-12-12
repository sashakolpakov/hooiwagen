# Strict local minima for primal–dual descent on cyclotomic ideals

The product of the primal and dual squared minima has exponentially many strict local minima on the archimedean torus of the **principal** dyadic ideal class. Most of these local minima exceed \(n/800\), although the same torus contains the cube with product one. Polynomial-bit integral principal ideals occur inside their basins. Consequently a continuous algorithm requiring this product to be nonincreasing can get stuck even if it knows the product and may vary every archimedean weight independently.

In the explicit degree-16 example below, the best generator of the input ideal also costs strictly more than its shortest vector. The proof concerns an objective used to price primal–dual lattice enumeration. It leaves open an optimizer making nonlocal jumps or using a different measure of progress. [Primal–dual continuation algorithm](PRIMAL_DUAL_METRIC_CONTINUATION.md) · [Earlier bound along a single geodesic](METRIC_CONTINUATION_SIGNATURE_BARRIER.md)

## The torus and its order-two points

Let \(n\ge8\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(F=K^+\), of degree \(d=n/2\). Write \(\mathrm{av}\) for the mean over the \(d\) real embeddings of \(F\). For a positive real weight vector \(h\), let
\[
 q_h(x)=\mathrm{av}(h\,|x|^2),\qquad
 \mu(h)=\min_{0\ne x\in R}q_h(x),\qquad
 P(h)=\mu(h)\mu(h^{-1}).
\]
The coefficient pairing at \(h=1\) makes \(R\) self-dual. Thus \(P(h)\) is the product of the squared minima of the lattice and its Euclidean dual. Common scaling of \(h\), and multiplication of \(h\) by \(u\bar u\) for a ring unit \(u\), preserve \(P\). Normalize \(\prod h_i=1\). On this hyperplane of log weights the periods from units are \(2\log|O_F^\times|\). Indeed \(u\bar u\) is a totally positive real unit and every such unit in this field is a square. AM–GM on \(x\bar x\) shows \(P(h)\ge1\), with equality at the cube. [Dyadic unit signatures](https://msp.org/pjm/2019/298-2/pjm-v298-n2-p03-p.pdf#page=9)

Take a real unit \(\epsilon\) with an odd number of negative conjugates. The point \(h_0=|\epsilon|\), absolute value at each place, has order two on this torus. Let \(g\) generate the cyclic group \(\mathrm{Gal}(F/\mathbb Q)\) and put \(s_j=\mathrm{sign}(g^j\epsilon)\). The linear map over \(\mathbb Q\)
\[
                  y\longmapsto \sum_{j=0}^{d-1}s_j g^j(y)
                  \quad (y\in F)
\]
is invertible. To see this, put \(S(X)=\sum_j s_jX^j\) and \(C(X)=\sum_{s_j=-1}X^j\). At a nontrivial \(d\)-th root of unity \(\xi\), \(S(\xi)=-2C(\xi)\). A cyclotomic factor \(\Phi_{2^k}\), \(k\ge1\), of \(C\) would make \(C(1)\) even. Also \(S(1)\ne0\) because \(d/2\) is even and \(C(1)\) is odd. Hence \(\gcd(S,X^d-1)=1\), and Bézout's identity gives the inverse operator.

Applying this to \(\epsilon(x\bar x-y\bar y)\) shows
\[
                  q_{h_0}(x)=q_{h_0}(y)
                  \quad\Longleftrightarrow\quad x\bar x=y\bar y .
\]
In particular every shortest word has the same Hermitian value. The dual words at the minimum are exactly the \(\epsilon x\) for primal shortest \(x\), since \(q_{h_0^{-1}}(\epsilon x)=q_{h_0}(x)\).

## A strict local minimum and its size

Fix any shortest \(x\) and put \(b_i=|\epsilon_i|\,|\sigma_i x|^2\), \(\mu_0=\mathrm{av}(b)\). Lattice discreteness gives a positive gap to the second distinct energy. In a small neighborhood \(h=h_0e^v\) the same profile therefore remains shortest in the primal and its corresponding profile remains shortest in the dual. In this entire neighborhood
\[
                  P(h_0 e^v)=\mathrm{av}(b e^v)\,\mathrm{av}(b e^{-v})
                       \ \ge\ \mu_0^2 .
\]
Equality in Cauchy–Schwarz holds exactly for constant \(v\). This proves strict local minimality in determinant-one weights. Also \(\mu_0>1\). Equality in AM–GM would force every conjugate of the algebraic integer \(\epsilon x\bar x\) to be \(1\) or \(-1\). Its square would then equal \(1\) in \(F\), whereas its conjugates have mixed signs.

There are \(2^{d-2}\) different such points modulo scale and unit periods. Every signature occurs, and two units give the same point exactly when their quotient is a real unit square times a common sign. There are \(2^{d-1}\) odd signatures, paired by their negatives. The signatures can be constructed from conjugates of \(1+\zeta+\bar\zeta\). Its real norm is \(-1\) by the recurrence \(T_1(X)=X,\ T_{2j}(X)=T_j(X)^2-2\) for the minimal polynomials of \(\zeta+\bar\zeta\). Its odd-weight binary signature is invertible in \(\mathbb F_2[X]/(X^d-1)\), so its cyclic translates are a basis. Products of at most \(d\) conjugates give representatives satisfying
\[
             3^{-d(d-1)}\le |\epsilon_i|\le3^d .
\]

For all but a proportion \(O((e/(2\sqrt2))^d)\) of the odd signatures, \(\mu_0>\sqrt d/20\), hence \(P(h_0)>n/800\). The count uses \(y=\epsilon x\bar x\). This real algebraic integer has the selected signature and mean absolute value \(q_{h_0}(x)\). In real embedding coordinates divided by \(\sqrt d\), the basis \(1,\zeta^j+\zeta^{-j}\) for \(1\le j<d\) has orthogonal lengths \(1,\sqrt2,\ldots,\sqrt2\). More than one sixth of its centered cell has Euclidean norm at most \(9\sqrt d/20\), by its mean squared norm \((2d-1)/12\). For each \(y\) of mean absolute value at most \(\sqrt d/20\), translating that cell portion stays in the \(\ell^1\)-ball of radius \(d/2\). These portions are disjoint up to their boundaries. Dividing the ball volume \(d^d/d!\) by the portion volume bounds the number of such \(y\) by \(6\sqrt2(e/\sqrt2)^d\). This excludes only the displayed proportion of odd signatures. [Signature count and unit construction](METRIC_CONTINUATION_SIGNATURE_BARRIER.md)

## Literal principal ideals and the cost of precision

The center \(h_0\) is specified by absolute values at individual embeddings. The following bounds put actual integral ideals inside the same region of descent. Minkowski's cube bound gives \(\mu_0\le n\). For \(q_{h_0}(x)\le 2n\), the coefficient squared norm of \(x\) is at most \(2n3^{d(d-1)}\). Consequently every \(|\sigma x|^2\le2n^2 3^{d(d-1)}\). For two such words with different profiles the signed trace above is a nonzero algebraic integer whose conjugates have absolute value at most \(M=4d n^2 3^{d^2}\). Its field norm is a nonzero integer. Dividing by \(d\), the two distinct energies differ by at least
\[
                        \Delta=(d M^{d-1})^{-1}.
\]
The dual has the same numerical spectrum. Set \(r=\Delta/(8n)\). In \(\|v\|_\infty\le r\), multiplication of energies by factors between \(e^{-r}\) and \(e^r\) preserves the first profiles on both sides, since \(e^{2r}<1+\Delta/n\). Energies above \(2n\) are covered by the same comparison with \(\mu_0\le n\).

Put \(p_i=b_i/(d\mu_0)\). We have \(\prod b_i=|N_{K/\mathbb Q}x|\ge1\) and \(b_i\le dn\), so \(p_i\ge(dn)^{-d}\). On the boundary \(\sum v_i=0,\ \|v\|_\infty=r\), some \(|v_i-v_j|\ge r\). The relative increase of \(P\) is at least
\[
       2\sum_{i<j}p_i p_j\big(\cosh(v_i-v_j)-1\big)
                     \ \ge\ (dn)^{-2d}r^2 .
\]
At distance \(\delta\) from the center the product is at most \(e^{2\delta}P(h_0)\). Taking \(\delta=(dn)^{-2d}r^2/8\) gives a starting sublevel strictly below the whole boundary.

Use Fourier inversion to approximate the real embedding vector \(\sqrt{h_0}\) by \(a/D\in F\), where \(D\) is a power of two and \(a\in R\). The real power coefficients are obtained by averaging the embedding values against cosines. Rounding them and enforcing conjugation symmetry incurs at most \(n/D\) absolute error per embedding, allowing one unit of rounding error per coefficient. The bounds on \(\epsilon_i\) and \(\delta\) show that \(O(n^3)\) bits of denominator and working precision, with an absolute constant large enough, put the mean-centered log weight of \(|a/D|^2/h_0\) inside \(\delta\). Certified rational approximation within a unit on the integer grid suffices. Computing the coefficients and the integral ideal \(aR\) takes polynomial bit time from the chosen signature. This construction can sample the odd signatures uniformly using the binary signature basis.

In its multiplier coordinates \(aR\) has weight \(|a|^2\), so its transference product is the starting value just bounded. Any continuous determinant-normalized path from this input to a lower product outside the ball crosses the more expensive boundary. The argument also applies on the unit torus, by lifting such a path from its chosen representative. Most signatures therefore give a polynomial-bit instance with a trapped sublevel above \(n/800\). The proven lower bound on the rise is small, with logarithm of its reciprocal \(O(n^3)\). A method allowing uphill steps or discrete jumps may cross it.

## Exact check in degree 16

Use \(\zeta=\zeta_{32}\) and \(\epsilon=\prod_{j\in\{1,3,7\}}(1+\zeta^j+\zeta^{-j})\). Define \(a\) by rounding the real power coefficients of \(2^{64}\sqrt{|\epsilon|}\) to nearest integers. This specifies the integral ideal \(aR\) before the search. The replay prints its generator and enumerates all words through \(39/20\) for three full rational Grams. These are the center Gram rounded entrywise at denominator \(2^{90}\), the actual Gram in the multiplier basis divided by \(2^{128}\), and its inverse. Each ball consists of zero and three signed orbits of 32 words. All three enumerations use rational triangular reduction and exact integer bounds at every node. [Executable check](../code/experiments/arakelov_transference_trap.py) · [Exact ellipsoid enumerator](../code/experiments/exact_gram_ball.gp)

The minimum multipliers are exactly the signed rotations of
\[
                    X^2+X^4-X^8-X^9+X^{13}+X^{15}.
\]
Their absolute field norm is two. The next orbit consists of units. The actual unscaled squared minimum of \(aR\) is
\[
                       612639287729745938430758108296098703090 .
\]
In the normalization by \(2^{128}\), the first two grades round to \(1.800385054545\) and \(1.801052811981\). The dual shell in its multiplier coordinates agrees word for word with \(\epsilon\) times the primal shell. In particular, even a generator minimizing the true Euclidean cost over the entire unit group misses this minimum. Every generator is coordinatewise minimal under absolute values of the embeddings, since an algebraic integer of modulus at most one everywhere is zero or a root of unity. [Schoof on reduced Arakelov divisors, §§7 and 10](https://library.slmath.org/books/Book44/files/14schoof.pdf#page=19)

Arb certifies \(\min_i|\epsilon_i|>.148\). Each entry of the rounded center differs from the true Gram by at most \(2^{-91}\), giving relative quadratic-form error less than \(2^{-84}\). Its first two numerators at denominator \(2^{90}\) are \(2228768745152577825080671450\) and \(2229595388819344128497931903\). Thus the true center's first energy lies between \(1.80038\) and \(1.80040\), and its second exceeds \(1.80104\). Taking \(r=10^{-4}\) preserves the first profiles on both sides. On the explicit minimum the normalized \(p_i\) all exceed \(0.015\), so the boundary rise is at least \(0.015^2\,10^{-8}\) relative to the center. The certified relative error of \(a/(2^{64}\sqrt{|\epsilon|})\) is below \(2\cdot10^{-18}\) at every place. Its normalized log weight is therefore within \(10^{-17}\) of the center, strictly inside the trapped sublevel. Run `python3 experiments/arakelov_transference_trap.py` with python-flint and PARI/GP installed.

## A separate limit on a Gaussian gradient

For a literal Euclidean self-dual ideal lattice \(L\), such as \(J/\bar J\) in the coefficient metric, put \(\Theta_L(H)=\sum_{x\in L}\exp(-\pi x^\mathsf T Hx)\) in physical orthonormal coordinates. Poisson summation gives, for every symmetric real \(A\),
\[
           \Theta_L(e^A)=e^{-\operatorname{tr} A/2}\Theta_L(e^{-A}).
\]
Differentiation at zero yields the exact matrix identity \(\mathbb E[xx^\mathsf T]=I/(4\pi)\) under the discrete Gaussian proportional to \(e^{-\pi\|x\|^2}\). Every odd derivative of \(\log\Theta_L(e^A)+\operatorname{tr} A/4\) vanishes there. Applying Poisson at \(t\) and \(1/t\) likewise makes \(\log\Theta_L(t e^A)+\log\Theta_L(t^{-1}e^A)\) even on determinant-one log deformations. The same gradient data therefore occur on the cube and on polynomial-bit canonical ideals of minimum \(\Theta(n)\). Asymmetric temperatures, higher even derivatives and input-dependent arithmetic remain sources of information. Their use to recover a shortest word in unrestricted quasipolynomial time remains open. [Large canonical minima](IDEAL_CLASS_MINIMUM.md)

## What a uniform optimizer can guarantee

On every input of degree \(n\) and bit length \(\beta\), deterministic exact shortest-vector search costs \(2^{O(n)}\operatorname{poly}(\beta)\). The marked approximation theorem gives a first vector with length within \((\sqrt n+7)^2/(2\pi)\) of optimal in quantum quasipolynomial time. For exact continuation from a known primal and dual shell, a polynomial-length list of constant-distortion steps costs \(n^{O(1+\max P)}\operatorname{poly}(\beta)\) in marked rank one. The local minima proved here prevent a monotone choice of archimedean weights from guaranteeing a low value of that parameter. A nonlocal jump would still need a way to recover an optimal vector for the original input. [Micciancio and Voulgaris](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf) · [Marked approximation theorem](PUBLISHED_BOUNDARY.md) · [Exact continuation bound](PRIMAL_DUAL_METRIC_CONTINUATION.md)
