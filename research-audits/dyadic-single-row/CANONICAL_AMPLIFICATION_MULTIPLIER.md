# A canonical multiplier preserving every shortest vector in the degree amplifier

Let \(K=\mathbb Q(Y)\) have dyadic degree \(n\ge2\), and let \(K'=\mathbb Q(X)\) have degree \(N=ns\), with \(X^s=Y\). Write \(R,R'\) for their integer rings. For an \(R\)-lattice \(L\) with positive invariant metric \(q\), its scalar extension \(L'=\bigoplus_{j=0}^{s-1}X^jL\) has the orthogonal sum metric \(q_{\rm ext}\). Write \(q_H\) for the same Hermitian metric with archimedean weights multiplied by \(H\in (K')^+\). In particular \(q_{f\bar f}(v)=q_{\rm ext}(fv)\).

**Multiplier theorem.** Suppose \(h\in(K')^+\) is totally positive and \(s^{-1}\operatorname{Tr}_{K'/K}h=C\) is a positive rational number. Put \(H=h/C\). Suppose a positive number \(\eta\) certifies that every word of \(L'\) with at least two nonzero coefficient blocks costs at least \((1+\eta)\mu(L)\) in \(q_H\). Given rational bounds \(0<\ell\le\min_\sigma \sigma H\) and \(0<\epsilon\le\min\{1/4,\eta/[2(1+\eta)]\}\), one can deterministically construct \(f\in K'\) satisfying
\[
 \frac1s\operatorname{Tr}_{K'/K}(f\bar f)=1,\qquad
 (1-\epsilon)\sigma H\le |\sigma f|^2\le(1+\epsilon)\sigma H
 \quad\text{at every embedding.}                                      \tag{1}
\]
The bit cost is polynomial in \(N\), the written input length, and \(\log(1/(\epsilon\ell))\). The output lattice \(fL'\) with the inherited metric has the original minimum, and its entire shortest shell is
\[
 \{f X^j w:0\le j<s,\ w\in\operatorname{Min}(L)\}.
\]
For a coefficient ideal \(L=I\) this is another coefficient ideal with its canonical metric. The ideal cofactor of each listed word is exactly \(((w)I^{-1})R'\), since \(f\) cancels and \(X\) is a unit.

**Construction.** At each embedding \(\sigma\) of \(K\), prescribe the positive square roots \(v_\rho=\sqrt{\rho H}\) at the \(s\) embeddings \(\rho\) above it. Their inverse Fourier coefficients are
\[
 a_j(\sigma)=s^{-1}\sum_{\rho\mid\sigma}(\rho X)^{-j}v_\rho,\qquad
 0\le j<s .
\]
The extensions differ by all \(s\)-th roots of unity. Fourier inversion and Parseval therefore give \(v_\rho=\sum_j(\rho X)^j a_j(\sigma)\) and \(\sum_j|a_j(\sigma)|^2=1\). The first coefficient \(a_0(\sigma)\) is real and positive. Conjugating \(\sigma\) conjugates the tuple. We approximate this tuple on the unit sphere so that its norm remains *exactly* one as a field identity.

Write \(F=K^+\) and take the extension \(\sigma\) of each real embedding of \(F\) for which \(\sigma(i)=i\). Split the \(s\) complex coordinates into \(2s\) real coordinates \(v=(v_0,v_*)\), beginning with \(v_0=a_0(\sigma)\). The inverse stereographic parameter is \(b=v_* /(1+v_0)\). Here \(\|b\|\le1\) at every place. To approximate each of its \(2s-1\) coordinates simultaneously at all real places by one element of \(F\), use the basis
\[
 1,\quad Y^j+Y^{-j}\quad (1\le j<n/2).
\]
If \(E\) is its embedding matrix and \(d=n/2\), then \(E^tE=d\,\mathrm{diag}(1,2,\ldots,2)\) by root orthogonality. The inverse has row sums of absolute values at most one, and all entries of \(E\) have absolute value at most two. Thus rounding the fractional basis coefficients to error \(\delta/(2n)\) gives error at most \(\delta\) at each place. This also covers \(F=\mathbb Q\).

For the resulting tuple \(b'\in F^{2s-1}\) compute, in exact field arithmetic,
\[
 T(b')=\frac{(1-\sum_i(b'_i)^2,\ 2b')}{1+\sum_i(b'_i)^2}.
\]
Reassemble its consecutive real coordinates in pairs as \(\tilde a_j\in F(i)=K\), and take \(f=\sum_{j<s}X^j\tilde a_j\). The sphere identity gives \(\sum_j\tilde a_j\overline{\tilde a_j}=1\) exactly, and taking the relative trace kills all cross terms in \(f\bar f\). For accuracy use
\[
 \|T(b')-T(b)\|=\frac{2\|b'-b\|}
 {\sqrt{(1+\|b'\|^2)(1+\|b\|^2)}}\le2\|b'-b\|.
\]
At each top embedding the reconstructed value differs from \(v_\rho\) by at most \(2\sqrt{s(2s-1)}\,\delta\). Choose \(\delta=\epsilon\ell/(16s)\); necessarily \(\ell\le1\). The error is below \(\epsilon\sqrt{\ell}/4\), giving the two squared inequalities in (1).

All archimedean computations above are used only to select dyadic rationals. For example, enclose each target basis coefficient in an interval of width \(\delta/(8n)\), and round its midpoint to a dyadic grid of mesh at most \(\delta/(8n)\). Roots of unity and positive square roots can be enclosed by ordinary certified high-precision arithmetic. The sums have at most \(N\) terms, \(\ell\le \rho H\le s\), and \(1+v_0\ge1\); precision polynomial in the height of \(H\), \(\log N\), and \(\log(1/(\epsilon\ell))\) suffices for those intervals. The rounded field coefficients have \(O(\log(n/\delta))\) bits. The common stereographic denominator is nonzero at every place. Division by it is one rational linear solve of dimension \(d\), with polynomial bit cost and polynomial output height by determinant bounds.

More generally the input weights may be a table in \((K')^+\otimes_{\mathbb Q}\mathbb R\). It suffices that the entries match on conjugate embeddings, have mean \(C\) in each old fiber, and admit certified approximations. Inverse Fourier interpolation uses these entries only as real target values; the exact relative trace identity comes from the rational sphere. To the polynomial arithmetic cost add the cost of enclosing the normalized entries to \(O(\log N+\log(1/(\epsilon\ell)))\) bits of absolute precision. In particular the table may specify an integer multiplicity at each of the \(s\) relative frequencies and reflect that multiplicity table to the conjugate place. Across repeated extensions, each stage constructs its multiplier independently of every earlier Gram. Embed all multipliers in the final power basis and multiply there. With a common denominator per factor, the coefficient bit lengths of a product are bounded by the sum of those of its factors plus \(O(\log N_{\rm final})\) per multiplication by negacyclic convolution. This keeps the composed map polynomial in the final written dimension and the initial input length.

**Preserving ties and determinant gain.** Relative mean one in (1) gives \(q_{f\bar f}(X^j w)=q(w)\) for every source word. Every mixed word costs at least \((1-\epsilon)(1+\eta)\mu(L)>\mu(L)\). If \(g\) denotes the Gram determinant raised to the reciprocal of the ordinary dimension, then scalar extension preserves \(g\), and multiplication by \(f\) multiplies it by \(|N_{K'/\mathbb Q}(f)|^{2/N}=\mathrm{GM}_{K'}(f\bar f)\) in every ring rank. Consequently the one-step ratio of output to input normalized minimum is at least \(C/[(1+\epsilon)\mathrm{GM}_{K'}(h)]\).

For the degree amplifier with \(M=\lfloor\sqrt{s}\rfloor\), \(\lambda=s+1\), and \(g_j=\sum_{i<s}X^{(sj+1)i}\), take \(h=\lambda+\sum_{j<M}g_j\bar g_j\). Its relative mean is \(C=\lambda+sM\). The nonzero-block count gives mixed energy at least \((C+1)\mu(L)\) before normalization when \(sM^2\le n\). Thus \(\eta=1/C\), \(\ell=\lambda/C\) and \(\epsilon=1/[3(C+1)]\) suffice. The required rounding grid has \(O(\log N)\) bits. If an integral coefficient ideal is required, multiply the output ideal and all words by an integer clearing their denominators. Its known square rescales every energy and the cofactor stays the same. In marked Gram coordinates, the Gram is computed from the known scalar matrix \(f(J')\) and the orthogonal extension Gram. This construction preserves a canonical coefficient presentation whenever the input has one. It does not in general preserve unimodularity.

For a hand check at \(s=2\), the normalized bank is \(H=1+(X+\bar X)/5\). The element \(f=(40+9X)/41\) has relative mean square one because \(40^2+9^2=41^2\). Its nonconstant coefficient in \(f\bar f\) is \(360/1681\). Since \(H\ge3/5\), the relative error is at most \(2|360/1681-1/5|/(3/5)=238/5043<1/18\), as required.

## Choosing a generator

For any fixed dyadic degree \(n\ge8\), let \(d=n/2\), take one embedding per conjugate pair, and put \(\Gamma=\{(\log|\sigma_i u|)_i:u\in R^\times\}\subset H_0=\mathbf1^\perp\). Given a generator \(a\) of a principal ideal, put \(l_i=\log|\sigma_i a|\) and \(z=l-\operatorname{av}(l)\mathbf1\). The squared coefficient norm of the generator \(au\), with \(\gamma=\log|u|\), is exactly
\[
 \frac{\exp(2\operatorname{av}(l))}{d}\sum_{i=1}^d\exp(2(z_i+\gamma_i)).
\]
For **every** fixed positive-definite quadratic norm on \(H_0\), some supplied integral generator \(a\) has a unique closest point of \(\Gamma\) to \(-z\) in that norm whose associated generators are strictly more expensive than another generator.

Indeed, take a shortest nonzero \(\lambda\in\Gamma\) in the chosen norm. At \(z=-\lambda/2\) the two closest choices are \(0,\lambda\). Every other \(\gamma\) has \(\|\gamma-\lambda/2\|^2\ge3\|\lambda\|^2/4\) by the parallelogram identity applied to \(\gamma,\gamma-\lambda\). Perturb \(z\) within their bisector by \(v\in W=\lambda^\perp\cap H_0\), taking the perpendicular in the chosen metric on \(H_0\). Up to the common positive factor, the two physical costs differ by \(2\sum_i e^{2v_i}\sinh(\lambda_i)\). Every \(\lambda_i\) is nonzero: if a unit has absolute value one at one embedding, its product with its conjugate equals one in the field, giving zero at all log coordinates. At most one pair of coordinate functionals \(v\mapsto v_i\) coincides on \(W\), because its annihilator inside \(H_0^*\) has dimension one and distinct unordered pairs give nonparallel differences \(e_i-e_j\). Since \(d\ge3\), at least one singleton term has a nonzero coefficient. Exponentials of distinct linear forms are independent on every open neighborhood, as is seen by restriction to a generic line. Hence arbitrarily small bisector perturbations separate the physical costs. A further small perturbation makes the physically more expensive choice uniquely closest in the quadratic metric. All the strict comparisons persist on an open set. The real subfield is dense in the product of its real completions, so one can approximate \((e^{z_i})_i\) by the embeddings of a totally positive \(a\in K^+\); clearing its denominator preserves the centered logarithms.

This excludes a fixed quadratic closest-vector rule even if the rule uses the entire unit lattice. For prime-power conductor \(m=2n\), Cramer–Ducas–Peikert–Regev give an efficient randomized log-unit rounding algorithm; with a supplied generator its worst-case guarantee is a \(2^{O(\sqrt{m\log m})}\) **length approximation** for ideal SVP. Their planted-generator recovery has separate distributional hypotheses. A regulator specifies the covolume of \(\Gamma\); it supplies no exact optimizer for the exponential cost above. An exact shortest-generator algorithm would return a shortest ideal vector on instances having a minimizing generator. On other principal ideals the shortest-vector search must also consider nonunit multiples of \(a\). [Cramer–Ducas–Peikert–Regev, Theorems 6.3 and 6.5](https://web.eecs.umich.edu/~cpeikert/pubs/logunit.pdf#page=15)
