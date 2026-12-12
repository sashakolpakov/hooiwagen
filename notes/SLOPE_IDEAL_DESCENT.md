# Recovering a half-degree line from the ideal of a relative quotient

Let \(n\ge8\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(\sigma(\zeta)=-\zeta\), and \(F=K^\sigma=\mathbb Q(\zeta^2)\). A nonzero vector \(v\) in a rank-one input determines the quotient \(k=v/\sigma v\) and the fractional ideal \(J=(k)\). Two algorithms pass from \(J\) to a list of \(F\)-lines containing \(vF\). The first uses a determinant-scale list decoder when a relative archimedean ratio is close to a known center. The second has a quasipolynomial bound at every shortest vector whenever a computable condition on the unit group holds. Both use the original metric on the resulting half-degree inputs.

## Getting the ideal from the input

Choose a rational rank-one chart \(I\subset K\) for the input, with \(q(v)=\operatorname{Tr}_{K/\mathbb Q}(\alpha v\bar v)/n\) and \(\alpha\in K^+\) totally positive. The power-basis coefficient metric has identity Gram, and
\[
 P=\alpha I\bar I\subseteq R,\qquad g_I=N(P)^{1/n}=(\det G)^{1/n}.
\]
These data follow from the input by rational linear algebra, also for a nonfree module. For \(0\ne v\in I\), put
\[
 A=(v)I^{-1},\qquad C=A(A+\sigma A)^{-1},\qquad h=\alpha v\bar v .
\]
Valuation by valuation \(C\) is integral and coprime to \(\sigma C\). One has
\[
 J=\frac{I}{\sigma I}\frac{C}{\sigma C},\qquad
 (h)=P A\bar A,\qquad
 \frac{N(h)^{1/n}}{g_I}=N(A)^{2/n}.
 \tag{1}
\]
The common ideal \(A+\sigma A\) drops out of the first equality at every norm. For a shortest \(v\), Minkowski's cube bound gives \(q(v)\le n g_I\). Indeed, in orthonormal Euclidean coordinates a cube with half-edge just above the \(n\)-th root of the covolume contains a nonzero lattice point. AM–GM and (1) then give \(N(C)\le N(A)\le n^{n/2}\). [Rank-one chart and Hermitian content](FOURIER_SQUARE_RECOVERY.md#keeping-the-field-square)

Given a norm budget \(X\), enumerate integral \(C\) of norm at most \(X\), discard \(C+\sigma C\ne R\), and construct \(J\) by (1). This takes \(X^{O(1)}\operatorname{poly}(\beta)\) at bounded error, where \(\beta\) is the written input length. Indeed \(\zeta_K(2)=O(1)\) uniformly in \(n\). For odd primes of residue degree one, sum \(O(n\sum_{k\ge1}(2nk+1)^{-2})=O(1/n)\) in the log Euler product. At residue degree \(f\ge2\) use \(p^f\ge2n+1\) to obtain \(np^{-2f}\le p^{-2}\). The ramified prime over two contributes one fixed factor. Thus there are at most \(O(X^2)\) ideals through \(X\). Enumerate rational primes up to \(X\), factor the cyclotomic polynomial at odd primes by randomized polynomial-time finite-field factorization, and form products in nondecreasing prime-ideal order, extending only when the next norm fits. Each partial product is one of the counted ideals. Trying the entire prime list at each product still gives the displayed bound.

A panel of named primes gives another option, including primes of arbitrarily large norm. On a panel of \(s\) primes a box of exponents up to \(n\log_2 n\) covers every supported \(C\) of a shortest vector. If all panel norms are at least \(Y>1\), total multiplicity is at most \(n\log n/(2\log Y)\). Enumerating that many entries from the panel with repetition costs \((1+s)^{O(1+n\log n/\log Y)}\operatorname{poly}(\beta)\), including the panel in the written input. For panels or other lists constructed during search, include their acquisition cost.

## The relative ratio in coefficient space

For each trial \(J\) with \(J\,\sigma J=R\), construct
\[
      D=(\alpha/\sigma\alpha)J\bar J,\qquad Z=h/\sigma h .
\]
Here \(D\) is a fractional ideal with \(N(D)=1\) and \(D\,\sigma D=R\). For the correct \(J\), the totally positive \(Z\) generates \(D\). In the power-basis coefficient norm \(\|w\|_c^2=\sum_\tau|\tau w|^2/n\), \(D\) has covolume one. Its first canonical filtration term is invariant under the isometry \(w\mapsto\zeta w\), which acts irreducibly on the rational span. Thus its minimum normalized determinant is one. [Semistability argument](BINARY_FORM_DESCENT.md#descent-and-total-running-time)

Fix \(\gamma>1\) constant. Apply the released list decoder to \(D\) around \(1\). It covers every desired \(Z\) such that
\[
       \frac1n\sum_\tau\left(\frac{\tau h}{\tau(\sigma h)}-1\right)^2
                    < \gamma^{-2}.
       \tag{2}
\]
The ideal has a rational basis, Gram and target. Clearing denominators for the call scales its norm and decoding radius together. One may also use any supplied rational field center and the same coefficient radius. For a known totally positive \(s\in K^+\) of absolute norm one, applying the test on \(D/s\) around \(1\) covers \(\|Z/s-1\|_c<1/\gamma\). Include the number and cost of the centers. [Released Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

For every returned value check total positivity, \(Z\,\sigma Z=1\) and \((Z)=D\) exactly. Put \(b=(\sigma\alpha/\alpha)Z\). Its ideal is \(J\bar J\). The deterministic prescribed-generator algorithm applied to \(J,b\) finds \(k\) with \((k)=J,\ k\bar k=b\) if one exists. Two such generators differ by a unit of absolute value one at every embedding, hence by a root of unity. Try all \(2n\) multiples and retain those satisfying \(k\,\sigma k=1\). For each of them form the saturated intersection
\[
                  I\cap\ker_{\mathbb Q}(1-k\sigma).
\]
The kernel is an \(F\)-line by Hilbert 90. For the correct \(k\) it is \(vF\), since \(x=k\sigma x\) is equivalent to \(x/v=\sigma(x/v)\). Integer kernel computation and restriction of the original Gram give the full child with its original lengths. Exact minimization on these children returns a global minimum whenever the ideal list and radius cover a shortest vector. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

One can increase the radius around any supplied center to \(4\cdot2^{2/n}/\gamma\) using two translated ideals. This requires finding one compact norm-one generator of \(J\), whose needed residue is computable with polynomially many bits. The modulus follows from a congruence for every real relative unit. [Two residue classes, implementation and sharpness](RELATIVE_SLOPE_UNITS.md)

For the coefficient decoder a single cut with \(X=n^{O(\log n)}\) and polynomially many centers costs \(n^{O(\log n)}\operatorname{poly}(\beta)\). There is an end-to-end bound of the same form under a stronger branching hypothesis. Suppose every explored node tries polynomially many ideals and centers within that local cost, and some minimizing path stays covered to bounded degree. This includes \(X=n^{O(1)}\) at each node. The released list has bounded cardinality at fixed \(\gamma\). Trying all root multiples and forming the children leaves polynomial branching. Multiplying those branch counts over at most \(\log_2 n\) levels gives \(2^{O(\log^2 n)}\) nodes. Multiplying the number of nodes by the maximum individual decoding cost preserves \(n^{O(\log n)}\operatorname{poly}(\beta)\), with basis-size control as below. This narrower exponent uses the coefficient decoder.

## A log-height bound for every minimum

Take one embedding from each complex-conjugate pair and put \(m=n/2,\ d=m/2\). Write \(\ell(u)=(\log|\tau_i u|)_{i<m}\). Set \(y_i=\tau_i h/N(h)^{1/n}>0\). Its coordinate product is one and its arithmetic mean is at most \(n\) for a shortest vector, by (1). Thus
\[
 m^{-1}\sum_i|\log y_i|
 =2m^{-1}\sum_i\log^+y_i
 \le 2\log(1+n),\qquad
 m^{-1}\|\ell(Z)\|_1\le4\log(1+n).
 \tag{3}
\]
The last inequality subtracts the logs permuted by \(\sigma\). It allows arbitrarily large absolute energies, Gram coefficients and ideal denominators.

Let \(g(\zeta)=\zeta^5\), so \(g\) acts by a cyclic shift on the \(m\) embeddings and \(g^d=\sigma\). Let \(U=R^\times\) and let \(U_c\) be generated by the roots of unity and the circular units \((1-\zeta^a)/(1-\zeta)\) for odd \(a\). The following condition involves only the field. For a nonzero \(p\in\mathbb Z[X]\) of degree less than \(d\), require
\[
       p(g)(1-\sigma)\ell(U)\ \subseteq\ \ell(U_c),
       \qquad L=\sum_{i<d}|p_i| .
       \tag{4}
\]
Search words of at most \(L\) signed powers of \(X\) in \((2d+1)^{O(L)}\) trials. Compute compact generators of \(U\) using the quantum \(S\)-unit algorithm with \(S\) empty. Test (4) on these generators by testing integrality in the circular log basis. Their coordinates are rational with denominator at most the circular index. Packing the full unit log lattice gives the explicit upper bound \((100n^2)^{2n}\) for that index, so rational reconstruction is exact with polynomially many bits of precision. The finite index itself always works as a constant polynomial, but its magnitude enters \(L\). For comparison, \(p=2-X\) has \(L=3\) and determinant \(2^d+1\) on \(\mathbb Z[X]/(X^d+1)\). Thus small coefficients can annihilate abstract modules of large order. Condition (4) is a test on the actual units. [Exact unit coordinates and denominator bound](IDEAL_CLASS_WINDOWS.md) · [Biasse and Song, Theorem 1 and Corollary 1](https://arxiv.org/html/2510.02280v2)

**Recovery under (4).** Given a trial \(J\), use the quantum principal ideal algorithm to obtain a compact generator \(a\) of \(D\), discarding nonprincipal trials. If \(Z\) is a required generator, \(e=Z/a\in U\), and
\[
        \ell(e/\sigma e)=2\ell(Z)-\ell(a/\sigma a).
\]
Consequently \(t-t_0\in\ell(U_c)\) for \(t=2p(g)\ell(Z)\) and known \(t_0=p(g)\ell(a/\sigma a)\). Equation (3) gives \(\|t\|_1/m\le H=8L\log(1+n)\).

Index embeddings by \(5^i\) and put \(M_{ij}=\log|1-\zeta^{5^{i-j}}|\). The circular log basis consists of \(M_{\cdot j}-M_{\cdot0}\) for \(1\le j<m\). Its circulant inverse on the zero-sum space, extended by zero on constants, has entries \(O(\log^3(2n)/n)\). Hence coordinates \(1,\ldots,m-1\) of \(M^\dagger(t-t_0)\) are the integer exponents in this basis. Express \(t\) as a mean of atoms \(0,\pm T e_i\) for integral \(T\) between \(mH\) and \(2mH+1\). Enumerate sequences of
\[
         s=O\!\left((1+H\log^3(2n))^2\log(2n)\right)
\]
atoms. For at least one sequence, applying \(M^\dagger\) to its average gives every coordinate within \(1/4\) of \(M^\dagger t\), by Hoeffding's inequality and a union bound. Subtract \(M^\dagger t_0\) before rounding. The margin permits certified finite-precision arithmetic. The inverse bound follows by decomposing the circular matrix by exact character conductor and bounding the Möbius sums at powers of two. [Inverse bound, precision and sampling argument](CIRCULAR_TOWER_MOVES.md#the-inverse-of-the-circular-log-matrix)

For each trial tuple of exponents, form the indicated linear combination \(w\) of the circular log columns. A correct tuple gives \(w+t_0=2p(g)\ell(Z)\). Project onto the space where \(\sigma=-1\), then solve for \(\ell(Z)\) there. On that \(d\)-dimensional space \(g\) is the signed cyclic shift with minimal polynomial \(X^d+1\), irreducible over \(\mathbb Q\). Thus \(p(g)\) is invertible. Since \(Z\) is totally positive, exponentiating gives its actual conjugates. Inverse Fourier transformation on all odd roots recovers the power-basis coefficients. Round these on a denominator \(b_D\) with \(b_D D\subseteq R\), and run the exact field checks and prescribed-generator step.

Even when \(a\) is a compact product, its logarithms are sums with binary integer weights, so their integer parts need polynomially many bits. The rounded circular exponents also have polynomial bit length. The numerator and denominator entries in the inverse of \(p(g)\) have \(O(d\log(2+L)+\log d)\) bits by the cofactor formula and the row norm bound. A true \(\ell(Z)\) has maximum magnitude at most \(4m\log(1+n)\). Discard reconstructed log vectors outside that bound with one unit of slack before exponentiating. Taking \(O(m\log(2n)+\log b_D)\) fractional bits with the additional guard bits for the written inputs, compact products, and inverse matrix suffices for coefficient error below \(1/(4b_D)\) on a true tuple. Round trial exponents at any ties consistently and rely on the exact field checks. This avoids extracting field roots of degree \(|\operatorname{Res}(p,X^d+1)|\).

Under (4), construction per ideal, including all circular exponent trials, costs
\[
        2^{O((1+L)^2\log^{10}(2n))}\operatorname{poly}(\beta_J),
\]
where \(\beta_J\) includes the written ideal and input chart. In particular a polylogarithmic \(L\) gives a quantum quasipolynomial reduction for **every** shortest vector with a listed ideal. The estimate uses unconditional unit and principal ideal algorithms, with bounded quantum error amplified over the calls. The exponent here is a higher power of \(\log n\) than the one in \(n^{O(\log n)}\). A tree of at most \(\log_2 n\) cuts has quasipolynomial total cost if all explored nodes observe uniform quasipolynomial budgets in the original size and some minimizing path meets the local coverage tests throughout. For bit control, intersect in original coordinates, discard children whose normalized squared determinant exceeds an available incumbent, and reduce the retained bases. [Principal ideal algorithm, Section 8.3](https://arxiv.org/html/2510.02280v2#S8.SS3) · [Input-size bound on a repeated cut](RELATIVE_TARGET_FORMS.md#repeating-the-cut)

## Direct recovery with a complementary norm

Let \(j\) denote complex conjugation, \(\rho=\sigma j\), and \(E=K^\rho\). Suppose a list acquired from the input contains \(t=v\rho v\) for a shortest \(v\). The following alternative to the additive-gap search recovers original words directly. It charges a factor computable from \(t\) and \(I\), including for ideals with very large norm.

Form the ideal \(T=(t)/(I\rho I)\) in \(K\). Discard nonintegral trials. Equation (1) gives \(A\rho A=T\) for the required integral \(A\). Factor \(T\) by quantum integer factorization of its norm and ordinary local prime decomposition. At each \(\rho\)-fixed prime the valuation of \(T\) must be even and prescribes the valuation of \(A\). At each two-prime orbit \(\{P,\rho P\}\), equal valuations \(e\) of \(T\) give the choices \(a,e-a\), \(0\le a\le e\). Thus the exact number of ideal allocations is zero on inconsistent data and otherwise
\[
                  V(T)=\prod_{\{P,\rho P\},\ P\ne\rho P}(1+v_P(T)).
\]
Fixed primes have no effect on \(V(T)\) at any multiplicity. For each allocation \(A\), compute \(J=(I/\sigma I)(A/\sigma A)\) and apply either ratio decoder to obtain candidates for \(Z\).

Set \(D_t=\alpha\rho(\alpha)t\bar t\). The true positive Hermitian value satisfies \(h^2=D_t Z\), because \(\rho h=\sigma h\) and \(h\,\rho h=D_t\). Take the field square roots and retain totally positive ones. Apply the prescribed-generator algorithm directly to \(IA,\ h/\alpha\). Every solution for the given ideal and absolute square is a root-of-unity multiple of the returned generator. Test the \(2n\) multiples for membership in \(I\) and the equation \(v\rho v=t\), and compare their original energies. A minimum with a covered norm, allocation and ratio is among the returned words. This procedure requires zero recursive SVP calls.

With a list of polynomial-bit norms and (4), the total search after acquisition is \(\sum_t(1+V(T))\,2^{O((1+L)^2\log^{10}(2n))}\operatorname{poly}(\beta')\), with \(\beta'\) including the norms. Alternatively the center and distance version uses its determinant-scale decoding cost, with the corresponding ratio coverage hypothesis. These bounds apply at large additive gap and large \(N(C)\) when the norm source and the split-prime allocations are affordable. A uniform bound on the cost of a source with this coverage remains open. [Complementary norm sources, gap search and exact examples](COMPLEMENTARY_NORM_DESCENT.md)

## Measurements at fixed module rank

Let \(L\) now have any fixed ring rank \(r\), with integer dimension \(N=rn\). The input supplies a basis and the invariant integral metric, and \(v\) is a shortest word. One can compute \(r\) independent \(K\)-linear measurements \(x_i=f_i(v)\in R\) with
\[
                     \operatorname{mean}_\tau|\tau x_i|\le 16N^2 .
\]
Use Theorem B(b) on the metric dual \(L^*\), scaling its Gram to clear denominators. The returned \(N\) independent vectors each have length at most \(16N\lambda_N(L^*)\), and transference gives \(\lambda_N(L^*)\|v\|\le N\). Choose \(r\) of these vectors \(w_i\) independent over \(K\). With \(S\) the scalar isometry, define \(f_i(z)=\sum_{b<n}\langle z,S^b w_i\rangle\zeta^b\). This is integral on \(L\), since \(L^*\) is stable under \(S\), and it is \(K\)-linear in \(z\). It is the Hermitian pairing whose normalized trace is the physical pairing. Cauchy–Schwarz at each embedding and then over embeddings gives \(\operatorname{mean}|f_i(v)|\le\|v\|\|w_i\|\). Nondegeneracy makes \(f=(f_i)\) an invertible rational field chart. [Dual transference, Theorem 1](https://cims.nyu.edu/~regev/teaching/lattices_fall_2004/ln/transference.pdf) · [Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L426)

Every nonzero integral measurement \(x\) with \(\operatorname{mean}|x|\le M_0\) has \(\operatorname{mean}|\ell(x)|\le2\log(1+M_0)\). Indeed the mean log is nonnegative by the absolute norm, and the mean positive log is bounded by Jensen's inequality. For the scalar quotient \(k_x=x/\sigma x\), this gives \(\operatorname{mean}|\ell(k_x\bar k_x)|\le8\log(1+M_0)\). Thus the ratio decoders apply with \(\alpha=1\) to measurements even when they are far from shortest in their image ideals. The same bound with \(M_0=32N^2\) covers every sum \(x_i+\eta x_j\) used below.

Try every zero pattern and a nonzero pivot \(x_j\). For each other nonzero coordinate choose \(\eta_i\in\{1,\zeta\}\), trying both values. The slopes of \(x_i\) and \(\eta_i x_j\) will differ for at least one choice, since multiplication by \(\zeta\) negates the slope. Set \(a=k_{x_i},\ b=k_{\eta_i x_j},\ c=k_{x_i+\eta_i x_j}\). In the different-slope case the sum is nonzero and \(c\) differs from both \(a,b\). The identity
\[
        (c-a)\sigma x_i=(b-c)\sigma(\eta_i x_j)
        \quad\Longrightarrow\quad
        x_i/x_j=\eta_i\,\sigma\!\left((b-c)/(c-a)\right)
\]
recovers the full coordinate ratio. The pivot slope recovers \(x_j F\). Consequently slope ideals for at most \(2r-1\) nonzero measurements, decoded at their actual ratios, determine an \(F\)-line in \(K^r\) containing \(f(v)\). Invert \(f\), intersect in the original lattice, and use the restricted metric. If the candidate lists and ratio decoding per measurement cost \(W\), fixed rank charges \(W^{O(r)}\) per cut, including the combinations. In particular (4) with polylogarithmic \(L\) applies at arbitrary integral input energy.

There is also direct fixed-rank recovery. If each nonzero \(x_i\) has a listed complementary norm \(t_i=x_i\rho x_i\), use the allocation algorithm with scalar input ideal \(R\), weight one and the measurement height bound just proved. Combine the resulting \(x_i\)'s, invert \(f\), and check original integral membership and energy. This uses no lower-field SVP oracle. The promises are now on the acquisition and allocation cost for these particular measurements and on the chosen ratio decoder. The measurements themselves are computed from the input in quantum quasipolynomial time.

## A lower bound on the asymmetric cofactor

There are absolute \(a,b>0\) such that, for all sufficiently large \(n\), outside a proportion \(e^{-bn}\) of all ideal classes, **every** representative \(I\) and **every** \(0\ne v\in I\) satisfy
\[
                    N(C)>e^{-an}n^{n/8}.
       \tag{5}
\]
The same conclusion holds if classes are counted only among the canonical unimodular classes \(\mathcal H=(1-j)\mathrm{Cl}(K)\), or just in \(\mathcal T=(1-\sigma)\mathcal H\), where \(j\) is complex conjugation. In the last family one can choose representatives with \(I\bar I=I\,\sigma I=R\).

Indeed the dyadic cyclotomic class numbers and those of their real subfields are odd. In each quadratic extension here, norm after ideal extension is squaring, so extension on the lower class group is injective. Each fixed class \(x\) upstairs satisfies \(x^2=\operatorname{ext}N x\). Odd order implies that \(x\) itself is extended. Applied first to \(j\), this gives \(|\mathcal H|=h^-(K)\), where \(h^-(K)=h(K)/h(K^+)\). For \(\sigma\), its fixed subgroup on \(\mathcal H\) is exactly the extension of \((1-j)\mathrm{Cl}(F)\). Apply the squaring argument to \(x^2\) and note that \(N((1-j)y)=(1-j)N(y)\). Hence
\[
          |\mathcal T|=h^-(K)/h^-(F)= n^{n/8}e^{O(n)} .
\]
Each relative class number is evaluated at its own degree. On \(\mathcal T\), \(1-\sigma\) is squaring and is bijective. A class in \(\mathcal T\) has the asserted representative by taking an ideal of the form \((B/\bar B)/\sigma(B/\bar B)\). One may take \(B\) of Minkowski-bounded norm, giving polynomial-bit representatives and integral unimodular Grams in the canonical metric. [Weber's odd class number theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/26F70340E002627B37E8274675B652DF/S0027763000024119a.pdf) · [Relative class number estimate and canonical metric](IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)

For \(1<X\le n^{n/2}\) put \(s=1+1/\log n\). The number of integral ideals of norm at most \(X\) is at most \(X^s\zeta_K(s)\le X e^{O(n)}\). To see the last bound, use the Euler product. The ramified prime over two contributes \(O(1)\) to \(\log\zeta_K(s)\). At odd residue degree one the rational primes satisfy \(p\equiv1\bmod 2n\), giving \(O(n(2n)^{-s}\zeta(s))=O(\log n)\) after multiplicities. At residue degree at least two use \(O(n\sum_p p^{-2s})=O(n)\). The higher powers of a given prime ideal are absorbed by a uniform constant in its log factor. Finally \(X^{s-1}\le e^{n/2}\).

In additive class notation (1) forces \((1-\sigma)[C]=-(1-\sigma)[I]\). Each small \(C\) therefore supplies just one image class. On all three groups of input classes under consideration the image has at least \(|\mathcal T|\) elements, and every image class has the same number of preimages. Take \(X=e^{-an}n^{n/8}\) and choose \(a\) to absorb the absolute exponential factors. This proves (5). In particular the small-norm enumeration in the first section cannot be a uniform quasipolynomial acquisition rule. Equation (5) allows an algorithm to select large ideals through their arithmetic relation to the particular input.

**Trying the other quadratic subfields.** For all classes, and also within \(\mathcal H\), (5) holds simultaneously for each of the three involutions \(\tau=\sigma,j,\sigma j\), with \(C_\tau=A/(A+\tau A)\). On \(\mathcal H\), \(j\) acts by inversion. The \(\sigma\)-fixed part has order \(h^-(F)\), its complementary part has order \(h^-(K)/h^-(F)\), and squaring is bijective on both. Thus the images of \(1-\sigma\) and \(1-\sigma j\) on \(\mathcal H\) each have order at least \(n^{n/8}e^{-O(n)}\), while \(1-j\) has image all of \(\mathcal H\). Apply the same small-ideal count three times. The fixed-input subgroup \(\mathcal T\) in (5) refers specifically to the \(\sigma\) cut.

There is also a simultaneous limitation on the complementary norm search. In the canonical unimodular metric of \(\mathcal H\), every minimum has \(q\le n\). For each pair of embeddings above \(F^+\) write \(x,y\) for the two values of \(h\), \(H_i=(x+y)/2\), \(g_i=\sqrt{xy}\). Then
\[
 \left(\operatorname{mean}_i|x-y|/2\right)^2
 \le \operatorname{mean}_i(H_i-g_i)\operatorname{mean}_i(H_i+g_i)
 \le 2q\,\bigl(q-\operatorname{mean}_i g_i\bigr).
\]
The first mean is the distance from \(h\) to its half-trace in mean absolute value. The earlier subfield-distance theorem bounds it below by \(c n\) for every minimum on all but an exponentially small fraction of these classes. Hence even supplying the correct complementary norm leaves a gap \(q-\operatorname{mean}_i g_i\ge c^2 n/2\) on that family. Taking the union of exceptions shows that this linear gap and all three cofactor bounds can hold on the same inputs. These estimates concern the hypotheses of the searches. [Subfield-distance theorem](IDEAL_CLASS_MINIMUM.md#distance-from-every-proper-cm-subfield) · [Reconstruction from a complementary norm](COMPLEMENTARY_NORM_DESCENT.md)

## Exact finite replay

In degree 16 take \(I=R\) and \(G_T=T G_0+\mathrm{Id}\), where \(G_0\) is the recorded dyadic Gram of minimum ten. At \(T=2^{20}\), the integer content is one. With \(X=128\) the input search produces 17 candidate slope ideals, the trivial one and 16 choices over 97. Exact enumeration in the real part of each \(D\) to squared radius \(81/100\) yields two totally positive norm-one ratios in total. Exact norm-one enumeration on \(J\) implements the finite prescribed-generator step. It gives four distinct half-degree lines. Minimizing on them gives squared length \(10{,}485{,}763\). The resulting 64 minimizers agree as a set with unrestricted enumeration. The line search takes the Gram and cofactor budget as inputs.

The same example has arbitrarily large primitive squared minimum. All minimum-ten words for \(G_0\) have coefficient norm squared three, and each other word costs at least eleven for \(G_0\). Thus the same minimizers persist for \(T\ge3\), and their squared ratio distance in (2) tends to \(0.67680978\ldots<81/100\). The replay checks the strict limiting inequality by rational arithmetic. Its local calls verify this example in finite dimensions. The asymptotic cost above uses the cited algorithms. [Exact ratio-ideal search](../code/experiments/slope_ideal_descent.py) · [Original degree-16 Gram](../code/experiments/dyadic_counterexample.py)

The same replay tests the fixed-rank alignment in degree eight, on the rank-two form \(4097\|x-(1+\zeta^2)y\|_c^2+4096\|y\|_c^2\). All measurements try \(J=R\) and the two field-defined centers \(1,((1+\theta)/(1-\theta))^2\), where \(\theta=\zeta+\zeta^{-1}\). With \(x+y\), the 32 recovered dimension-four lines have minimum 4097. With \(x+\zeta y\), 32 lines recover all 16 minimizers at 4096. Full-dimensional enumeration checks the set. Here the unrotated coordinate slopes of every winner coincide, as accounted for by the two multiplier choices in the proof.
