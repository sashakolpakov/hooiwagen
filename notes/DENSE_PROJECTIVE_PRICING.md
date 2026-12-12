# Pricing dense modular ratio lists by one polynomial

On the native coefficient lattice there is a deterministic classical way to process a positive density of correct ratio predictions at once. It avoids choosing their positions. Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(q(x)=\sum x_i^2\), and \(I\subset R\) be the input ideal. Take a split prime \(p\ge2^{n/4}\) with its roots supplied. Fix a Galois automorphism \(\sigma\) and write \(d=[K^{\langle\sigma\rangle}:\mathbb Q]\).

At each of the \(n\) roots there are at most \(b\) supplied projective points in \(\mathbb P^1(\mathbb F_p)\). Suppose \(f\ne0\) is a minimum of \(I\), \(q(f)\le B=\operatorname{poly}(n)\), and the evaluation of \((f,\sigma f)\) lies on a listed line at at least \(\alpha n\) roots. The lists can have different entries at every root. They use ordinary coefficient evaluations; the zero pair lies on every listed line. For fixed \(b,\alpha>0\) the construction below makes a single interpolation lattice, extracts at most a constant number of field elements, and solves integer SVP in dimension at most \(d\) for each. For \(d=O(1)\) the total bit cost is polynomial. Obtaining lists with the stated agreement is a separate requirement.

Choose a fixed positive degree \(k\) with \(b/(k+1)<\alpha\). For \(H(X,Y)=\sum_{j=0}^k h_jX^jY^{k-j}\) impose
\[
                  H_\rho(u,v)=0\bmod p
\]
for each listed projective point \([u:v]\) at \(\rho\). Here \(H_\rho\) evaluates the coefficients of \(H\) at \(\rho\). Homogeneity makes the equation independent of the representative. In coefficient coordinates these are at most \(nb\) linear congruences on \(R^{k+1}=\mathbb Z^{n(k+1)}\). The solution lattice has full rank \(D=n(k+1)\), covolume at most \(p^{nb}\), and a polynomial-bit HNF basis. Finite-field elimination constructs this basis without scanning the field.

For any fixed \(\epsilon>0\) choose a sufficiently large **fixed** power-of-two block size \(\beta\). Slide reduction with constant reduction tolerance gives a nonzero coefficient vector \(h\) satisfying
\[
       \|h\|_2\le \exp\!\left(O(D\log(2\beta)/\beta)\right)
                      p^{b/(k+1)}
                 \le p^{b/(k+1)+\epsilon}.
\]
The second inequality uses \(D=n(k+1)\), \(p\ge 2^{n/4}\), and the choice of \(\beta\) as a function of \(k,\epsilon\). For \(n\ge\beta\), \(\beta\) divides \(D\). There are polynomially many reduction steps and exact block SVP calls, each in fixed dimension, with polynomial bit cost. Bounded smaller degrees can be solved directly. [Gama and Nguyen, slide reduction](https://www.di.ens.fr/~pnguyen/pub_GaNg08b.htm) · [Li and Nguyen, Theorem 2.1 and the algorithm following it](https://doi.org/10.1112/S1461157014000333)

Take \(0<\epsilon<\alpha-b/(k+1)\). Every embedding of \(f\) or \(\sigma f\) has modulus at most \(\sqrt{nB}\). Every embedding of a coefficient \(h_j\) has modulus at most \(\sqrt n\|h\|_2\). Therefore
\[
 \left|N_{K/\mathbb Q}\bigl(H(f,\sigma f)\bigr)\right|^{1/n}
 \le (k+1)\sqrt n\,(nB)^{k/2}\|h\|_2 <p^\alpha
\]
for all sufficiently large \(n\). On every correct root, homogeneity and the imposed congruence give \(H(f,\sigma f)=0\bmod\mathfrak p_\rho\). A nonzero value has absolute norm at least \(p^{\alpha n}\), so the value is exactly zero in \(K\). The strict bound is also directly checkable from the constructed coefficients, \(B\), and the integer agreement threshold on a finite input.

The formal polynomial \(H\) is nonzero. Dehomogenize at \(Y=1\) and factor over \(K\). Since \(\sigma f\ne0\), the ratio \(f/\sigma f\) is one of at most \(k\) field roots. For each field root \(z\), solve \(x=z\sigma x\) by rational linear algebra and intersect with the original \(I\). Any nonzero solution space is a line over \(K^{\langle\sigma\rangle}\), since the quotient of two nonzero solutions is fixed by \(\sigma\). Solve exact SVP in each nonzero intersection and keep the least original energy. This costs \(2^{O(d\log(2+d))}\operatorname{poly}(S)\) in total for fixed \(b,\alpha\). No agreeing root, correct transition value, or modular normalization was selected in constructing the polynomial. The unknown original minimum is used only in the coverage proof. [A. K. Lenstra, polynomial-time factorization over number fields](https://ir.cwi.nl/pub/2541/2541D.pdf)

The [twisted-module search](PROJECTIVE_RESIDUE_DESCENT.md) uses fewer correct transitions, at the cost of searching small subsets. The interpolation argument instead needs positive-density agreement and bounded list size. Neither bound establishes that lists computed from an arbitrary native prime satisfy its agreement condition.

## A polynomial-time theorem for arbitrary invariant metrics

Let \(L\) be a projective \(R\)-lattice of fixed rank \(r\), given by an integer basis, a positive definite rational Gram matrix \(G\), and the integral matrix \(J\) of multiplication by \(\zeta=\zeta_{2n}\). Assume \(J\) is an isometry. Write \(q(x)=\|x\|_G^2\), \(\mu=\min_{0\ne x\in L}q(x)\), and \(S\) for the input bit length. Take a supplied split prime \(p\ge 2^{n/4}\) and its \(n\) roots. At each root \(\rho\), supply at most \(\ell\) **values** in \(L/\mathfrak p_\rho L\), where \(\mathfrak p_\rho=(p,\zeta-\rho)\). Use the actual module quotient, including at a prime dividing an input ideal.

**Theorem.** Fix \(\ell,r\) and \(0\le e<1/4\). Suppose that for some global minimum \(f\) there is a single \(c\in\mathbb F_p^\times\) such that the lists contain \(cf\bmod\mathfrak p_\rho L\) at \(s\ge n/(\log(2n))^e\) roots. A deterministic classical algorithm returns a shortest vector in \(\operatorname{poly}(n,S)\) bit operations. The lists may include zero. A common \(c\) gives a valid transition line across two correct roots; independent scalings at the two roots would require an additional relative-scale prediction. The agreement assumption concerns one minimum. The cost of constructing a predictor must be added when the lists are generated by a separate algorithm.

### Short integral coordinates in the supplied metric

Put \(\beta\) equal to the largest power of two at most \(\log n/\log\log n\) for sufficiently large \(n\), and set \(\epsilon_n=(\log\log n)^2/\log n\). In every application below the lattice dimension \(D'\) is a multiple of \(n\), hence of \(\beta\). Slide reduction at constant tolerance returns a nonzero vector of length at most
\[
       \exp(O(D'\epsilon_n))\,\operatorname{covol}(\Lambda)^{1/D'} .
\]
Its polynomial number of exact block-SVP calls costs polynomial time. In each block clear the rational Gram denominators, enforce nonzero by the \(2\beta\) signed coordinate cases, and minimize the quadratic objective through a signed basis-vector energy bound. The inverse Gram matrix bounds the coordinate box with polynomial encoding length. Bounded quadratic integer minimization costs \(2^{O(\beta\log(2+\beta))}\operatorname{poly}(S,D')\), polynomial with this \(\beta\). A rational Gram can also be supplied to slide reduction through an ordinary rational Euclidean basis. Factor the Gram as \(U^t\operatorname{diag}(d_i)U\) by exact rational elimination, replace each \(\sqrt{d_i}\) by a dyadic number between it and twice it, and clear a common denominator. After undoing that denominator, lengths and normalized covolumes increase by at most two. Use the exact original Gram for orthogonal projections and final minimization. [Gama and Nguyen, slide reduction](https://www.di.ens.fr/~pnguyen/pub_GaNg08b.htm) · [Hildebrand and Köppe, Theorem 1.1](https://arxiv.org/abs/1006.4661)

Write \(L^*=\{\phi:\langle\phi,L\rangle_G\subseteq\mathbb Z\}\). Construct \(r\) vectors in \(L^*\), independent over \(K\), as follows. Let \(V\) be the real span of the root rotations of the vectors already chosen, and project \(L^*\) onto \(V^\perp\). This rational lattice has dimension \(D'=n(r-j)\) after \(j\) choices. Its Euclidean dual is \(L\cap V^\perp\), whose nonzero squared minimum is at least \(\mu\). Minkowski's theorem bounds the normalized covolume of the projected dual lattice \(\operatorname{proj}_{V^\perp}L^*\) by \(\sqrt{D'/\mu}\). Slide reduction gives a nonzero projected point at this scale times \(\exp(O_r(n\epsilon_n))\). Lift it to \(L^*\) by integer linear algebra. Express its component in \(V\) in the basis of the \(nj\) earlier rotations and subtract the nearest integer multiple of each basis vector in these coordinates. The remaining component has length at most \(nj/2\) times the largest earlier length. The lift stays independent of the earlier choices. As \(r\) is fixed, all resulting covectors satisfy
\[
                \sqrt\mu\,\|\phi_i\|_G\le \exp(O_r(n\epsilon_n)).
\]
This construction uses neither \(\mu\) nor a free \(R\)-basis. Its fixed number of projection, HNF and lifting operations has polynomial bit complexity.

Turn each covector into the integral \(R\)-linear observable
\[
        \chi_i(x)=\sum_{j=0}^{n-1}\langle J^j x,\phi_i\rangle_G\,\zeta^{-j}\in R .
\]
The identity \(J^n=-I\) gives \(\chi_i(Jx)=\zeta\chi_i(x)\). Replacing \(\phi_i\) by \(J\phi_i\) multiplies the observable by \(\zeta^{-1}\), and its constant coefficient recovers the original pairing. Thus the \(\chi_i\) form a \(K\)-coordinate system on \(K L\). For a minimum \(f\), all embeddings satisfy
\[
           |\tau\chi_i(f)|\le n\sqrt\mu\,\|\phi_i\|_G
                             \le p^{O_r(\epsilon_n)} .
\]
The same bound holds for any Galois conjugate. It is independent of the height of \(G\).

### Finding a line from the agreeing roots

Try the automorphisms \(\sigma(\zeta)=\zeta^a\) of order greater than \(n/(8(\log(2n))^e)\). For the correct-root set \(T\), the sum of \(|T\cap\sigma^{-1}T|\) over the Galois group is \(s^2\), since it acts regularly on the roots. In \(C_2\times C_{n/2}\) at most \(s/4\) elements have order at most \(s/8\). Each contributes at most \(s\). Some tried \(\sigma\) of order greater than \(s/8\) therefore has at least \(s^2/(2n)\) correct transitions. Each tried fixed field has degree \(O((\log(2n))^e)\). [Twisted local quotients and overlap count](PROJECTIVE_RESIDUE_DESCENT.md)

On the twisted double use the \(2r\) field coordinates \((\chi_i(u),\sigma\chi_i(v))_{i=1}^r\), with \(b\cdot(u,v)=(bu,\sigma^{-1}(b)v)\). At \(\rho\) the second coordinates come from the supplied quotient at \(\rho^a\). Try all pairs of list values at these two sites, using the induced reductions of the integral observables. Fix a pivot coordinate and one other coordinate. Each list pair projects to two field entries modulo \(p\). Impose the binary homogeneous interpolation congruence above for each nonzero projected pair. A projected pair \((0,0)\) satisfies every positive-degree homogeneous equation automatically. Thus the polynomial vanishes modulo \(\mathfrak p_\rho\) at the two actual signal coordinates on every correct transition, including those where just the pivot vanishes.

Use degree \(k=\lceil\sqrt{\log(2n)}\rceil\). There are at most \(n\ell^2\) scalar congruences per binary form. The full-rank coefficient lattice has dimension \(n(k+1)\) and covolume at most \(p^{n\ell^2}\). The preceding slide bound gives a formally nonzero \(H\) with \(\|H\|_2\le p^{\ell^2/(k+1)+O((k+1)\epsilon_n)}\), measuring its integral coefficient vector. Evaluate on the two chosen coordinates of \((f,f)\). The bound on their embeddings gives
\[
 \log_p \max_\tau|\tau H(\text{signal coordinates})|
 \;\le\; \frac{\ell^2}{k+1}+O_r((k+1)\epsilon_n)
 \;=\;O_{r,\ell}\!\left(\frac{(\log\log n)^2}{\sqrt{\log n}}\right)
\]
when the value is nonzero. Here the coefficient embedding factor \((k+1)\sqrt n\) contributes only \(O(\log(nk)/\log p)\). For fixed \(e<1/4\) the displayed bound is strictly smaller than \(s^2/(2n^2)\) for all sufficiently large \(n\). The norm of a nonzero algebraic integer vanishing at those distinct correct transitions is at least \(p^{s^2/(2n)}\). Consequently every binary form so computed vanishes exactly on the signal for the successful \(\sigma\).

Try each of the \(2r\) pivots and put the pivot in the denominator of every ratio. Some pivot is a nonzero field element on \((f,f)\). For that pivot, dehomogenizing each binary form gives a nonzero polynomial of degree at most \(k\) having the true coordinate ratio as a root in \(K\). Factor over \(K\) and try all joint tuples of its field roots, at most \(k^{2r-1}\) tuples per pivot. Invert the \(K\)-coordinate map to obtain each twisted field line. Intersect it rationally with the diagonal and then with \(L\) in the first coordinate by HNF. For any nonzero diagonal point \((x,x)\) on that line, a second diagonal point has the form \((a x,\sigma^{-1}(a)x)\) with \(\sigma(a)=a\). The intersection therefore has integer rank at most the fixed-field degree. Solve each nonzero leaf with the exact input metric and return the least verified energy. One leaf contains \(f\). [Polynomial-time number-field factorization](https://ir.cwi.nl/pub/2541/2541D.pdf) · [Exact diagonal intersection](PROJECTIVE_RESIDUE_DESCENT.md#diagonal-recovery-and-the-leaf-cost)

There are at most \(n\) automorphisms and polynomially many coefficient, factorization and linear algebra operations, all on polynomial-bit inputs. For leaf dimension \(d=O((\log(2n))^e)\), the factor \(2^{O(d\log(2+d))}\) in exact SVP is polynomial in \(n\). Bounded smaller \(n\), including the Gaussian and rational endpoints of the tower, can use exact SVP in the original dimension. This proves the claimed deterministic cost under the supplied list agreement.

A degree-eight replay supplies two guesses at each root, with the true ratio present at six of the eight roots. The interpolation step takes all sixteen guesses. Factoring the resulting cubic over the cyclotomic field gives three Gaussian leaves with squared minima \(5,257,257\). Direct enumeration in the input ideal independently verifies five. The replay uses planted lists. [Exact interpolation and factorization replay](../code/experiments/twisted_price_replay.gp)
