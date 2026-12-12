# Searching odd-root evaluation windows from the input

Consider the coefficient norm on the dyadic split-prime input. Let \(n\ge4\) be a power of two, let \(\omega\) have order \(2n\) modulo the prime \(p\), and put \(K=\mathbb Q(\zeta_{2n})\). A physical word is its integer vector of coefficients in the power basis. Write \(q(f)=\sum_i f_i^2\). The native check is \(f(\omega)=0\bmod p\).

Fix an integral reference word \(g\), obtained from the input, and an energy cap \(B\). Both \(g\) and the multiplier below may depend on the prime. Suppose that for some unknown \(\kappa\in\mathbb F_p\) the sequence

\[
       f(\omega^{2k+1})-\kappa g(\omega^{2k+1}),\qquad 1\le 2k+1\le L,
\]

obeys a constant-coefficient linear recurrence of order at most \(r\ge1\) over \(\mathbb F_p\). A recurrence here determines each next term from the preceding terms wherever that next term belongs to the window. Its coefficients, nodes, amplitudes, and the window values themselves are all unavailable to the search. The initial terms may include a transient. Assume \(L\le2n-1\). Any unknown multiplicative Galois reindexing of the whole window can be included by trying the \(n\) odd residues modulo \(2n\) on the input and transporting answers back.

## An input-computable threshold

Set

\[
\begin{split}
 D&=r+1,\qquad D'=3r+1,\qquad M=\sqrt{n\max(1,B,q(g))},\\
 C&=D!(2M)^D,\qquad W=(2D+1)!\,C^{\,2D+1},\\
 J&=\{j\ge1:\ j\text{ odd},\quad 5(24r+1)j\le L\}.
\end{split}
\]

It suffices that

\[
       p^{|J|}>\max\{W,\ D'! M^{D'}\}^{\,n}.                 \tag{1}
\]

One may round \(M\) up and check the integer inequality directly. For \(\log p=\Theta(n)\) and polynomial \(B,q(g)\), a window of odd exponents up to \(O(r^3\log(nr\max(2,B,q(g))))\), with a sufficiently large absolute constant, suffices whenever this fits below \(2n\).

Under (1), every qualifying physical \(f\) through the cap differs from a rational multiple \(\beta g\) on at most \(r\) coordinates. If \(g\) has at most \(2r\) nonzero coefficients, this also gives \(|\operatorname{supp}f|\le3r\).

Consequently there is a quasipolynomial input-only search for a covered minimum when \(r\) is polylogarithmic and the input reference menu has quasipolynomial cost. The running time on a native polynomial cap can be bounded by \((n(1+\sqrt B))^{O(r)}\operatorname{poly}(\log p,\operatorname{bits}(g),n)\) per reference. This conclusion permits a dense correction target and charges for choosing its unknown multiplier.

There is also a local-window version. Replace \(J\) in (1) by *any* collection of distinct odd residues modulo \(2n\). At each \(j\) require the same recurrence promise only for the local terms \(f(\omega^{j(2k+1)})-\kappa_jg(\omega^{j(2k+1)})\) with \(2k+1\le5(24r+1)\). Both the multiplier and the recurrence may change from one base to the next. The search needs neither their values nor the identities of the qualifying bases. The proof uses a separate reduction at each \(P_j\), so the identical norm inequality applies. In particular, at native height more than \(O(r^2\log(nr\max(2,B,q(g))))\) qualifying bases suffice, with the constant given by (1).

## Proof

For odd \(a\) let \(\sigma_a\zeta=\zeta^a\), and write \(P_j\) for reduction \(\zeta\mapsto\omega^j\). Distinct odd \(j\) in the window give different degree-one primes above \(p\). Every complex embedding of \(f\) or \(g\) has magnitude at most \(M\) by Cauchy–Schwarz.

For \(b=1,3,5\) form the following matrix pencil **in the proof**, over \(K[Z]\),

\[
 C_b(Z)_{uv}=
    \sigma_{b(2(u+v)+1)}f-Z\,\sigma_{b(2(u+v)+1)}g,\qquad 0\le u,v\le 6r .
\]

Every size-\(D\) minor of all three matrices vanishes at \(Z=\kappa\) modulo each \(P_j\) for \(j\in J\). Indeed the original recurrence has a forward companion realization of dimension at most \(r\). Decimating the sequence by an odd positive step \(bj\) replaces the state transition by its \(bj\)-th power, with an initial shift \((bj-1)/2\). The resulting Hankel matrix factors through this state space. The definition of \(J\) puts every entry within the supplied recurrence interval. Invertibility of the state transition is unnecessary.

The minors are polynomials of degree at most \(D\). Every coefficient of each minor has magnitude at most \(C\) in every embedding. Suppose the minors had no common zero over \(\overline K\). Then one could express 1 as a combination of them with multipliers of degree at most \(D\). For this elementary univariate fact, take a nonzero minor and a \(K\)-linear combination of the others avoiding every root of the first. Such a combination exists since \(K\) is infinite. Apply polynomial Bézout to the two, treating a nonzero constant separately.

Coefficient comparison gives a consistent linear system with at most \(2D+1\) rows. Solving on independent columns and rows and clearing by the resulting nonzero determinant gives

\[
                  0\ne\delta=\sum_i A_i(Z)M_i(Z)
\]

where \(M_i\) are the minors, \(A_i\in\mathbb Z[\zeta][Z]\), and \(\delta\) has magnitude at most \(W\) in every embedding. Reduction at \(Z=\kappa\) at every \(P_j\) forces \(p^{|J|}\mid N_{K/\mathbb Q}\delta\), contradicting (1). Thus all three pencils have a common parameter of rank at most \(r\) in characteristic zero.

For rational physical coefficients \(v\), the square matrix \((\sigma_{2(i+j)+1}v)_{0\le i,j\le3t}\) has rank at most \(t\) if and only if \(v\) has at most \(t\) nonzero coefficients. The finite prefix length is important. The proof uses Galois decimation by three, then a trace of roots of unity back to the power basis. It includes repeated nodes and singular recurrences. [Finite Hankel proof](FINITE_HANKEL_RIGIDITY.md)

If \(g\) has support greater than \(2r\), apply that fact at \(t=2r\). The matrix multiplying \(Z\) in each \(C_b\) has rank greater than \(2r\), since each is a Galois conjugate of the first. Two distinct rank-\(\le r\) parameters for any one pencil would give a difference of rank at most \(2r\), a contradiction. Therefore the common parameter \(\beta\) is unique even over the algebraic closure. It lies in \(K\). The rank loci of \(C_3,C_5\) are the images of that of \(C_1\) under \(\sigma_3,\sigma_5\), so both fix \(\beta\). These automorphisms generate the dyadic Galois group. Indeed 5 generates the residues congruent to 1 modulo 4 and 3 supplies the other coset. It follows that \(\beta\in\mathbb Q\). The leading \((3r+1)\)-square block of \(C_1(\beta)\) now belongs to the rational physical word \(f-\beta g\). The same finite Hankel theorem gives the claimed \(r\) exceptional coefficients.

In the small-support case every decimated \(g\)-sequence has Hankel rank at most \(2r\), by its explicit physical exponential expansion. Hence the decimated \(f\)-sequence has rank at most \(3r\) modulo each \(P_j\). Use the matrix \((\sigma_{2(u+v)+1}f)_{0\le u,v\le9r}\). Its largest required odd exponent is \(36r+1\) before decimation, within the bound defining \(J\). Each size-\(D'\) determinant vanishes at every \(P_j\) and has conjugates bounded by \(D'!M^{D'}\). By (1) it vanishes in \(K\). Applying the theorem at \(t=3r\) shows that \(f\) has support at most \(3r\). At a common algebraic point \(\beta\) of the original pencils, the formal physical coefficients \(f_i-\beta g_i\) can therefore be nonzero on at most \(5r\) indices. The \(6r+1\) rows of the physical Vandermonde on those indices give full column rank, so \(\operatorname{rank}C_1(\beta)\) is exactly their number. This gives at most \(r\) errors. Solving the rational equations \(f_i=\beta g_i\) outside these indices gives a rational multiplier.

## Selection and total cost

In the dense-reference case some nonzero \(g_i\) is outside the exceptional coordinates. Try all rational numbers \(a/g_i\) for all such candidate indices and all integers \(|a|\le\sqrt B\). For each distinct number try subsets of at most \(r\) coordinates. On the complement require the scaled reference to be integral and within the cap. On the subset enumerate integral coefficients through the remaining cap. Check the original nonzero word, energy and syndrome. For the sparse-reference case use ordinary support search through \(3r\) positions. This covers every qualifying original word without evaluating its unknown moments. Numerical coefficient enumeration can instead be replaced by exact SVP on the original lattice intersected with the rational span of \(g\) and the chosen coordinate axes, or just the chosen axes in the sparse case.

A chain of single-reference updates also admits a total bound. If each step gives a rational rescaling followed by changes on at most \(r_j\) positions, its output differs from a rational multiple of the first reference on at most \(\sum_j r_j\) positions. Signed coordinate permutations from a known group of polynomial order can be interleaved by trying the final group action on the seed. A step through a sparse reference can restart with a zero seed and a \(3r_j\) support budget. These claims follow by composing the affine expressions and taking the union of the transported exceptional supports. Each application still requires its own recurrence and cap hypotheses.

For any reference menu, a verified physical hit supplies an upper bound. Exhausting the stated searches through a cap excludes every qualifying window in that menu if no physical word is found. An arbitrary dense minimum need not be close to a rational multiple of an available reference. For the zero reference, the native dense family already requires linearly many coefficient positions. The outstanding uniform step is acquiring a reference that covers a minimum, or exploiting the branch in which the odd-root windows all have high rank. [Dense native inputs](FOURIER_SHELL_SELECTION.md)

## Several references with unknown coefficients

Let the input give integral words \(g_1,\ldots,g_k\), with \(k\ge1\). Put \(s=(k+1)r\). At an odd base \(j\) suppose that, for one vector \(v_j\in\mathbb F_p^k\), the terms
\[
 f(\omega^{j(2i+1)})-\sum_l (v_j)_l g_l(\omega^{j(2i+1)})
\]
obey a recurrence of order at most \(r\) for \(2i+1\le 5^k(12s+1)\). Local vectors and recurrences can differ between bases. One may also use a single longer recurrence window that contains these decimations. The algorithm receives the references. The bases, recurrence coefficients and fitted vectors are unnecessary.

Here is an explicit sufficient number of distinct qualifying bases \(J\). Round \(M=\sqrt{n\max(1,B,\max_l q(g_l))}\) up to an integer, and set
\[
 D=r+1,\quad C=D!((k+1)M)^D,\quad
 T=2(3D)^k+3D,\quad N=\binom{T+k}{k}.
\]
Suppose
\[
                   p^{|J|}>(N!\,C^{3N})^n.                    \tag{2}
\]
Then there is an \(\alpha\in\mathbb Q^k\) such that \(f-\sum_l\alpha_lg_l\) has support at most \(r\). For fixed \(k\), polynomial reference energies and the native prime scale, the required number of bases is polynomial in \(r\) and \(\log(nB)\). For larger \(k\), (2) can exceed the available number of bases. The one-reference bound (1) is sharper.

For the proof use the square matrices of size \(3s+1\)
\[
 C_b(v)_{uv'}=\sigma_{b(2(u+v')+1)}f-\sum_l v_l\sigma_{b(2(u+v')+1)}g_l
 \quad(0\le u,v'\le3s),\qquad b=3^a5^c,\quad a,c\ge0,\quad a+c\le k.
\]
At each qualifying prime all size-\(D\) minors vanish at the same local vector by companion decimation. A minor has total degree at most \(D\) and coefficient absolute sum at most \(C\) at every complex embedding. If the minors have no common algebraic point, their cubes generate 1. A nonzero constant gives the certificate directly. Otherwise discard zero polynomials and apply the effective weak Nullstellensatz to the cubes. Every degree is between 3 and \(3D\), so Corollary 1.9 gives a certificate whose products have degree at most \(T\), including the univariate case. Comparing coefficients requires at most \(N\) rows. An independent square minor clears the denominators, yielding a nonzero integral constant of magnitude at most \(N!C^{3N}\) at each embedding. It vanishes modulo every qualifying prime, contradicting (2). Choose a common algebraic point \(\beta\). [Kollár, Sharp Effective Nullstellensatz](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Kollar/kollarnullstellen.pdf)

A sharper height test makes logarithmically many references possible. There are at most \(Q_0=\binom{k+2}{2}\binom{3s+1}{D}^2\) minors. Their joint absolute logarithmic coefficient height is at most \(\log C\), since all coefficients are integral and every archimedean embedding satisfies the bound above. Apply the number-field arithmetic Nullstellensatz directly to the minors. If they have no common point, it provides a nonzero integral constant in their ideal of absolute logarithmic height at most the following deliberately enlarged bound,
\[
 H=4^k k(k+1)D^k\bigl(\log C+\log Q_0+(k+7)D\log(k+1)\bigr).
\]
Constant systems can be handled by taking any nonzero minor. The logarithm of the absolute norm of the certificate constant is at most \(nH\). Consequently \(|J|\log p>nH\) also suffices, and one can use the smaller of \(H\) and \(\log(N!C^{3N})\) in all the tests. [Krick, Pardo and Sombra, Theorem 3.6](https://arxiv.org/pdf/math/9911094#page=38)

Choose a finite Galois extension \(E/\mathbb Q\) containing \(K\) and \(\beta\). For \(i\le k\) let \(A_i\) be the affine hull over \(E\) of \(\gamma\beta\) for all \(\gamma\in\operatorname{Gal}(E/\mathbb Q)\) whose restriction to \(K\) is \(\sigma_{3^a5^c}^{-1}\) with \(a+c\le i\). Each such point gives \(\operatorname{rank}C_1(\gamma\beta)\le r\), by applying \(\gamma\) to the corresponding matrix. The hulls are nested. Equality at one step makes the hull stable under every lift of each inverse generator, and it is already stable under the kernel of restriction. The finite group generated by these elements is the full Galois group. If all the first \(k\) inclusions are strict, \(A_k=E^k\) by dimension. In either case \(A_k\) contains the entire orbit of \(\beta\).

The hull \(A_k\) equals the full-orbit hull. It is Galois invariant, hence defined over \(\mathbb Q\). For example, take the reduced row echelon basis for the linear equations on the homogenized points \((1,v)\). Uniqueness fixes its coefficients under the full Galois group. Rational points are therefore dense in this nonempty affine space. Each point is an affine combination of at most \(k+1\) of the original low-rank parameters, so \(\operatorname{rank} C_1(v)\le s\) throughout the hull.

For each physical index \(i\), consider the affine linear form \(f_i-\sum_l v_l g_{l,i}\). Choose a rational point of the hull avoiding the zero of every such form that does not vanish identically there. The finite Hankel theorem at \(s\) bounds this point's physical support by \(s\). Its support thus contains the support of **every** formal residual on the hull, including at the algebraic point \(\beta\).

At \(\beta\), let \(I\) be this residual's actual support. The matrix \(C_1(\beta)\) factors as \(V D_I V^{\mathsf T}\), with \(V_{ui}=(\zeta^{2i})^u\) for \(i\in I\) and invertible diagonal entries \(\zeta^i(f_i-\sum_l\beta_lg_{l,i})\). Since \(|I|\le s\), the \(3s+1\) rows give full column rank for \(V\), and the matrix product has rank exactly \(|I|\). Its rank at the common point is at most \(r\). The linear equations saying the residual vanishes outside \(I\) have rational coefficients and a solution over \(E\). Gaussian elimination gives a rational solution \(\alpha\). This proves the sharp error budget \(r\), including the case of dependent references and infinitely many admissible parameters.

For every subset \(S\) of at most \(r\) coordinates, intersect the original native lattice with \(\operatorname{span}_{\mathbb Q}(g_1,\ldots,g_k,e_i:i\in S)\). HNF and exact SVP in dimension at most \(k+r\) find its minimum whenever the intersection is nonzero. Taking the least result costs \(n^{O(r)}2^{O(k+r)}\) times a polynomial in input bits with deterministic single-exponential exact SVP. If the model contains an original minimum, at least one of these intersections contains it. This bound accounts for the full unknown reference mixture. [Micciancio and Voulgaris, exact SVP](https://eccc.weizmann.ac.il/report/2010/014/)

For example, hold \(r\) fixed, let \(k\le c\log n\) for a positive constant \(c<1/\log(20D)\), and use polynomial energy bounds on the word and references. Throughout the native prime range, the sufficient number of bases is \((4D)^k\operatorname{polylog}(n)\). Even taking them consecutively at the start of the odd-index sequence uses a longest exponent at most \((20D)^k\operatorname{polylog}(n)=o(n)\). Thus recurrence coverage by a single such prefix already gives a **polynomial-time** physical search in this regime. If the \(k\) active references may be any subset of an input-generated dictionary of size \(m\), enumerating those subsets multiplies the cost by at most \((m+1)^k\). This is quasipolynomial for quasipolynomial dictionary size and logarithmic \(k\), provided dictionary construction is charged within that budget.

### When the local test is equivalent to a physical correction

Let \(G_{il}=g_{l,i}\) be the integer reference matrix. Suppose every nonzero square minor of \(G\) of size at most \(k\) has magnitude less than \(p\). A sufficient input-only test is
\[
                    k!\max(1,\max_{i,l}|G_{il}|)^k<p .
\]
This holds eventually for native \(\log p=\Theta(n)\), polynomial coefficient heights and polylogarithmic \(k\). If a rational mixture fits \(f\) outside a set \(S\) of at most \(r\) coordinates, solve the consistent rational system on the complement of \(S\). Use an invertible minor of its rank and set free variables to zero. This gives a solution whose denominator is prime to \(p\), including the rank-zero case. Its reduction gives one multiplier vector valid at **every** odd base. The residual sequence at each base is a sum of at most \(r\) geometric sequences, so it obeys a recurrence of order at most \(r\) for every window length.

Consequently either all \(n\) bases qualify with a common multiplier vector, or at most \(\lfloor n\min\{H,\log(N!C^{3N})\}/\log p\rfloor\) bases can qualify even with different local vectors. This is informative when the latter bound is smaller than \(n\). Exhausting the sparse-coordinate subspace searches through \(B\) without a hit certifies that second bound simultaneously for every affordable nonzero native word relative to these references. Words outside the recurrence family still enter the original minimum problem.

## Input-only correction replay

The classical sweep uses the first twelve split primes at or above \(2^{n/4}\) for each of \(n=32,64\). It generates native and syndrome-embedding LLL rows, then punctures and rounds a fixed number of rows. The initial two-coordinate search required reference support greater than four and found no improvement. After that run, the sweep added a one-coordinate search with support greater than two. The one-coordinate search improved two native-basis incumbents from 5 to 4. In one of these two cases, the augmented pool already contained a shortest word. [Reproducible sweep](../code/experiments/odd_moment_reference_search.py)

For \((n,p,\omega)=(64,75521,38806)\), the best native word anywhere in the augmented reference pool had energy 5. Removing coordinate 11 from a syndrome-embedding row gives
\[
 g=-X^{12}+X^{14}+X^{37},\qquad g(\omega)=57107=\omega^{58}\pmod{75521}.
\]
The search acquires the coordinate from the syndrome and returns \(g-X^{58}\) of energy 4. A separate check after the sweep rules out every nonzero native word of energy at most 3. Over the 24 inputs, acquisition used 120 LLL calls, 336,032 one-edit residue queries and 404,672 two-edit hash queries. The replay tests the sparse physical reconstruction and reference menu. It supplies no lower bound on the fraction of arbitrary inputs covered by that menu.

A second check tested two-dimensional spans with one unknown edited coordinate. It took the first twelve input-generated directions in each of two menus on seven degree-64 inputs. The search priced 924 pairs with zero edits and the same pairs with one edit. It found no strict improvement over the individual and zero-edit controls. On \(p=67073,\omega=1266\) the best returned energy was 5 and the independent check gave 4. This is an explicit missed minimum for the chosen menus. [Joint reference replay](../code/experiments/odd_moment_reference_pairs.py)
