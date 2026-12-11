# Recovering cyclotomic words from odd power sums

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), let \(R=\mathbb Z[\zeta_{2n}]\), and write \(\sigma_j(\zeta_{2n})=\zeta_{2n}^j\) for every odd positive \(j\). The coefficient norm is taken in the power basis \(1,\zeta_{2n},\ldots,\zeta_{2n}^{n-1}\). Fix \(d\ge1\) and odd \(p\ge3\). Put
\[
 J=\{1,3,\ldots,4d-1\},\qquad T=J\cup pJ,\qquad
 \Phi_T(z_1,\ldots,z_d)=\left(\sum_{i=1}^d z_i^j\right)_{j\in T}.
\]
The atoms \(z_i\) may be any algebraic numbers, with zero allowed. Taps inducing the same field automorphism are evaluated on the same physical word.

**Criterion.** For \(x\in K\), the tuple \((\sigma_jx)_{j\in T}\) belongs to the image of \(\Phi_T\) over \(\overline K\) if and only if \(x\in R\) and \(\|x\|_{\mathrm{coeff},1}\le d\). This gives a bank of at most \((2n+1)^d\) candidates. Form the sums of \(d\) elements of \(\{0\}\cup\mu_{2n}\) and check the given lattice or affine coset and its exact physical quadratic cost. The readout takes \((2n+1)^d\operatorname{poly}(n,d,\beta)\) bit operations for written bit length \(\beta\), including the case \(d=O(\log n)\). The cost of acquiring universal relations that force the image condition is separate. The criterion also applies to an explicitly transformed coordinate, with membership and cost checked after undoing the transformation.

## Rigidity of the algebraic atoms

Cancel pairs \(z,-z\), drop zeros, and group equal surviving atoms. Let \(z_1,\ldots,z_r\) now denote the distinct surviving values and \(m_i>0\) their multiplicities. The nodes \(u_i=z_i^2\) are distinct and the weights \(c_i=m_i z_i\) are nonzero. The first \(2d\) odd moments have the form
\[
 S_a=\sum_{i=1}^r c_i u_i^a,\qquad 0\le a<2d .
\]
They determine the nodes and weights uniquely. Two representations give a zero sequence on a combined support of at most \(2d\) nodes, and its initial square Vandermonde matrix is invertible. The positive integer \(m_i\) is determined by \(m_i^2=c_i^2/u_i\), hence \(z_i=c_i/m_i\) is determined with its sign. Automorphisms fixing \(K\) fix all the \(S_a\) of an actual conjugate tuple, so they permute these \(r\) values. In particular \([K(z_i):K]\le r\le d\).

Extend \(\sigma_p\) to an automorphism of \(\overline K\). The multiset obtained by applying it to the atoms and the multiset obtained by taking their \(p\)-th powers have the same \(2d\) odd moments, by the equations at \(pJ\). Powers preserve the canceled opposite pairs because \(p\) is odd. The former reduced multiset has \(r\) distinct squared nodes. Therefore no squared nodes merge when the surviving atoms are raised to \(p\), and the latter multiset has the same oriented values and multiplicities. For a permutation \(\pi\) of the nodes,
\[
                       \sigma_p(z_i)=z_{\pi(i)}^p .
\]
The automorphism carries the number field \(K(z_1,\ldots,z_r)\) into itself and hence onto itself. Some positive power fixes this field and kills \(\pi\). It gives \(z_i=z_i^{p^a}\) for some \(a>0\), so every surviving atom is a root of unity.

For such an atom write \(z=\eta\xi\) with a dyadic root \(\eta\) and a primitive odd root \(\xi\) of order \(h\). If the order of \(\eta\) exceeds \(2n\), its normalized trace to \(K\) is zero. Indeed the automorphism changing \(\eta\) to \(-\eta\) fixes \(K\) and extends by the identity on the odd-conductor field. Otherwise \(\eta\in K\), and the normalized trace of \(z\) to \(K\) is \(\eta\mu(h)/\varphi(h)\), by disjointness of the odd and dyadic cyclotomic fields and the sum of the primitive \(h\)-th roots. In both cases the trace has coefficient \(\ell_1\) norm at most one. Take the normalized trace in a common overfield of all the atoms. Since \(x=\sum_i m_i z_i\in K\), this proves \(\|x\|_{\mathrm{coeff},1}\le d\). Also \(x\) is an algebraic integer, being a sum of roots of unity. In the other direction, every integer coefficient vector of \(\ell_1\) norm at most \(d\) is a sum of at most \(d\) signed power-basis roots. On these roots \(\sigma_j(z)=z^j\) for every odd tap, which proves the criterion. The empty reduced multiset gives \(x=0\).

## Testing the image and its boundary

For a supplied system of equations and inequations certified on the physical targets, one sufficient test is that its entire geometric solution set in the tap coordinates lies in the image of \(\Phi_T\). This is a first-order containment over the algebraically closed field \(\overline K\), with an existential block for the \(d\) atoms. Quantifier elimination decides it. For fixed \(p,d\), a fixed number of bounded-degree input equations and inequations, and densely written coefficients in \(K\), the number of arithmetic operations and degree growth are bounded in terms of those fixed parameters. Arithmetic in \(K\) then gives polynomial bit cost in \(n,\beta\). A failed containment permits a separate treatment of the uncovered branch. The quasipolynomial price for \(d=O(\log n)\) above applies to the readout once image membership of all sought words is established. [Heintz, *Definability and fast quantifier elimination in algebraically closed fields*](https://doi.org/10.1016/0304-3975(83)90002-6)

There is also a test using only the Zariski closure if \(d\) further consecutive high odd moments are recorded. Let \(T'\) consist of **all** positive odd taps up to \(p(4d-1)+2d=2L+1\). Every geometric point in \(\overline{\operatorname{im}\Phi_{T'}}\), after projection to the odd taps up to \(p(4d-1)\), belongs to the actual power-sum image there. In particular closure containment suffices for the same physical readout.

To see this, take the closure of the graph of the polynomial map in \((\mathbb P^1)^d\times\mathbb A^{T'}\). The projection is proper and its image contains the required closure. Over a prescribed geometric point choose a geometric lift, and specialize from the generic point of the graph to this lift using a valuation ring. Every \(S_a=\sum_i z_i^{2a+1}\), \(0\le a\le L\), is integral in that valuation ring and specializes to its prescribed coordinate. The bounded \(z_i\) reduce to their finite coordinates at the chosen lift. Write \(P_a\) for the sum contributed by the \(h\le d\) poles. Each \(P_a\) is integral since the bounded contribution and \(S_a\) are integral. If \(h>0\), write
\[
 \prod_{i\ \mathrm{a\ pole}}(1-T/z_i^2)=1+\sum_{j=1}^h c_jT^j .
\]
Each \(c_j\) is in the maximal ideal. Substituting each pole's \(z_i^2\), multiplying by \(z_i^{2a+1}\), and adding gives \(P_a=-\sum_{j=1}^h c_j P_{a+j}\). Thus \(P_a\) reduces to zero for \(a\le L-d\). The bounded residues alone realize all the asserted lower moments. A fixed-size elimination computes the closure ideal, and radical containment, with any stated inequations imposed, tests the sufficient condition. [Stacks Project, specialization by a valuation ring](https://stacks.math.columbia.edu/tag/01J8)

## Three taps and an unknown common template

The special triple \(1,3,5\) already gives a polynomial-time decoder for its entire two-atom surface on actual field inputs. If \(x=Z+W,\ y=Z^3+W^3,\ z=Z^5+W^5\), Newton's identities give
\[
                   Q(x,y,z)=9xz+x^6-5x^3y-5y^2=0 .
\]
This is the irreducible equation of the image closure. The first two coordinate functions are algebraically independent by their nonzero Jacobian determinant. The displayed polynomial is primitive and linear in \(z\) over \(K[x,y]\), hence irreducible.

For an actual field word satisfying \(Q(x,\sigma_3x,\sigma_5x)=0\), every finite valuation of \(x\) is nonnegative. Otherwise fix an absolute value over a pole and maximize \(|\tau x|\) among the Galois conjugates. At that maximum greater than one the sixth power strictly dominates all terms of degrees at most four, with integral coefficients, in the conjugated equation. At an archimedean maximum \(M\), the equation gives \(M^6\le5M^4+14M^2\), hence \(M^2\le7\). The coefficient squared norm of the resulting algebraic integer is \(\operatorname{av}_\tau|\tau x|^2\le7\). Enumerating at most seven signed powers and testing the equation lists the entire physical solution set in polynomial time. This argument includes boundary points without assumptions about a chosen parametrization.

## The fixed-arity equation and its physical solutions

For each fixed \(d\), the \(d+1\) odd taps \(J_d=\{1,3,\ldots,2d+1\}\) already yield one equation with an affordable full solution set on actual conjugates. Write \(U_j=\sum_i z_i^j\) for \(j\in J_d\). Compute polynomials \(r_a\in\mathbb Q[U_j:j\in J_d]\) through \(a=2d+1\) by formal expansion of
\[
 \sum_{a\ge0}r_aT^a
 =\prod_{i=1}^d\frac{1+z_iT}{1-z_iT}
 =\exp\left(2\sum_{j\ \mathrm{odd}}\frac{U_j T^j}{j}\right).
\]
Multiplication by the denominator of degree at most \(d\) gives a recurrence starting at coefficient \(d+1\). It follows that
\[
 \Delta=\det(r_{d+1+i-j})_{0\le i,j\le d}
\]
vanishes on the image. Its weight for \(\mathrm{wt}(U_j)=j\) is \((d+1)^2\). At \(U_1=1,\ U_j=0\ (j>1)\), the entries are \(2^{d+1+i-j}/(d+1+i-j)!\). Scaling rows and columns gives the monic falling-factorial polynomials \((d+1+i)_{\underline j}\) of degrees \(j\) in the distinct row arguments \(d+1+i\). Their Vandermonde determinant is nonzero.

The image closure is irreducible of dimension \(d\). Indeed the Jacobian for the first \(d\) odd taps is a Vandermonde matrix in \(z_i^2\) times nonzero row constants. Its ideal is therefore generated by one absolutely irreducible \(Q_d\), computable by elimination over the rationals at fixed \(d\). It is weighted homogeneous by simultaneous scaling of all atoms. Since \(Q_d\) divides \(\Delta\), it is nonzero at \((1,0,\ldots,0)\). Normalize its pure leading term and write
\[
 Q_d=U_1^D+\sum_{\nu}a_\nu U^\nu,\qquad
 D\le(d+1)^2,\qquad \sum_j j\nu_j=D,\qquad \sum_j\nu_j\le D-2 .
\]
For a positive integer \(A\) clearing all denominators of \(a_\nu\), every actual conjugate solution has \(Ax\in R\). At each finite absolute value maximize \(|\tau x|\) over the Galois conjugates. If the maximum \(M>1\), the equation gives \(M^2\le |A|^{-1}\), hence \(|A|M\le1\). At an archimedean maximum one has \(M^2\le\max(1,\sum_\nu|a_\nu|)\). Thus \(q_0(Ax)\le B_d=\lfloor A^2\max(1,\sum_\nu|a_\nu|)\rfloor\). Enumerate at most \(B_d\) signed power-basis roots, divide their sum by \(A\), and test the equation and the original physical conditions. This lists every actual solution of \(Q_d=0\) in \((2n+1)^{B_d}\operatorname{poly}_d(n,\beta)\) bit operations. \(B_d\) is an explicitly computable constant at fixed \(d\). The sharper \((2n+1)^d\) bound established earlier uses the longer image test.

## Acquiring an unknown translation and scale

Suppose a bounded-degree factor has the form of \(Q_d\) under \(X_j\mapsto(X_j-\sigma_j c)/\sigma_j u\), for unknown \(c\in K,\ u\in K^\times\). This shape can be tested and its parameters recovered. Use a nonzero supplied polynomial and factor it over \(K\). Discard a candidate with zero leading coefficient. On each remaining candidate, normalize \([X_1^D]=1\) and read \(c=-[X_1^{D-1}]/D\), since every other term of the centered equation has ordinary degree at most \(D-2\). Undo the translations. At any nonleading exponent \(\nu\) with \(a_\nu\ne0\), divide the observed coefficient by \(a_\nu\) to obtain a required nonzero value
\[
             b=\frac{u^{D-\nu_1}}{\prod_{j>1}(\sigma_j u)^{\nu_j}}.
\]
Reject a trial if this observed coefficient is zero. Such a nonleading term of the model exists since the image has points with \(U_1\ne0\). The exponent operator is \((D-\nu_1)I-\sum_{j>1}\nu_j\sigma_j\). Its inverse on each valuation or log-absolute-value permutation representation is the nonnegative geometric series in \(\sum_{j>1}\nu_j\sigma_j/(D-\nu_1)\), divided by \(D-\nu_1\). Each inverse row sums to \(1/\delta\), where \(\delta=\sum_{j>1}(j-1)\nu_j\ge2\). A positive integer \(D_b\) clearing the denominator of \(b\) therefore gives \(D_bu\in R\), and \(\max_\tau|\tau u|\le\max(1,\max_\tau|\tau b|)^{1/\delta}\). Both bounds have polynomial bit length directly from the observed coefficient. The invertible-binomial solver returns at most \(2n\) scales in expected quantum polynomial time. Recompute the entire candidate polynomial at each recovered \(c,u\) and compare all its coefficients. For \(d=2\), the normalized \(X^3Y\) coefficient gives \(-5u^3/\sigma_3u\). [Ideal, archimedean and generator steps of the binomial solver](BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md)

For each verified factor, use the preceding bounded ball on \((x-c)/u\) to price **all** its actual solutions in the original metric. The recovered physical words can be dense. There is a sufficient acquisition condition for this factor. If the supplied nonzero relation vanishes at the conjugate tuples of every \(c+u\sum_{i=1}^d\xi_i\) with \(\xi_i\in\mu_{2n}\) pairwise distinct up to sign, and its tap-weighted degree is less than \(2n-2(d-1)\), it vanishes identically on the transformed parametrization. Fix the first \(d-1\) roots and use the more-than-degree many choices for the last root. Apply the same argument to the resulting coefficient polynomials one variable at a time. The transformed absolutely irreducible polynomial \(Q_d\) consequently divides the relation. This applies to the two-root shell, and it is conditional on the stated grid for a general \(d\). A complete search must also price any other factors that can contain sought words. An arbitrary marked Gram has no such factor or grid guaranteed by this result. [Two-root first shell and the limit of binomial covers](BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md#an-actual-first-shell-with-a-positive-dimensional-component)

## A uniform grade bound for the short-tap hypersurface

Put \(N=(d+1)(d+2)/2\). Every \(x\in K\) on the single unscaled hypersurface \(Q_d(x,\sigma_3x,\ldots,\sigma_{2d+1}x)=0\) is integral and has
\[
                             q_0(x)<4N^3.
\]
In particular, listing this whole hypersurface on actual field inputs takes \((2n+1)^{O(d^6)}\operatorname{poly}(\beta,n)\) bit operations. This is quasipolynomial when \(d=O((\log n)^{1/6})\). The grade-seven bound is sharper at \(d=2\).

Take the staircase partition \(\lambda=(d+1,d,\ldots,1)\) of \(N\), and let \(f=\chi^\lambda(1)\) be its irreducible symmetric-group representation dimension. Frobenius's character formula writes its normalized Schur polynomial as
\[
 \frac{N!}{f}s_\lambda
 =\sum_{\mu\vdash N}\frac{|C_\mu|\chi^\lambda(\mu)}{f}
                         \prod_{j\ge1} U_j^{m_j(\mu)},
\]
where \(C_\mu\) is the conjugacy class and \(m_j\) counts its \(j\)-cycles. Each coefficient is an integer. It is rational since symmetric-group characters are integer-valued, and it is the eigenvalue of the integral class sum on the irreducible representation. Left multiplication by that sum in the regular representation has an integer matrix, so its eigenvalues are algebraic integers. The identity class supplies \(U_1^N\) with coefficient one. [Frobenius, *Über die Charaktere der symmetrischen Gruppe*](https://faculty.fordham.edu/dswinarski/snchar/Frobenius1900.pdf)

All hooks of the staircase have odd length, at most \(2d+1\). Removing a rim hook of size \(j\) is possible precisely when the partition has a hook of length \(j\). Applying the Murnaghan–Nakayama rule to a forbidden cycle first shows that every nonzero character coefficient uses only the taps in \(J_d\). Also \(s_\lambda\) vanishes in \(d\) variables since \(\lambda\) has \(d+1\) rows, so \(Q_d\) divides the displayed nonzero polynomial. Every desired conjugate tuple satisfies this latter equation with its monic pure term and integral coefficients. Nonidentity terms have ordinary degree at most \(N-2\). Maximization over the conjugates at any finite place therefore shows \(x\in R\). [Murnaghan–Nakayama rule, Theorem 2.4](https://doi.org/10.1112/blms.70160)

At a largest archimedean modulus \(M\ge1\), use \(|\chi^\lambda(\mu)|\le f\), obtained by taking a unitary representation. Divide the nonidentity terms by \(M^N\). For a permutation having \(m_j\) cycles of each odd length \(j\ge3\), the absolute contribution is bounded by \(\prod_j M^{-(j-1)m_j}\), and the number of such permutations is at most \(\prod_j N^{j m_j}/(j^{m_j}m_j!)\). Dropping the total-length constraint bounds their sum by
\[
 \exp\left(\sum_{\substack{j\ge3\\j\ {\rm odd}}}\frac{N^j}{jM^{j-1}}\right)-1 .
\]
If \(M\ge2N^{3/2}\), the exponent is at most \(N^3/(3M^2(1-(N/M)^2))\le1/9\). The sum is then strictly less than one, which cannot cancel the leading term. Normalized trace gives the claimed coefficient grade.

Enumerate integral power-basis vectors by at most \(4N^3\) signed summands. The integer inequality \(\|x\|_{\mathrm{coeff},1}\le q_0(x)\) ensures completeness. To list the hypersurface itself, test \(Q_d\) on every candidate. If it has not been written down, search weights \(1,\ldots,N\) by exact linear algebra. At weight \(v\), expand each monomial of weight \(v\) after \(U_j=\sum_{i=1}^d z_i^j\), and find the rational kernel of its coefficient matrix. Since the ideal is principal and its homogeneous generator divides the weight-\(N\) Schur equation, the first nonzero kernel is one-dimensional and gives \(Q_d\). Both matrix dimensions are at most \((N+1)^{d+1}\), and every entry is at most \(d^N\). Fraction-free linear algebra, coefficient storage and polynomial evaluation fit within \(2^{O(d\log(2d))}\operatorname{poly}(\beta,n)\) per test. Alternatively, if a physical cap is already certified to lie on the hypersurface, direct membership and physical cost checks on the enumerated bank suffice to list the ball. These costs include every tested candidate. Recognition of a general hidden template at growing arity requires a separately priced acquisition.

