# Exact SVP on a full-field line in a balanced two-stream graph

Let \(R=\mathbb Z[\zeta]\), with \(\zeta\) primitive of order \(2n\) for dyadic \(n\ge4\). For \(t\ge2,\ Q=t^n+1\), and a residue \(A\bmod Q\), give
\[
             \Gamma=\{(x,y)\in R^2:x(t)+A y(t)=0\bmod Q\}
\]
the ordinary coefficient squared norm \(q\). Its covolume is \(Q\). There is an exact shortest-vector certificate on a full-field line even when every proper standard subfield fails the earlier height bound. The explicit family below has all rotated integer slopes balanced within absolute factors of \(Q\), a growing squared minimum, and a deterministic polynomial-time solver.

## A certificate for arbitrary full-field lines

For a saturated rank-one \(R\)-submodule \(C\) of \(\Gamma\), put \(g_C=\operatorname{covol}(C)^{2/n}\) in its actual metric. Orthogonal projection perpendicular to its real span gives a rank-one quotient lattice of covolume \(Q/\operatorname{covol}(C)\). Saturation makes the projection kernel on \(\Gamma\) exactly \(C\), and its rational span makes the image discrete. The projection commutes with the orthogonal scalar action. For any nonzero vector in a rank-one dyadic module its first \(n\) rotations are rationally independent and have equal length. Hadamard's inequality gives squared length at least the module covolume to the power \(2/n\). Applying this to the projection yields
\[
             z\in\Gamma\setminus C\quad\Longrightarrow\quad
                       q(z)\ge Q^{2/n}/g_C.                        \tag{1}
\]
Consequently an exact line minimum \(B_C\) with \(B_Cg_C<Q^{2/n}\) is the true minimum and the line contains every shortest vector. It also satisfies \(g_C<Q^{1/n}\), as \(B_C\ge g_C\) by the same rotation bound. The released rank-two canonical-filtration theorem therefore recovers this very line from the publicly marked graph in zero-error quantum expected quasipolynomial time. The determinant test is exact: if \(G_C\) is its ordinary Gram matrix, compare \(B_C^n\det G_C\) with \(Q^2\). For a qualifying line, a shortest vector and its \(n\) rotations bound its last successive minimum by an ambient basis incumbent length. Thus a refreshed LLL basis has polynomial coordinate bit lengths. [Canonical filtration in rank two, Theorem D(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L536)

To price the returned line choose either physical track on which projection is nonzero. After a possible exchange,
\[
               C=\{(b y,y):y\in I\},\qquad I\subset R,\quad b\in K=\mathbb Q(\zeta).
\]
Compute the actual integral ideal \(I\) by projection of the returned lattice basis and Hermite form. Obtain \(b\) as the quotient of the two entries of any nonzero line element. This works for nonprincipal \(I\) and fractional slopes. The squared metric on \(y\) has weight \(W=1+b\bar b\); write \(\kappa\) for its ratio of largest to smallest conjugate.

Suppose \(I\) contains a nonzero coefficient vector with \(q(y)\le b_0\). Enumerate coefficient words through \(b_0\), test their membership, and use the least physical energy found as an incumbent \(B\). The rational Gram on all of \(R\) is \(I_n+B_b^\top B_b\) for the multiplication matrix \(B_b\). Find dyadic \(\rho\le\lambda_{\min}(W)<2\rho\) by exact positive-semidefiniteness tests; the spectrum lies above 1 weakly and the absolute row-sum gives a polynomial-bit upper endpoint. Every competitor satisfies \(q(y)\le B/\rho\le2\kappa b_0\). Enumerate these words, test membership, and compare physical energies. Each integer vector through squared length \(k\) is a sum of at most \(k\) signed coordinate units, giving \((2n+1)^{O(1+\kappa b_0)}\operatorname{poly}(\text{written bits})\) time including the complete line shell. One may increase \(b_0\) until successful, and dovetail the two projections. An index \(D=[R:I]<2^n\) ensures \(b_0\le1+\lfloor\log_2D\rfloor\) by colliding binary subsets of that many sites modulo \(I\).

This proves zero-error quantum expected quasipolynomial exact SVP whenever \(B_Cg_C<Q^{2/n}\) and \(\kappa b_0\) is polylogarithmic in \(n\) in some projection. Neither absolute energy nor coordinate height is bounded. A bounded search can report failure outside the certificate class. If a line is already available, saturate its intersection with \(\Gamma\), use the actual projected ideal, and test the minimum and determinant directly, all classically. Earlier binary-form bounds also price a line when its minimum is close to its determinant scale. Here coordinate enumeration can exploit a sparse vector in the projection at a polylogarithmic distortion. [Earlier determinant-scale theorem](BINARY_FORM_DESCENT.md) · [Earlier proper-subfield transfer](SUBFIELD_HEIGHT_CYCLE_CVP.md)

## A full-conductor example

Let \(l=n/2,\ 3\le k\le l-1\), and let \(H\ge4\) be a power of two. Put
\[
   t=H^k-H,\quad m=t^l,\quad Q=m^2+1,\quad A=H^k(1+m)\bmod Q,
   \qquad f=(H+\zeta)(1+i),\quad i=\zeta^l .
\]
Since \(f(t)=(H+t)(1+m)=A\bmod Q\), this lift can be found from \(A\) alone. Starting with a centered representative, extract \(n\) centered base-\(t\) digits successively. Subtract the remaining quotient from the constant coefficient since \(t^n\equiv-1\bmod Q\). Here the four coefficients of \(f\) are the digits themselves, because \(H<t/2\), \(l+1<n\), and \(f(t)\) already lies in the centered interval.

Every graph word satisfies \(x+fy\in(t-\zeta)R\). Multiplication by \(t-\zeta\) expands lengths by at least \(t-1\), since \(\zeta\) acts orthogonally. Multiplication by \(f\) has norm at most \(\sqrt2(H+1)\). For \(B=2H^2+3\) and \(H\ge4,\ k\ge3\) one has
\[
      (1+2(H+1)^2)B<(t-1)^2,\qquad B<2(1+2(H-1)^2).
\]
Thus every word through \(B\) has \(x=-fy\) exactly. Its metric on \(y\) is multiplication by \(1+f\bar f=2H^2+3+2H(\zeta+\zeta^{-1})\). Each signed monomial \(y\) has energy \(B\), while \(q(y)\ge2\) implies strictly larger energy. The minimum is \(2H^2+3\), with exactly the \(2n\) signed rotations of \((-f,1)\). The shortest vectors for \(y=1,\zeta\) have inner product \(2H\). This full-field computation is deterministic polynomial bit time. On arbitrary lifted monic rows the same residual bound plus the eigenvalue enumeration above is a verifiable certificate.

**All integer rotations are balanced.** For each \(0\le j<n\) any nonzero integer pair with \(v\equiv At^j u\bmod Q\) has squared length at least \((Q-1)/16\). Across the rotations the minimum primitive squared length is at most \(2(Q-1)\).

Multiplication by \(m\) interchanges \(m+1\) and \(m-1\) up to sign. Write \(j=j_0\) or \(l+j_0\), with \(0\le j_0<l\). The rotated multiplier has the form \(\pm(P/D)(m+\varepsilon)\bmod Q\), \(\varepsilon=\pm1\), with \(P,D\) positive divisors of \(m\). For \(j_0\le l-k\) use \(P=t^{j_0}H^k,D=1\), since \(H\mid t\). For \(j_0>l-k\) absorb \(t^{j_0}=m/t^{l-j_0}\) into the rotation and use \(P=H^k,D=t^{l-j_0}\). All denominators are units modulo \(Q\), and \(2H^k\mid m\) in the second case. If \(D>2P\), interchange \(u,v\): modulo odd \(Q\), \((m+\varepsilon)^{-1}=(\varepsilon-m)/2\). The new numerator and denominator are \(D,2P\), still divisors of \(m\). We can therefore suppose \(D\le2P\), absorbing signs into \(v\).

Assume \(|u|,|v|<m/4\). In \(Dv=P(m+\varepsilon)u-z(m^2+1)\) we have \(|z|<P/2\) since \(m>3\). Now
\[
                      Dv+z-\varepsilon Pu=m(Pu-zm).
\]
The right side is a multiple of \(mP\). The absolute value of the left side is less than \(3mP/4+P/2<mP\), so \(Pu=zm\) and \(Dv=(\varepsilon m-1)z\). From \(D\mid m\) we get \(D\mid z\); any nonzero \(z\) gives \(|v|\ge m-1\). Thus \(z=u=v=0\), proving the lower bound. At rotation zero, \((m/H^k,m-1)\) is a primitive representative of squared length at most \(2m^2\). This two-divisor argument allows the full-field perturbation \(\zeta\) while keeping uniform constant-factor integer balance. [Earlier Gaussian-only balance proof](SUBFIELD_HEIGHT_CYCLE_CVP.md#a-balanced-integer-slope-and-its-first-theta-coefficient)

**Every proper standard subfield has a large height parameter.** For a proper standard subfield \(E\subsetneq K\), let \(a,b\in O_E\) represent a rotation of the multiplier with \(a(t)\) a unit modulo \(Q\). Put \(J=(a,b)\) and
\[
             h=N_E(a\bar a+b\bar b)^{1/[E:\mathbb Q]}/N_E(J)^{2/[E:\mathbb Q]} .
\]
Then \(F=b-a\zeta^j f\in(t-\zeta)JR\). The unit residue makes \(JR\) coprime to \((t-\zeta)\), and \(F\) belongs to both. It is nonzero: every proper standard subfield lies in \(\mathbb Q(\zeta^2)\), but the support of every \(\zeta^j f\) contains both even and odd positions. Hence \(|N_K(F)|\ge QN_E(J)^{n/[E:\mathbb Q]}\). Embeddingwise Cauchy–Schwarz and geometric mean at most arithmetic mean give
\[
     h\,N_K(1+f\bar f)^{1/n}\ge Q^{2/n},\qquad
                     \frac h t\ge\frac{Q^{2/n}}{t(2H^2+3)}
                                 >\frac{t}{2H^2+3}.
\]
This excludes every admissible proper-standard-subfield row in the previous height criterion, including nonprimitive representatives with the stated unit first residue. In particular choose \(n=4^j\ge16,\ H=\sqrt n,\ k=n/4\). Then \(\log Q=\Theta(n^2\log n)\), the squared minimum is \(2n+3\), and \(h/t\) grows exponentially in \(n\log n\) in every proper standard subfield. The previous small-subfield height parameter is superquasipolynomial even in the written bit length. The result here is homogeneous and uses the full-field line metric. Arbitrary-target CVP and generic balanced slopes remain open under these bounds.

## Independent finite checks

The replay extracts \(f\) from the public integer residue by centered division and Gauss-reduces every rotated binary congruence lattice before checking the balance inequality. At degrees 8 and 16 it also enumerates the full \(2n\)-dimensional integral congruence ellipsoid through the predicted minimum using exact rational square completion. The degree-64 shell follows from the proved certificate; the full ellipsoid was not traversed there.

| \(n,H,k\) | Modulus bits | Squared minimum | Signed minimizers | Smallest Gauss squared length divided by \(Q\) |
|---|---:|---:|---:|---:|
| \(8,4,3\) | 48 | 35 | 16 | 0.7834 |
| \(16,4,4\) | 128 | 35 | 32 | 0.9395 |
| \(64,8,16\) | 3072 | 131 | 128 | 1.0000 (rounded) |

Every finite Gauss result in this table was primitive. The classical explicit-family certificate and the two full-dimensional checks were executed; the general quantum filtration subroutine is invoked in the proof. [PARI/GP replay](../code/experiments/full_field_balanced_svp.gp) · [Exact ellipsoid enumerator](../code/experiments/exact_gram_ball.gp)
