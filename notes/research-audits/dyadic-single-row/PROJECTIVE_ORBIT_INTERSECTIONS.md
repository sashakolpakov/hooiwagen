# Finding a sparse projective combination of native readings

Alexander Kolpakov

Fix a unary dyadic module lattice with written rational Gram and mark, a cap \(B\), and \(k\) integral dual probes. A shortest word can be recovered if some nonzero subfield-linear combination of the probes has at most \(h\) occupied relative positions on that word. Neither the positions nor the combination need be given. The search price is independent of the heights of the unknown projective coefficients. On most canonical unitary classes a bounded number of probes with polynomially bounded readings still leaves a section of linear dimension, even if the coefficients are chosen after seeing the word.

## Native readings and rotated sections

Write \(K=\mathbb Q(\zeta_{2n})\), \(E=\mathbb Q(\eta)\), \(\eta=\zeta^s\), \(m=[E:\mathbb Q]\mid n\), and \(s=n/m\). For an integral dual probe \(z\), compute
\[
 U_z(x)=\sum_{j=0}^{n-1}\langle x,J^jz\rangle\zeta^j
       =\sum_{a=0}^{s-1}\zeta^a U_{a,z}(x),\qquad U_{a,z}(x)\in O_E .
\]
The sign at wraparound follows from \(J^n=-I\) and gives \(U_z(Jx)=\zeta U_z(x)\). The coefficient of \(\eta^b\) in \(U_{a,z}(x)\) is \(\langle x,J^{a+sb}z\rangle\). In particular \(U_{a,z}(x)=U_{0,z}(J^{-a}x)\). A nonzero probe gives a nonzero map by its zeroth ordinary coefficient. Since the source has rank one over the field, this map is a rational isomorphism onto \(K\). Also \(U_{\bar c z}=cU_z\) for \(c\in E\). Thus zeros in distinct relative positions impose independent sets of \(m\) rational equations. All these maps are obtained by rational linear algebra on the original input.

Take an integer \(C\ge1\) bounding every ordinary coefficient of the probe readings through \(B\), for example \(C=\max_i\max(1,\lceil\sqrt B\,\|z_i\|\rceil)\). Select a maximal \(E\)-independent subset of the maps by exact elimination and use \(k\) for its size below. This preserves their entire \(E\)-span and their coefficient bound.

## Recovering the relation and minimizing in its section

Suppose a nonzero combination at a particular \(x\) vanishes on a set \(S\) of at least \(s-h\) positions. The hidden matrix
\[
             (U_{a,z_i}(x))_{a\in S,\ 1\le i\le k}
\]
has rank \(t<k\) over \(E\). Take \(t\) independent rows, and in those rows take \(t\) pivot columns and one free column. The vector of alternating maximal minors on these \(t+1\) columns belongs to the nullspace on *all* of \(S\), since every remaining row lies in the same row space. Its free entry is a nonzero pivot determinant. Extended by zeros, it gives a **nonzero dual normal** because the selected maps were independent. For \(t=0\) use any single probe. Without independence preprocessing the pivot-minor vectors for all free columns span the nullspace, so some vector avoids the global relations whenever the claimed normal exists.

For every \(0\le t\le\min(k-1,s)\), try each \(t+1\)-subset of probes and each \(t\)-by-\((t+1)\) matrix with entries in the \(m\)-coefficient box \([-C,C]^m\). Row positions need no guesses, since the entries alone determine the minors. Discard the all-zero minor vector. For each candidate map \(U\) and each \(h\)-subset \(D\) of positions, take the saturated integer kernel in the source lattice of \(U_a(x)=0\) for \(a\notin D\). Its ordinary dimension is exactly \(mh\). On each nonzero section solve Euclidean SVP with the restricted physical Gram and keep the best original word, checking original integrality and cost. A correct combination has support contained in one of these \(h\)-subsets, so that section contains the original \(x\). If \(x\) was shortest, the minimum found over all sections is the true minimum. A failed support hypothesis gives no global optimality certificate.

For \(1\le h\le s\) the cost, including unsuccessful guesses, is at most
\[
 \binom{s}{h}2^{O(mh)}
 \sum_{t=0}^{\min(k-1,s)}\binom{k}{t+1}(2C+1)^{m t(t+1)}
 \operatorname{poly}(\text{input bits},n,k,\log(2C)).
 \tag{1}
\]
Empty support cannot contain a nonzero unary word. Each guessed rank-\(t\) determinant has coefficient height at most \(t!m^{t-1}C^t\) for \(t\ge1\), by negacyclic convolution. Determinants and kernels use exact polynomial-bit arithmetic. Ordinary exact Euclidean SVP has deterministic single-exponential dimension cost with polynomial bit overhead on the rational restricted Gram. For polynomial \(C\), (1) is strict quasipolynomial when \(mk^2+h=O(\log n)\) and \(mh=O(\log^2 n)\). Trying multiple named banks multiplies this by the number tried. [Micciancio and Voulgaris, exact Euclidean SVP](https://doi.org/10.1137/100811970)

For example on the coefficient cube take \(s\ge2\), \(x=1\), and probes conjugate to \(u=\sum_{a<s}\zeta^a\) and \(u+1\). Both individual readings have all \(s\) positions occupied on this shortest word. Their difference has one occupied position, covered by (1) at \(h=1\).

## A uniform count on canonical unitary classes

Sample the ideal class uniformly in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\) and use any canonical representative \(I\bar I=R=O_K\) with normalized trace metric. Then \(I^\#=I\) and \(|\mathcal H|\ge n^{n/4}e^{-O(n)}\). Suppose any nonzero word \(x\in I\) and any bank of at most \(k\) integral probes admit the claimed projective compression, and the ordinary coefficients of their individual readings **on that word** are bounded by \(C\). Banks, positions, coefficients and the word may all depend on the full input. By the preceding minors there is a genuine integral normal \(z\in I\) with
\[
 u=x\bar z\ne0,\qquad
 |\operatorname{supp}_E(u)|\le h,\qquad
 \|u\|_{\rm coeff,\infty}\le H:=k!m^{k-1}C^k .
\]
Indeed a rank-\(t\) cofactor combination uses at most \(t+1\) terms, each multiplied by one further \(O_E\) entry. Its resulting height is at most \((t+1)!m^t C^{t+1}\). This controls the *product actually counted* even when the original projective combination had huge height. In the canonical normalized metric the identity \(U_z(x)=x\bar z\) follows by taking its power-basis coefficients. [Native signed readings and the earlier one-probe count](COMPLEMENTARY_SIGNED_READINGS.md)

There are at most \(\binom{s}{h}(2H+1)^{mh}\) such integral products. Parseval and arithmetic–geometric mean give \(|N_Ku|\le(\sqrt{mh}H)^n=:M\). The ideal \((x)I^{-1}\) divides \((u)\), since the complementary integral ideal is \(\overline{(z)I^{-1}}\). Its ideal class determines \([I]\). The unique dyadic prime accounts for at most \(1+\log_2 M\) exponent choices. Each odd prime ideal has norm at least \(2n+1\), since the reduction of \(\zeta\) has order \(2n\) in its residue field. Thus the exceptional fraction of classes is at most
\[
 \min\!\left(1,
 \frac{\binom{s}{h}(2H+1)^{mh}(1+\log_2 M)\,
  2^{\log M/\log(2n+1)}}{|\mathcal H|}\right).
 \tag{2}
\]
This uses the possible products and their integral ideal divisors, independently of how the bank or the relations were chosen. [Class size and divisors of an integral product](../../IDEAL_CLASS_MINIMUM.md#which-classes-a-field-element-can-represent)

For \(C\le n^A\) with fixed \(A\) and \(k=o(\log n)\), the divisor and position factors are \(n^{o(n)}\). For each fixed \(\epsilon>0\), condition \(mh\log(2H+1)\le(1/4-\epsilon)n\log n\) therefore leaves at most \(n^{-\Omega_\epsilon(n)}\) of the classes. In particular, outside that fraction every such effective normal has at least \(\Omega_A(n/(mk))\) occupied relative positions on the word. After intersecting **all** its rotated zero sections, the surviving rational dimension is at least \(\Omega_A(n/k)\). For fixed \(k\) this is linear in \(n\). Formula (2) also covers larger \(k\) whenever its explicit numerator is small enough.

For the input-derived scalar catalogue the homogeneous normal has the form \(dg-cf_y\). Its corrected row obeys \(a f_y=a f_Y+(d-b)f_i\) with nonzero pivot \(a\in O_E\). The initial dual row \(f_i\) and the auxiliary row \(g\) have polynomially bounded readings through the incumbent. The preliminary row \(f_Y\) is a combination with polynomially bounded integral coefficients in the rotated short frame and therefore also has polynomially bounded readings there. Completing these scalar-component maps to their native maps respects addition and multiplication by \(E\). Indeed \(U_z=\sum_a\zeta^a U_{0,z}\circ J^{-a}\). Hence **every** such normal belongs to the \(E\)-span of three eligible probes, regardless of the sizes of \(d\) and \(1/a\). On the typical canonical inputs (2) applies simultaneously to the complete catalogue, including the true branches, for the stated sparse-intersection operation. It leaves open other uses of the parent mark and optimization inside the surviving section. [Growing subfield row construction](QUARTIC_UNIT_READING.md) · [Homogeneous children of a named reading](OPTIMAL_METRIC_FOR_A_WINNING_FIBER.md#a-homogeneous-option-and-its-dimension-cost)

## Different relations on consecutive intervals

The one-normal lower bound allows a joint search that imposes different relations on different relative positions. Partition \(0,\ldots,s-1\) into \(b\) nonempty consecutive intervals. For each interval \(I\) let \(N_I(x)\subset E^k\) be the right nullspace of the reading matrix restricted to \(I\). Every \(c\in N_I(x)\) gives the public equations below on a trial word \(x'\).
\[
               \sum_i c_i U_{a,z_i}(x')=0,\qquad a\in I .
\]
Suppose some partition has the property that all these equations together leave an \(E\)-space of dimension at most \(h\) containing a shortest \(x\). It suffices that *some* relations on each interval have this property, since taking their entire nullspaces still retains \(x\).

Enumerate the interval endpoints. On each interval either leave it unconstrained, or guess a full-row-rank \(t\)-by-\(k\) pivot-row matrix from the bounded readings, \(0\le t<k\). Use every vector in a computed basis of its right nullspace on the whole interval. On a correct guess the equations retain \(x\) and supply the entire joint constraint; when the true rank is \(k\) the unconstrained option suffices. Use HNF to form the common source section, skip dimension zero or greater than \(mh\) over \(\mathbb Q\), and minimize in each remaining section. Taking all nullspace basis vectors matters because an arbitrary single normal on each interval may leave a larger joint space. The cost for a specified \(b\) is
\[
 \binom{s-1}{b-1}
 \left(1+\sum_{t=0}^{k-1}(2C+1)^{mkt}\right)^b
 2^{O(mh)}\operatorname{poly}(\text{input bits},n,k,\log(2C)).
\]
The bit bounds for minors apply to each guessed matrix. This is strict quasipolynomial for polynomial \(C\), \(bmk^2=O(\log n)\), and \(mh=O(\log^2 n)\).

Here is a coefficient-cube example with \(s=2H\ge4\). Put \(L_0=4s\) and
\[
 A=L_0+\sum_{1\le j<H}\zeta^j,\qquad
 D=L_0\zeta^{s-1}+\sum_{H\le j<s-1}\zeta^j .
\]
Use the dual probes conjugate to \(A+D\) and \(A+2D\). At \(x=1\), any nonzero \(E\)-combination of the two probe readings is nonzero throughout the first \(H\) positions or throughout the last \(H\) positions. The same lower bound of \(H\) holds for every shortest word, since multiplying by a signed root only permutes the occupied positions. Every one-normal rotated intersection retaining a shortest word therefore has ordinary dimension at least \(mH=n/2\).

On the first \(H\) positions take the difference of the second and first maps, which reads \(Dx\). On the last \(H\) take twice the first minus the second, which reads \(Ax\). The common kernel is exactly \(E\). Its constant column is zero. On the remaining variables \(x_1,\ldots,x_{s-1}\) in the expansion \(x=\sum_j\zeta^j x_j\), the rows \(j=0,\ldots,H-2\) of \(Dx\) have leading terms \(\eta L_0x_{j+1}\), because \(\zeta^{s-1}\zeta^{j+1}=\eta\zeta^j\). The rows \(j=H,\ldots,s-1\) of \(Ax\) have leading terms \(L_0x_j\). Each of the other entries has absolute value at most one under every embedding. This square minor is strictly diagonally dominant and hence nonsingular. Thus the joint search reaches the ordinary dimension-\(m\) section \(O_E\) and returns a true shortest word. General coverage by a small number of intervals remains open.
