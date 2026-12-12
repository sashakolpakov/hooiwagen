# Translated phase equations on genuine cyclotomic first shells

An irreducible relation can hold on every first word of a unary ideal of linear minimum while its complete Galois orbit and the two norm identities leave a product of genus-one curves. For one order-four tap, the resulting finite-field system also has exponentially many solutions. A separate example uses the fixed prime taps 3 and 5. Its geometric zero locus has dimension at least \(n/28\), while its physical field solutions are recovered by linear algebra. The final construction addresses all equations of a bounded degree on a specified higher shell. [Prescribed-norm phase and readout](PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md) · [Folded finite-field readout](FOLDED_FROBENIUS_READOUT_BY_NONSINGULAR_LIFTING.md)

## A first shell with two phases at any inherited minimum

Use dyadic degree \(n\ge32\), \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta]\), \(m=n/2\), \(\sigma(\zeta)=\zeta^3\), \(\delta=\sigma^{m/4}\), and \(\tau=\delta^2\). Here \(\delta\zeta=i^{e}\zeta\) for odd \(e\), since \(v_2(3^{n/8}-1)=\log_2(n)-1\). It fixes \(i\), has order four and generates \(\mathrm{Gal}(K/E)\) for \(E=\mathbb Q(\zeta^4)\). In particular \(\tau\zeta=-\zeta\). Complex conjugation is outside this cyclic group.

Let \(J\) be any canonical unitary ideal of \(E\), with its normalized trace metric. Set \(\rho=\zeta+\zeta^{-1}\), \(\gamma=(1+i\rho)/(1-i\rho)\), and \(I=\gamma JR\). Both \(\bar\gamma\) and \(\tau\gamma\) equal \(\gamma^{-1}\), so \(I\) remains unitary. In the power basis, \(R=\bigoplus_{j=0}^{3}\zeta^j O_E\). Relative trace makes the four summands orthogonal, by the vanishing of \(\operatorname{Tr}_{K/E}(\zeta^d)\) for \(1\le|d|\le3\). Thus the metric on \(I\) is an orthogonal sum of four copies of the metric on \(J\). Its minimum is exactly that of \(J\). Every first word is \(x=\gamma\zeta^j v\) for some first \(v\in J\). In particular there are such sources of squared minimum \(\Omega(n)\), by choosing the lower ideal in a class of large minimum. [Linear minima in the unitary class subgroup](../../IDEAL_CLASS_MINIMUM.md)

Every such word has \(h=x\bar x=v\bar v\in E^+\) and phase \(u=x/\tau x=\pm c\) for \(c=\gamma^2\), with both signs attained even for one prescribed first value \(h\). In particular the phase satisfies \(u\tau u=u\bar u=1\).

## The order-four relation and all its translates

Write \(t=(u-1)/(u+1)\) and \(s=\delta t\). For \(u=c\) these are \(T=2i\rho/(1-\rho^2)\) and \(S=\delta T\). For \(u=-c\) they are \(1/T,1/S\). Set
\[
 A=\frac{T^2+S^2}{1+T^2 S^2},\qquad
 F(t,s)=t^2+s^2-A(1+t^2s^2).
\]
The two pairs obey the equation, including the inverted pair by reciprocity. Since \(\delta^2T=\bar T=-T\), one has \(A\in E^+\). More explicitly \(z=\rho^2\), \(\delta z=4-z\), \(w=z(4-z)\), and direct simplification gives \(A=-16/((w+1)(w+9))\). Denominator zero or \(A=\pm1\) would give a monic polynomial of degree at most four on \(z\), whose degree is \(n/4>4\). Thus \(A\ne0,\pm1\). The equation is a nontrivial irreducible correspondence. Its smooth projective model is the double cover \(s^2=(A-t^2)/(1-At^2)\) of the \(t\)-line, with four simple branch points. It has genus one.

Use one indeterminate \(Y_g\) for each Galois conjugate of \(u\), subject to \(Y_{g\tau}=Y_{g\mathrm{bar}}=1/Y_g\), and apply the Cayley change at each site. Then \(t_{g\tau}=t_{g\mathrm{bar}}=-t_g\). For \(H=\langle\delta,\mathrm{bar}\rangle\) of order eight, each coset \(gH\) has only two free sites \((t_g,t_{g\delta})\). The generators act there by \((t,s)\mapsto(s,-t)\) and \((t,s)\mapsto(-t,-s)\). Every translated equation on this coset is the same equation with coefficient \(gA\). Different cosets have disjoint variables. On the common open torus chart the complete system is therefore a product of \(n/8\) open genus-one curves. Each coordinate is nonconstant even after taking the radical or adjoining all polynomial multiples. The component contains the tuple of either actual first phase.

## A finite-field count for the same equation

Let \(\ell\equiv3\pmod{2n}\) be any prime. In either of the two residue fields \(k=\mathbb F_{\ell^m}\), Frobenius acts as \(\sigma\). Write \(Q=\ell^{n/8}\), so \(k=\mathbb F_{Q^4}\), and \(A\in\mathbb F_Q\). All the nondegeneracy checks above also hold after reduction. Indeed \(z=2+\zeta^2+\zeta^{-2}\) has residue degree \(n/4\): its Frobenius stabilizer requires \(3^j\equiv\pm1\pmod n\), the minus sign is excluded modulo eight, and the order of 3 modulo \(n\) is \(n/4\). The denominators defining \(T,S\) are nonzero for the same reason. The curve remains smooth on its projective model in odd characteristic.

Choose an \(\mathbb F_Q\)-basis \(e_1,e_2\) of the subspace \(t^{Q^2}=-t\) of \(k\). Its dimension is two, by the trace-zero description for the quadratic extension of \(\mathbb F_{Q^2}\). Substitute \(t=e_1 v+e_2 w'\), \(s=e_1^Q v+e_2^Q w'\) into \(F\). The determinant is nonzero because \(e_1/e_2\notin\mathbb F_Q\). Raising only the coefficients to the power \(Q\) sends the substituted forms to \((s,-t)\), so the new polynomial has coefficients in \(\mathbb F_Q\). This invertible linear change gives a geometrically integral curve whose smooth projective model has genus one over \(\mathbb F_Q\). Both \(t\) and \(s\) have degree two as rational functions on that model. Discarding fibers over \(\infty,1,-1\) in both coordinates removes at most 12 geometric points. The remaining points are in the smooth affine chart and yield distinct \(t\), since \(v,w'\in\mathbb F_Q\) are uniquely determined by \(t\) in its chosen basis. The Hasse–Weil bound gives at least
\[
                  Q+1-2\sqrt Q-12
\]
distinct nonzero phase residues \(y=(1+t)/(1-t)\). Each obeys \(y^{Q^2}=1/y\) and the equation with \(s=t^Q\). All its \(\sigma\)-translates hold after Frobenius. Identify the other place with the first via complex conjugation and set its phase to \(1/y\). Then conjugation and \(\tau\) impose exactly the required two reciprocal actions, and the remaining translated equations follow as well. Thus even imposing the actual finite-field Frobenius identifications leaves exponentially many local residues for this moving order-four tap. Hilbert 90 on the quadratic residue-field extension realizes each as a local unit quotient; this fact is unnecessary for the count. The two places can also obey a specified unit norm \(h\) fixed by \(\tau\): choose a first-place unit \(x\) with \(x/\tau x=y\), and assign the second-place unit \(h/x\) in conjugate coordinates. This last claim requires \(h\) to be a unit at the chosen places.

The point-count input is the usual [Hasse–Weil inequality for smooth projective curves over finite fields](https://www.aimsciences.org/article/doi/10.3934/amc.2018009?viewType=HTML).

## Fixed prime directions on the same first shell

There is a different irreducible relation involving the fixed taps \(1,3,5\) whose geometric orbit closure also has unbounded dimension. Write
\[
 v_g=Y_g/g(c),\qquad Z_g=(v_g-1)/(v_g+1).
\]
Use the separately homogenized form of \(Z_1 Z_3+Z_1 Z_5+Z_3 Z_5\), with indices denoting the three tap automorphisms. Explicitly its terms have the two numerators \((v_i-1)(v_j-1)\) times \((v_k+1)\) at the omitted site. This irreducible quadric in the affine \(Z\) chart has symmetric matrix of rank three, and separate homogenization followed by invertible projective changes preserves irreducibility. No coordinate-at-infinity divisor is a factor since each variable occurs in the affine form. Both physical phases make all three \(v\)'s equal to 1 or all equal to \(-1\), so the homogenized equation retains both signs.

On the quotient of the Galois index group by \(\langle\tau,\mathrm{bar}\rangle\) there are \(n/4\) positions. The three indicated tap positions are distinct there for \(n\ge32\). Join each pair of positions occurring together in some translate of the three taps. The resulting graph has degree at most six. A greedy independent set has at least \(n/28\) positions, and it can be translated to contain any specified position. Set \(v=1\) on all inactive positions. On the active positions choose arbitrary independent \(v\)'s on an open torus and assign their translates within \(\langle\tau,\mathrm{bar}\rangle\) by the required reciprocal rules. Each translated triple has at most one active position, and each term of the polynomial vanishes. The translated zero locus therefore contains a torus through the actual first phase \(+c\) of dimension at least \(n/28\). Every single coordinate has infinite image.

Physical field solutions of this fixed-prime equation are particularly simple. Write \(v=u/c\). If \(v\ne1\), divide the physical polynomial by the product of the three \(v_i-1\). The result is \((1+\sigma_3+\sigma_5)((v+1)/(v-1))=0\). The Galois action diagonalizes over \(\mathbb C\), and every eigenvalue has the form \(1+\omega+\eta\) with \(\omega,\eta\) of two-power order. This sum is nonzero because its reduction at a prime over two is 1. Thus \(v=-1\), while \(v=1\) directly satisfies the polynomial. Over a residue field a pinned primitive-Frobenius conjugate likewise pins the whole Frobenius orbit. The exponential count in the preceding section uses \(\delta\), whose exponent depends on \(n\). No claim is needed about which equation a filtration returns. Both first-shell examples admit \(u^2=c^2\) as an additional exact equation.

## A bounded-degree obstruction for all equations on one prescribed norm

Use the original integral source \(I=R\) in its coefficient metric. Given any integer budget \(d\ge1\), take the \(2d+1\) odd integers \(t=1,3,\ldots,4d+1\), put \(b=\zeta-\zeta^{-1}\), and set
\[
 z=\prod_t(t-b),\qquad h=z\bar z,\qquad x_t=z\frac{t+b}{t-b}.
\]
Every \(x_t\) is integral by cancellation of its denominator in the product. Since \(\tau b=\bar b=-b\), one has \(x_t\bar x_t=h\), \(\tau h=h\), and
\[
 a_t=\frac{x_t}{\tau x_t}=c_0\left(\frac{t+b}{t-b}\right)^2,
 \qquad c_0=z/\tau z.
\]
The cap of this entire prescribed-norm shell is its exact grade \(\operatorname{Tr}_{K/\mathbb Q}(h)/n\), at most \(\prod_t(t^2+4)\) by \(|g(b)|\le2\) and \(g(b)\) purely imaginary. The scale of the original source is one. Thus fixed \(d\) allows a cap independent of \(n\), and \(d=O(\log n/\log\log n)\) allows a polynomial cap. At the dyadic prime \(b\) belongs to the maximal ideal, so every \(t\pm b\) is a unit. Each pair is congruent modulo \(2R\), giving \(a_t\equiv c_0\equiv1\bmod 2R_{(1-\zeta)}\). All the witnesses lie in the same dyadic trial.

Let \(P\) be any polynomial with coefficients in \(K\) in any subset of the conjugate phase coordinates, valid on this dyadic trial of the prescribed shell. Suppose the sum of its separate degrees is at most \(d\). Substitute in coordinate \(g\) the rational function
\[
             g(c_0)\left(\frac{T+g(b)}{T-g(b)}\right)^2 .
\]
After multiplying by the corresponding denominators to their separate degrees, the numerator in \(T\) has degree at most \(2d\). The \(2d+1\) distinct positive rational parameters used above are zeros and are not poles. Hence the rational function is identically zero. The same statement holds for each Galois translate because the parameter set is rational and substitution commutes with conjugation of the coefficients and relabeling the coordinates. Every coordinate of the resulting curve is nonconstant. Its coordinates already obey both reciprocal identities, since \(\tau c_0=\bar c_0=c_0^{-1}\). The ideal generated by **all** the indicated shell equations and their translates has no nonzero polynomial on any one coordinate, even after taking its radical. The same argument applies to Laurent supports after translating each exponent interval to start at zero and charging its width.

Here the actual witnesses are on a specified higher grade of \(R\). The interpolation argument gives no assertion about the full ideal of the finite shell, relations of larger degree, additional arithmetic tests, or the cost of exploiting a positive-dimensional relation directly. A two-signed-root construction for physical word coordinates uses an analogous polynomial-grid argument; the present family preserves a single prescribed Hermitian value and its dyadic phase trial. [First-shell power-sum construction](BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md#an-actual-first-shell-with-a-positive-dimensional-component)

## A metric on the actual coefficient ideals which recovers the quadratic equation

On the rotated four-packet inputs above one can obtain the quadratic by a filtration calculation, starting from the marked Gram and a coarse phase approximation. Use the ordinary orthogonal indecomposables and the permutation induced by multiplication by $\zeta$. Every cycle has length divisible by four: the four displayed integral orthogonal packets are permuted in a four-cycle, and the unique ordinary indecomposable refinement respects them. Put alternating signs on each cycle to make an integral orthogonal involution $S$ anticommuting with $\zeta$. This construction only uses acquired ordinary factors. Equivalently the unary parity algorithm may supply a verified anticommuting involution with integral complementary projectors. Test the acquired integer map against the original Gram, both identities $S^2=1$ and $S J=-J S$ for the mark $J$, and integrality of both $(1\pm S)/2$ on $I$. On a general input its existence is a measured premise. [Marked parity decomposition](DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md)

In the unary chart $S(b)=c'\tau b$ for a scalar $c'$, because $\tau\zeta=-\zeta$. Its being an isometry implies $c'\bar c'=1$ in the coefficient metric, by the nondegenerate trace pairing, and $S(I)=I$ gives $J_0=I/(\tau I)=c'R$. Orthogonal integral eigenspaces contain all firsts in their union. Both signs occur because $\zeta$ interchanges the eigenspaces. Thus each first phase is $c'$ or $-c'$. The indicated procedure need not select the original packet's sign convention.

Use the full coefficient lattice $M=R\oplus J_0^{-1}\oplus J_0^{-2}$ for $f_0+f_1 X+f_2X^2$. Form $T\in K$ with every complex absolute error $|\sigma(T-c'^2)|\le 1/8$. This requires only coarse approximations to $(S(b)/\tau b)^2$ on a written nonzero $b$. Rational rounding in the power basis gives the stated error using coefficient error $\le1/(8n)$, with precision for the original division charged to its binary size. In each complex embedding give $M$ the positive metric
\[
               |f_0+Tf_2|^2+|f_1|^2+\tfrac1{16}|f_2|^2
\]
and use the ordinary normalized trace across embeddings. There is no exact vanishing row in the definition of the metric. Evaluation at either sign lands in $R$ and has squared operator norm at most $2+16/64=9/4$ by Cauchy. Conversely the rank-one module generated by $(-1,0,c'^{-2})$ is in $M$ and has squared normalized scale at most $1/16+1/64=5/64$. The first canonical slope is at most this value, including if the line must be saturated. Every canonical term of squared scale strictly below $4/9$ in the initial prefix therefore vanishes at both signs by the filtration evaluation lemma. This prefix is nonzero and its field span must be exactly the line generated by $X^2-c'^2$. The rank-three calculation acquires that row at the original first grade, however large the inherited normalized minimum. Solving the resulting two phase lines leaves the corresponding half-field word problems. The same acquired $S$ also gives the phases directly on this example. [Filtration evaluation on the original word](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)
