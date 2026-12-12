# Recognizing and decoding physical readings on a rational normal curve

Alexander Kolpakov · 9 December 2026

Let \(E\) be a written number field and \(M\subset E^k\) a full lattice with known membership test and positive definite grade \(q\). Suppose \(N\) written \(E\)-linear rows \(\ell_i\) take \(M\) into fractional unary lattices \(L_i\). Acquire lists of **actual elements** \(S_i\subset L_i\). Write \(L=\sum_i|S_i|\).

For \(N\ge k\ge2\), one can recognize in polynomial bit time whether the row directions form distinct points on a projective image over \(E\) of the degree-\((k-1)\) rational normal curve. On a recognized frame, suppose every required word hits at least \(t\) lists, with
\[
                              t^2>(k-1)L.                               \tag{1}
\]
The decoder recovers all qualifying words in deterministic polynomial time in the written field, rows, lists, and numerical \(N,k,L\), plus the cost of acquiring the lists. In particular the join uses no Cartesian product of \(k\) lists. If the promise holds for every word through the physical cap, this gives the complete cap list with ties. One covered minimum suffices to return an exact minimum after physical verification.

The earlier coded probes price symbol tables over finite residue fields. Here the algorithm detects an evaluation structure in the given physical rows, interpolates over \(E\), and recovers the exact physical coordinates. The determinant and dual-trace constraints apply independently to the supplying frames. [Coded-probe energy audit](CODED_PROBE_ENERGY_AUDIT.md) · [Coded affine readings and soft scores](../../CODED_AFFINE_TOWER_READINGS.md) · [Caps for integral linear readings](CAPS_FOR_INTEGRAL_LINEAR_READINGS.md)

## Recognizing the sites

On this curve every \(k\)-row subset is independent. The following test verifies a passing frame without enumerating these subsets. Send the first \(k\) row directions to the coordinate axes by a change of source coordinates, rejecting singularity. If another row is present, all its entries must be nonzero. Use an invertible diagonal change to make its direction \(\mathbf1\). If a further row is present, call its direction \(v=(v_1,\ldots,v_k)\). Its entries must be nonzero and pairwise distinct, by independence with the axes and \(\mathbf1\). Keep the coordinate changes and the scales of actual rows.

Put \(\alpha_j=1/v_j\), or choose any distinct nonzero \(\alpha_j\) when \(v\) is absent. Define \(P_j(T)=\prod_{h\ne j}(T-\alpha_h)\). These form a polynomial basis by evaluation at the \(\alpha_j\). The projective vector \(P(T)\), homogenized to degree \(k-1\), takes the axis directions at the \(\alpha_j\), takes direction \(\mathbf1\) at infinity, and takes direction \(v\) at zero when prescribed. For \(N=k,k+1,k+2\), these explicit formulas establish sufficiency as soon as the indicated initial tests pass.

For larger \(N\), this candidate suffices for complete recognition. On a projectively transformed standard curve the coordinate functions form a basis of homogeneous polynomials of degree \(k-1\). The parameter of an \(E\)-rational marked point is rational over \(E\), since the map is an embedding over \(E\). Send the parameters of \(\mathbf1,v\) to infinity and zero. Each coordinate polynomial vanishes at the other \(k-1\) axes, and the leading coefficients are equal since the value at infinity is \(\mathbf1\). This forces the displayed product form. Evaluation at zero makes the axis parameters proportional to \(1/v_j\), and a parameter rescaling gives our choice.

For a remaining row \(u\), reject a repeated direction or zero entry. Choose two unequal entries, solve
\[
                  T=(u_i\alpha_i-u_j\alpha_j)/(u_i-u_j),
\]
and check proportionality of the entire row to \(P(T)\). Reject if any comparison fails or a site repeats. Distinct sites imply nonsingularity of all \(k\)-row minors by polynomial interpolation. Choose a small integer \(t_0\) outside the finite site list by trying \(0,\ldots,N\). The change \(T\mapsto1/(T-t_0)\) makes all sites finite. Transform the homogeneous basis and compute the nonzero proportionality scalars anew. The result is an invertible explicit linear map \(v\mapsto F_v\in E[T]_{<k}\), distinct sites \(T_i\), and scalars \(c_i\ne0\) satisfying \(\ell_i v=c_i F_v(T_i)\). For \(k=1\), any hit on a nonzero row gives the source coordinate by direct division; trying and checking all listed symbols suffices if one hit is guaranteed.

## Making the agreement test physical

Suppose \(q(v)=\sum_i w_iq_i(\ell_i v)\) with positive rational weights and that the lists contain every element of grade at most \(B_i\). For a physical cap \(B\), if the sum of the \(N-t+1\) smallest numbers \(w_iB_i\) is at least \(B\), every affordable word has at least \(t\) hits. Indeed a missed row costs strictly more than \(w_iB_i\). Sorting these thresholds gives a deterministic certificate, including equality. An independently certified agreement bound may also be used.

The list price must be charged. For example, for a unary child of ordinary dimension \(d\), obtain its shortest squared length \(\mu_i\) by exact ordinary SVP. If \(B_i=0\), its homogeneous list consists only of zero. Otherwise take an integer \(s_i>2\sqrt{B_i/\mu_i}\) and run one ordinary CVP on each of the \(s_i^d\) cosets modulo \(s_i L_i\), retaining a closest representative when its grade is at most \(B_i\). Any two affordable elements have distance at most \(2\sqrt{B_i}<s_i\sqrt{\mu_i}\); hence each coset has at most one. This gives a direct \(s_i^d 2^{O(d)}\operatorname{poly}(\beta)\) cost per child, or use a cheaper already certified list supplier. All lists include zero when it meets the child cap.

## Interpolation and recovery

Divide each list by its known \(c_i\). Put \(h=k-1\), \(b=hL+1\), and \(D=bt-1\). Find a nonzero polynomial \(A(T,Z)\) with monomial weights \((1,h)\) and weighted degree at most \(D\), vanishing to multiplicity \(b\) at every listed site-symbol pair. There are at most \(Lb(b+1)/2\) homogeneous linear Hasse conditions. The number of allowed monomials is
\[
       \sum_{j\ge0}(bt-hj)_+\ \ge\ (bt)^2/(2h).
\]
Since (1) has integer gap at least one, \(b(t^2-hL)>hL\). Thus the kernel is nonzero, with the full multiplicity and all arithmetic explicitly bounded. On any qualifying polynomial \(F\) the specialization \(A(T,F(T))\) has degree at most \(D\) and at least \(bt\) zeros counted with multiplicity. It vanishes identically, so \(Z-F(T)\) divides \(A\). This is the algebraic interpolation step of the Guruswami–Sudan decoder. [Guruswami and Sudan, *Improved decoding of Reed–Solomon and algebraic-geometry codes*](https://doi.org/10.1109/18.782097)

Factor the bivariate polynomial over \(E\) and extract all factors proportional over \(E^\times\) to \(Z-F(T)\) with \(\deg F<k\). There are at most \(\lfloor D/h\rfloor\) distinct such factors, including every qualifying one. Invert the known basis map on their coefficients, price membership in \(M\) by HNF, recheck the physical cap and any prescribed nonzero condition, and use the original grades. An affine source lattice can use its affine membership test in this same step. Distinct factors or equal physical grades are allowed. Rejection of false factors and completeness for ties require no shortest-vector oracle at the parent. [A. K. Lenstra, *Factoring multivariate polynomials over algebraic number fields*](https://doi.org/10.1137/0216040)

All row and site conversions require only polynomial-size linear systems over the written number field and products of at most \(k\) linear polynomials. Standard determinant bounds give polynomial binary heights. In the interpolation stage the exponents are bounded by \(D\le(hL+1)N\). Powers of a listed field element increase its represented height polynomially in this numerical exponent, field degree and input height. The Hasse system, a kernel vector, and the dense bivariate factorization therefore have polynomial bit cost in \(N,k,L,[E:\mathbb Q]\) and the written data. The field's defining polynomial, coefficient-basis arithmetic and all list-entry bits enter this cost. Thus numerical parameters and lists of strict quasipolynomial size preserve a strict quasipolynomial join with a fixed polynomial exponent on the original height. A successful chart and a passing agreement test are separate requirements.

### Unequal symbol scores

For explicitly priced nonnegative integer scores \(a_{i,z}\) on listed physical symbols, give other symbols score zero. A checkable lower bound \(S\) for the total score can incorporate the individual physical costs. At row \(i\) allow one choice per listed symbol with its exact cost \(w_i q_i(z)\), and one outside choice of score zero and cost \(w_i B_i\). A dynamic program indexed by total integral score finds the minimum relaxed cost at every score, and the smallest score compatible with \(B\) is a valid \(S\). The outside cost is a conservative lower bound even when an entire level ties. The table has at most \(1+\sum_i\max_z a_{i,z}\) entries per stage, taking an empty maximum as zero.

Write \(W=\sum_{i,z}a_{i,z}^2\) and \(W_1=\sum_{i,z}a_{i,z}\). If \(S>0\) and \(S^2>hW\), take \(b=hW_1+1\), bound the weighted degree by \(bS-1\), and impose multiplicity \(ba_{i,z}\) at each listed pair. There are at most \((b^2 W+bW_1)/2\) conditions, fewer than the monomial count by the strict integer gap. All subsequent steps are unchanged, with polynomial dependence on numerical \(W_1\) as well. This version can use the original grades when uniform hit counts are insufficient.
