# Characteristic-two theta readout: CRT tags and the remaining contraction

Alexander Kolpakov

8 December 2026. Research audit; the published manuscript release is unchanged.

For a systematic graph with a dyadic modulus, one randomized scalar
evaluation can preserve the information needed to detect the first minimum.
It does **not** require listing the residues modulo three. The outstanding
operation is the exact weighted, capped zero-syndrome coefficient. Neither
small characteristic nor a low-order expansion at the augmentation ideal
prices that operation on all inputs.

This note separates that positive readout result from two limits of specific
contraction interfaces. All statements are algebraic; no new numerical
experiment is used.

## 1. The sharp collision-free radius modulo three

Let \(L\) be a Euclidean lattice, let \(q\) denote squared norm, and put
\(\mu=\min_{0\ne w\in L}q(w)\). Reduction modulo \(3L\) is injective on
the **open** ball \(q<3\mu\).

Indeed, suppose \(x-y=3w\ne0\). Set \(a=x-w\), \(b=y+w\). If either
is zero, one of \(x,y\) equals \(\pm2w\), so its squared norm is at least
\(4\mu\). Otherwise \(a,b\ne0\), and
\[
 q(x)+q(y)-4q(w)=q(a)+q(b)\ge2\mu.
\]
Thus \(q(x)+q(y)\ge6\mu\), and some endpoint has squared norm at least
\(3\mu\).

The constant is sharp on an actual systematic dyadic graph. In any dyadic
cyclotomic coefficient ring \(R\), take
\[
 L=\{(x_1,x_2,y)\in R^3:y\equiv x_1+x_2\pmod{4R}\}
\]
with ordinary coefficient norm. Its minimum is two: a single coefficient
axis violates the check, while \((1,0,1)\) has squared norm two. The words
\[
 x=(1,1,2),\qquad y=(-2,1,-1)
\]
both have squared norm six and satisfy \(x-y=3(1,0,1)\in3L\).

If \(L\subseteq\mathbb Z^D\) has a two-primary ambient quotient, then
\(L\cap3\mathbb Z^D=3L\): multiplication by three is invertible on
\(\mathbb Z^D/L\). Physical coordinate residues modulo three therefore
give these intrinsic labels. This improves the elementary \(9\mu/4\)
bound to the sharp open threshold \(3\mu\), without supplying a label.

### Convex restrictions

For any convex real set \(K\), reduction modulo \(3L\) also distinguishes
all least-energy nonzero words in \(L\cap K\), regardless of their energy
relative to \(\mu\). If distinct minimizers \(u,v\) differed by \(3z\),
then \(u+z\) and \(u+2z\) would be two distinct lattice points in the
segment between them. Strict convexity gives both strictly smaller squared
norm. At least one is nonzero, a contradiction. Coordinate interval and
equality pins are convex restrictions. Arbitrary nonconvex pins need not
work: in \(\mathbb Z\), the allowed set \(\{-3,3\}\) has two minimizers
with the same residue.

## 2. One randomized evaluation preserves the first occupied grade

Assume ordinary coefficient norm, so all grades are integers. For an
integer cap \(B\ge1\), form the polynomial over \(\mathbb F_2\)
\[
 P_B(T,Z_1,\ldots,Z_D)
 =\sum_{\substack{w\in L\\0<q(w)\le B}}
   T^{q(w)}\prod_{i=1}^D Z_i^{[w_i]_3},
 \qquad [w_i]_3\in\{0,1,2\}.
\]
Then \(P_B\ne0\) if and only if \(B\ge\mu\). If occupied, its
coefficient at \(T^\mu\) is a sum of distinct monomials by Section 1.
Higher grades cannot cancel it. This works at **any cap**, even after
residues collide at higher grades. The same argument works after coordinate
interval pins, using their own least positive occupied grade.

The total degree is at most \(B+2D\). Independent uniform evaluation of
all scalar variables in \(\mathbb F_{2^k}\), with
\(2^k>4(B+2D)\), is nonzero with probability at least \(3/4\) whenever
the cap is occupied. An empty cap always evaluates to zero. The field degree
is \(O(\log(B+D))\); field construction and arithmetic have expected
polynomial bit cost. Repetition reduces the false-empty probability.

This substitution is valid in the physical product. Let
\(A:\mathbb Z^D\to G\) be the syndrome map, with kernel \(L\), and set
\(g_i=Ae_i\). Each coordinate contributes exactly one factor
\[
 F_i=\sum_{a=-\lfloor\sqrt B\rfloor}^{\lfloor\sqrt B\rfloor}
       T^{a^2}Z_i^{[a]_3}[a g_i].
\]
The zero-syndrome coefficient of \(\prod_iF_i\), retaining only grades
at most \(B\) and deleting the zero word, is \(P_B\). Local scalar
substitution preserves this identity. It is **not** an evaluation
homomorphism of the group algebra of \((\mathbb Z/3)^D\): no relation
\(Z_i^3=1\) is imposed or required. Each physical coordinate is chosen
once, so intermediate multiplication need not reduce its tag. Restricting
the summation intervals implements the pins.

In contrast, the untagged zero-syndrome theta series over \(\mathbb F_2\)
is identically one, because every nonzero word is paired with its negative.
Deleting zero makes that untagged series identically zero.

### Search and the exact supplier being assumed

Suppose the evaluated capped coefficient above can actually be computed,
including after coordinate interval restrictions. Unrestricted queries find
\(\mu\) by binary search below a public integral upper bound. At cap
\(\mu\), interval bisection in each coordinate recovers a shortest word
in \(O(D\log(2+\mu))\) further queries. Amplify the confidence of each
query, and verify the returned word in the original lattice. If zero is
allowed by the pins, subtract its contribution; otherwise subtract nothing.
Verification certifies feasibility; optimality retains the amplified error
probability of the decisions. With a public upper bound \(U\), fresh
randomness and \(O(\log((1+D)\log(2+U)/\delta))\) repetitions per query
bound the total error by \(\delta\).

There is no explicit \(3^D\) tag table or character transform in this
readout. There is also no algorithm here for the assumed capped coefficient.
Writing the product or evaluating scalar weights does not compute that
coefficient. Explicit leaf expansion already costs on the order of
\(D\sqrt B\) terms; explicit syndrome tables may be much larger.

### Encoding the cutoff as another dyadic syndrome

The cutoff can be moved into a finite group without changing the missing
operation. Set \(k=\lceil\log_2(B+1)\rceil\), add binary slack choices
with weights \(1,2,\ldots,2^{k-1}\), and take the least power of two
\(M_E>DB+2^k-1\). Give physical choice \(a\) an additional syndrome
\(a^2\pmod{M_E}\), and ask for total energy syndrome \(B\). No wrap
is possible. Each word through \(B\) has exactly one slack completion;
words above \(B\) have none. Delete the zero-word contribution when
applicable. Retaining \(T^{a^2}\) as a scalar weight gives the same
\(P_B\) evaluation.

There are only \(k\) slack factors and \(\log M_E\) bits in the extra
modulus. Its numerical order remains on the scale of \(DB\). This does
not supply a small table or a fast return coefficient.

## 3. A first-shell obstruction to low-order syndrome differences

Let \(Q=2^e\ge8\), and compare the systematic graphs
\[
 L_0:\ y\equiv x\pmod{QR},\qquad
 L_1:\ y\equiv(1+Q/2)x\pmod{QR}.
\]
They separate coefficientwise. Their minima are respectively two and eight.
For \(L_1\), even \(x\) satisfies \(y\equiv x\pmod Q\), with the
nonzero minimum attained by \((2,2)\). If \(x\) is odd, \(y\) is odd;
cost below eight would force \(|x|=|y|=1\), which the congruence excludes.
The case \(x=0,y\ne0\) has cost at least \(Q^2\).

Write the syndrome algebra as
\[
 \mathbb F_2[(\mathbb Z/Q)^n]
 =\mathbb F_2[u_1,\ldots,u_n]/(u_1^Q,\ldots,u_n^Q),
 \qquad u_i=X_i+1,
\]
and let \(J=(u_1,\ldots,u_n)\). In an input-coordinate leaf, changing
\(H_0\) to \(H_1\) multiplies the term for \(a\) by
\(X_i^{-(Q/2)a}\). For every integer \(a\),
\[
              X_i^{-(Q/2)a}-1\in J^{Q/2}.
\]
For odd \(a\) this is \(u_i^{Q/2}\); for even \(a\) it is zero.
Hence the two entire products agree modulo \(J^{Q/2}\). This holds with
independent common physical-coordinate scalar weights, formal energy
variables, full mod-three tags, interval pins, and common energy-syndrome
factors. Common energy truncation preserves the agreement.

At cap two the tagged zero-return polynomial for \(L_0\) is nonzero,
whereas that for \(L_1\) is zero. For example, the tag specifying one
coefficient pair \((1,1)\) occurs exactly once for \(L_0\). Thus an
interface retaining **only syndrome jets of total order below \(Q/2\)**
cannot answer this first-shell query. The required order can be exponential
in the written bit length of \(Q\).

This is information loss in that interface. The full slopes are easy to
distinguish, and a sparse calculation can handle a high-order term directly.
No time lower bound for arbitrary symbolic contraction, adaptive
preprocessing, or exact SVP follows.

## 4. Nilpotence does not reduce generic linear merge rank

For any finite group \(G\) and any field, the pairing
\[
                    (f,g)\longmapsto[1](fg)
\]
on its group algebra is nondegenerate: its group-basis matrix is the inverse
permutation. Its rank is \(|G|\).

For \(G=C_Q\) in characteristic two, the nilpotent basis gives
\[
              [1](u^i u^j)=\mathbf1_{i+j<Q},\qquad0\le i,j<Q.
\]
This anti-triangular matrix still has rank \(Q\). For a product of dyadic
cyclic groups, zero-return on every allowed monomial \(\prod u_i^{a_i}\)
equals one. In particular deleting the top monomial
\(\prod u_i^{Q_i-1}\) can change the answer.

An exact merge based on fixed linear summaries of **arbitrary** partial
histograms therefore needs at least \(|G|\) field coordinates on either
side. This does not automatically cover special physical products,
input-dependent nonlinear descriptions, or a direct coefficient algorithm.
Likewise Frobenius powers can collapse the syndrome to augmentation, but
that collapse loses the return information.

## 5. Existing positive contraction and the unresolved step

The repository already prices a characteristic-two contraction for actual
sparse factors that pair modulo a high nilpotent power. Its cost charges
measured unmatched factors, discrepancy orders, recursive omissions, and
marks. It also prices a terminal calculation close to the top nilpotent
degree. These are input-tested operations, not consequences of small
characteristic alone.
[Paired-factor range parity](../../FROBENIUS_PAIRED_RANGE_PARITY.md)

An earlier periodic route constructs an informative signed-orbit mark and
an exact polar recursion, distinguishing the cost of writing the circuit
from returning its coefficient.
[Periodic symbolic route](../original-target-2026-12-05/continuation/PERIODIC_SYMBOLIC_ROUTE.md)

The mod-three evaluation removes a needless exponential tag readout from
the present proposal. It does not prove that the heterogeneously weighted
physical factors satisfy the paired-factor bounds, nor that an alternative
contraction has uniformly bounded cost. An unrestricted argument must still
compute the weighted zero-return with the physical cutoff, charging all
arithmetic and extraction. Finite quadratic phase sums are a different
observable and can lose the minimum.
[Modular-phase audit](MODULAR_PHASE_READOUT_AUDIT.md)

The sharp radius, convex-pin argument and low-jet example received
independent algebraic checks. This is neither an unrestricted SVP algorithm
nor a lower bound against one.

## 6. Independent audit of the subsequent coherent tags

The peer's Frobenius-coherent replacement passes. With \(m\) tracks,
\(b=2^\ell>8(B+m+1)\), \(K=\mathbb F_{b^{2n}}\), independent uniform
\(\alpha_t\in K\), and \(T\in\mathbb F_b\), the tag at site \(j\) is
\[
 \alpha_t^{b^j\mathbf1_{a\equiv1\ (3)}
              +b^{j+n}\mathbf1_{a\equiv-1\ (3)}}.
\]
The track exponents uniquely encode the mod-three words in base \(b\),
and each is at most \(b^n(b^n-1)/(b-1)<|K|/(b-1)\). First preserve one
nonzero coefficient polynomial by choosing \(T\), then apply multivariate
polynomial identity testing to the \(\alpha_t\)'s. The total false-empty
probability is at most \(B/b+m/(b-1)\), including under convex pins. Field
elements use \(2n\ell\) bits.

Let \(\tau\) apply coefficient \(b\)-Frobenius and multiply the syndrome
by \(\zeta\), fixing the grade coordinate. Symmetric unpinned leaves obey
\(F_j=\tau^jF_0\) and \(\tau^nF_0=F_0\): signed wrap exchanges the two
tag blocks, uses \(\alpha^{b^{2n}}=\alpha\), and negates the coordinate.
Repeated \(P_{2s}=P_s\tau^s(P_s)\) gives logarithmically many group-algebra
gates. Prefix search leaves a known monomial, one interval leaf, and remaining
runs handled by binary decomposition. This counts algebra gates, not the bit
cost of their products or return coefficients. If a site metric couples
tracks, its true joint quadratic cost must be retained in a joint site leaf.
The unmarked norm has prior in
[Two-bit syndrome orbits](TWO_BIT_SYNDROME_ORBITS.md); the useful change is
the noncancelling physical fingerprint compatible with that norm.

The exact fingerprints still meet Section 3's low-jet obstruction. At cap
two the respective positive returns are
\[
 T^2\operatorname{Tr}_{K/\mathbb F_b}(\alpha_1\alpha_2),\qquad0.
\]
The first is nonzero with probability \((1-1/b)^2(1-1/|K|)\), although
the products agree modulo \(J^{Q/2}\). Thus the short coherent circuit
does not repair extraction from low jets.

An unpinned full product is \(\tau\)-invariant, so its zero coefficient
lies in \(\mathbb F_b\). Its ordinary field trace from \(K\) is zero
since \(2n\) is even. A trace-one scalar multiplier repairs this algebraic
loss without computing the coefficient. Pinned returns can lie in all of
\(K\).

### Odd five-primary extraction

For an odd group \(G\), \([0]f=\operatorname{Tr}_K(M_f)\), where \(M_f\)
is multiplication on \(K[G]\). The regular module still has \(|G|\)
coordinates. Inserting inversion instead gives
\(\operatorname{Tr}_K(M_f\operatorname{Inv})=\sum_g f_{2g}\), merely
augmentation, because doubling permutes \(G\).

A primitive \(5^e\)-th root has absolute characteristic-two degree
\(4\cdot5^{e-1}\), since two is primitive modulo five and
\(v_5(2^4-1)=1\). A compositum or relative trace does not remove this
explicit representation cost. At exponent five the field is small, but
\((\mathbb Z/5)^d\) has \(5^d\) characters; Frobenius and the marked
rotation alone give only polynomial-size orbits. Even cyclic \(5^e\)
has total simple-factor degree \(5^e\), despite only \(e+1\) factors
over \(\mathbb F_2\).

For that cyclic group write \(Z_j=\sum_{5^j\mid a}f_a\). The sum of
\(f\) over primitive \(5^j\)-th characters is \(A_j=Z_{j-1}+Z_j\)
in characteristic two: the Ramanujan sum is one exactly when
\(v_5(a)=j-1\). Thus \(f_0=f(1)+\sum_{j=1}^e A_j\) telescopes. The
\(Z_j\)'s are cheap for an explicit sparse histogram; from an unexpanded
skew product they are the unresolved partial-congruence contractions.

These are costs of conventional explicit trace representations, not lower
bounds against symbolic extraction. The coherent weights preserve the
needed information but do not yet price its return. Both this fingerprint
audit and the odd-group trace accounting received independent checks.
