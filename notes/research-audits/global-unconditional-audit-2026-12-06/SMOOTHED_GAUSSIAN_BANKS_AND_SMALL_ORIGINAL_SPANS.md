# Smoothed Gaussian banks and small original spans

Alexander Kolpakov — Advent 2026

Private analytical note, 11 December 2026. This is a limitation of two specified Gaussian-bank constructions, not a lower bound for exact lattice search or for adaptive moment-and-cut algorithms. All metric quantities below refer to the original lattice.

## 1. The proposed operation and its scope

Let \(M\) be a Euclidean lattice of ordinary rank \(n\), with a rational positive Gram matrix, and let \(\mathcal F\) be its nonzero shortest vectors. Write \(g=\operatorname{covol}(M)^{2/n}\). A small ordinary rational span can be searched by a low-dimensional exact lattice algorithm. The question addressed here is whether a bank of warm Gaussian words supplies an occupied span of that kind without already knowing a first word.

Fix a rational subspace \(W\subset M_{\mathbb Q}\), of dimension \(d_0\), before drawing the fresh bank. The space may have been acquired from the original input or from earlier data. Conditional on those earlier data it is fixed. We count only first words outside \(W\); any first already in \(W\) is a separate, already occupied search problem.

The bank consists of at most \(B\) draws \(X_i\). Their centers and widths may depend on all previous outcomes. We consider every space
\[
 W+\operatorname{span}_{\mathbb Q}\{X_i:i\in I\},\qquad |I|\le m.
\tag{1}
\]
Thus the index set may be chosen after inspecting the whole bank. Any subsequent exact optimization inside these spaces is allowed. A span of \(m\) differences of bank endpoints is covered after replacing \(m\) by \(2m\), or by the actual number of distinct endpoints. This does not include arbitrary spaces constructed nonlinearly from the sample coordinates.

The Gaussian suppliers used below are the finite Fourier construction and the recently audited quotient-Gaussian reduction. Their source pins are recorded in Section 7. The probability argument itself uses only Poisson summation and finite-field rank counting, both developed here.

## 2. A pointwise residue bound

For an odd prime \(p\), suppose every conditional ideal draw has law \(D_{M,s,c}\) with
\[
 \delta_p(s):=\sum_{0\ne u\in M^\#}
       \exp(-\pi s^2\|u\|^2/p^2)\le\delta<1.
 \qquad \kappa:=\frac{1+\delta}{1-\delta}.
\tag{2}
\]
The center \(c\) is arbitrary. Poisson summation gives, for every \(a\in M/pM\),
\[
 \Pr[X\in a+pM]
 =\frac{\rho_s(a+pM-c)}{\rho_s(M-c)}
 \le \kappa p^{-n}.
\tag{3}
\]
Indeed the numerator is at most
\(s^n(1+\delta)/(p^n\operatorname{covol}M)\), and the denominator is at least
\(s^n(1-\delta)/\operatorname{covol}M\). The latter uses
\(\delta_1(s)\le\delta_p(s)\). This is a pointwise multiplicative bound, not an additive total-variation estimate on the residue distribution.

Put \(L=M\cap W\) and \(\overline M=M/L\), a free ordinary lattice of rank \(q=n-d_0\). Saturation of \(L\) makes the quotient free, without a principal-ideal assumption. Summing (3) over the \(p^{d_0}\) preimages of each quotient residue shows
\[
 \Pr[\overline X=u\pmod {p\overline M}\mid\text{the past}]
 \le\kappa p^{-q}.
\tag{4}
\]
For any fixed \(j\) distinct indices, the joint residue law is consequently bounded pointwise by \(\kappa^j\) times the law of \(j\) independent uniform columns in \(\mathbb F_p^q\). This follows by iterated conditioning; omitted draws and adaptive centers need not be independent.

## 3. Rational containment and saturation at \(p\)

Let \(y\in\overline M\setminus\{0\}\). Write \(y=p^\nu y_0\), where \(y_0\) has at least one coordinate prime to \(p\). This normalization is a proof device for the fixed target; the algorithm need not know \(y\). In particular a primitive original first can project to a nonprimitive quotient vector, and no contrary assertion is used.

Suppose \(j<q\) sample columns have full rank modulo \(p\). An invertible \(j\)-row minor over \(\mathbb Z_p\) shows that their \(\mathbb Z_p\)-span is saturated in their \(\mathbb Q_p\)-span. Hence
\[
 y\in\operatorname{span}_{\mathbb Q}(\overline X_{i_1},\ldots,
 \overline X_{i_j})
 \quad\Longrightarrow\quad
 \overline{y_0}\in\operatorname{span}_{\mathbb F_p}
 (\overline X_{i_1},\ldots,\overline X_{i_j})\bmod p.
\tag{5}
\]
One can see this directly by solving the unit minor for the coefficients of \(y_0\); those coefficients are \(p\)-integral. Rank failure is charged separately, so no denominator of a rational containment relation has been silently discarded.

For \(j\) uniform columns in \(\mathbb F_p^q\), the rank-failure probability is at most
\(p^{j-q}/(p-1)\). Conditional on full rank their span is a uniform \(j\)-space, and the probability it contains a fixed nonzero vector is
\((p^j-1)/(p^q-1)\le p^{j-q}p/(p-1)\).
For any fixed set of \(F\) nonzero quotient targets, (4), (5) and a union bound therefore give the safe bound
\[
 \Pr[\text{some target lies in the rational sample span}]
 \le 2(F+1)\kappa^j p^{j-q}.
\tag{6}
\]
The shared rank-failure event is counted only once; the displayed estimate deliberately leaves slack.

## 4. The entire offered inventory

The shortest-vector packing bound gives \(|\mathcal F|\le3^n\): disjoint open balls of radius \(\lambda_1(M)/2\) around first vectors lie in the ball of radius \(3\lambda_1(M)/2\). Distinct quotient images can only reduce their count. Taking the union over all subsets of the bank, for \(1\le m<q\), proves
\[
 \Pr[\exists I,\ |I|\le m:\ (W+\operatorname{span}_{\mathbb Q}X_I)
       \cap(\mathcal F\setminus W)\ne\varnothing]
 \le 2(3^n+1)p^{d_0-n}
       \sum_{j=1}^{m}\binom Bj(\kappa p)^j.
\tag{7}
\]
For \(p=5\) and \(\delta=1/64\), \(\kappa=65/63\). For example the logarithm of the right side is at most
\[
 -n\log(5/3)+d_0\log5
       +m\log(5\kappa B)+O(\log(m+1)).
\tag{8}
\]
Consequently \(B=\exp(O(\log^2 n))\) and \(m,d_0=O(\log^2 n)\) give an exponentially small ideal-law probability. Even offering every such small subset does not alter that conclusion. Exact low-dimensional search cannot recover a word absent from its entire offered family.

Equation (7) is uniform in the fixed space \(W\), so it can be applied conditionally after earlier computation. It does not permit choosing a new arbitrary \(W\) from this same fresh bank and ignoring its dependence. A single predetermined rotation of each fresh draw preserves the argument under an invariant metric. Offering all rotations of the same draw creates correlated columns and is not covered by the independent-column estimate. The full field span of a nonzero unary word already has ordinary dimension \(n\).

## 5. Actual finite-clock Gaussians at the narrowed width

Suppose each actual conditional sampling call is within total variation \(\epsilon\) of its ideal Gaussian, uniformly over its adaptive input. The hybrid coupling of at most \(B\) calls adds at most \(B\epsilon\) to (7). Rejected or retained samples may be selected arbitrarily after a bounded number of raw calls; count all raw calls in \(B\), rather than conditioning a Gaussian law on a radius test without charging that conditioning.

For a unary cyclotomic module, semistability of its dual gives a source-computable sufficient condition for (2). Put \(\tau=10(\lceil\log_2(2n)\rceil+2)\). Reverse Minkowski and the least-norm bound give
\[
 \delta_p(s)\le\tfrac12\exp\{-\pi[s^2/(p^2g)-\tau^2]\}
 \quad\text{if }s^2/(p^2g)\ge\tau^2.
\tag{9}
\]
Thus \(s^2/g\ge25(\tau^2+\log32/\pi)\) suffices for the displayed choice \(p=5\), \(\delta=1/64\). Rational upper bounds and determinant-power comparisons make this a finite-bit choice; no spectral statistic of an unknown first is required.

The all-center Fourier supplier with affine-list cutoff \(C\ge1\) permits, after increasing its absolute width constant,
\[
 s^2/g=O(\log^2(2n)+n/C+\log(1/\epsilon)).
\tag{10}
\]
Take the written dyadic \(\epsilon=2^{-\lceil2K n/C\rceil}\), with fixed positive rational \(K\). Then \(\epsilon\le\exp(-K n/C)\), its bit length is \(O(1+n/C)\), and (10) keeps the narrowed squared width order \(O(\log^2(2n)+n/C)\). The supplier's accuracy and original-height prices remain those of its explicit uniform clock. Under
\(n/C\,/\log^2(2n)\longrightarrow\infty\), the additional \(B\epsilon\) is smaller than every inverse strict-quasipolynomial success threshold when \(\log B=O(\log^2 n)\). The conclusion is quantitative at each input via (7) and \(B\epsilon\); it does not infer that condition merely from a fixed-\(C\) existence theorem.

This applies in particular to integral unimodular unary inputs at a high normalized minimum, but uses no high-minimum assumption. It concerns the original Gaussian law and the original firsts, not a hypothetical isotropic continuous replacement.

## 6. A dual version for freshly chosen zero equations

There is also a simple, differently scoped constraint test. Suppose \(k\) fresh dual Gaussian words satisfy the analogue of (3) on \(M^\#/pM^\#\), uniformly after earlier outcomes. For a fixed first \(x\), primitivity in \(M\) makes its pairing a nonzero functional modulo \(p\). Each exact equation \(\langle Y_i,x\rangle=0\) then has conditional probability at most \(\kappa/p\). Therefore
\[
 \Pr[\text{the common exact kernel contains a first}]
 \le3^n(\kappa/p)^k,
\tag{11}
\]
with the same additive actual-sampler error. In particular a specified fresh sequence of \(n-O(\log^2 n)\) zero equations almost never supplies an occupied small-dimensional kernel at \(p=5\). A quasipolynomial inventory of such fresh procedures can be union-bounded. This statement does not cover selecting an arbitrary large incident subset out of one huge bank after seeing all outcomes, nor nonzero score-label enumeration.

Neither (7) nor (11) excludes new information from complete affine lists, nonlinear tag operations, coherent measurements beyond these draws, or iterative original-query cuts. In particular an empty acquired plane can still be useful in a separately proved word-or-cut procedure. What fails here is the unconditioned occupancy premise for the two specified small-dimensional Gaussian constructions.

## 7. Source contracts and preservation

The Gaussian normalization, finite clocks and pointwise decoder amplification are those of **GAUSSIAN_SAMPLING_AND_LINEAR_RADIUS_GAIN_FROM_AFFINE_IDEAL_LISTS.md**, frozen SHA256 `20ac82dc2a4d33acc09b60d8028efa30c9e244254ba63470da9c17be0d982418`, and its primary Construction B.1/Proposition B.2. The current all-rank quotient extension is **QUOTIENT_GAUSSIANS_AND_ALL_SUCCESSIVE_MINIMA_AT_FIXED_CYCLOTOMIC_RANK.md**, frozen SHA256 `a0168fd7540386f0ae529d9f25a5eb41d0ca28712528313fa76e325972403897`; this note needs only its unary sampling contract. The modular proof does not import the separate growing-cutoff uniformization theorem.

The earlier private ramified-cooling note `b1411dcc17bdaad4819c443fe5ffdbe9cd8a04b39ae536636ec6968a57788caf` concerns postselection cost, and the measured-coset note `f9d22620263b3d558e920f405387a89df314f41102319eef3a22e6cc05031a6c` concerns nested original coset lists. Neither supplies the small-span argument above. No prior source or repository file is changed.

## 8. Correlated rotations: a modulus with two large residue fields

The preceding independent-column proof does not apply to all rotations of a shared draw. A separate argument does cover those correlated columns. In this section, distinguish the ring degree \(n\ge2\), a power of two, from the ordinary dimension \(N=rn\) of a full native-rank-\(r\) module \(M\) over \(R=\mathbb Z[\zeta_{2n}]\). Its exact integral mark is denoted by \(J\). The metric is invariant under \(J\); it can be rational, fractional in its coordinate realization, and globally nonfree as an \(R\)-module.

The mark satisfies \(J^n=-I\) and has characteristic polynomial \((X^n+1)^r\). For \(p=13\),
\[
 \operatorname{ord}_{2n}(13)=n/2,
 \qquad R/13R\simeq\mathbb F_{13^{n/2}}\times\mathbb F_{13^{n/2}}.
\tag{12}
\]
Here the case \(n=2\) is immediate. For \(n=2^k\), \(k\ge2\), the identity
\(v_2(13^{2^j}-1)=j+2\), \(j\ge1\), proves the order assertion. The primitive \(2n\)-th roots therefore have two Frobenius orbits of length \(n/2\). Since \(13\nmid2n\), the factors are separable. On \(M/13M\), each factor occurs with multiplicity \(r\), as follows from the characteristic polynomial and the squarefree annihilating polynomial \(X^n+1\). This argument works in an ordinary integral basis of the actual module; no choice of free ideal coordinates is needed.

Consequently, for every nonzero \(f\in\mathbb F_{13}[X]\) with \(\deg f<n\),
\[
 \operatorname{rank}_{\mathbb F_{13}} f(J)\ge N/2.
\tag{13}
\]
The polynomial cannot vanish on both residue-field factors, and it is invertible on every factor on which it does not vanish.

Fix \(W\subset M_{\mathbb Q}\) of ordinary dimension \(d_0\) before the fresh bank, as above. Let \(\overline M=M/(M\cap W)\). Assume every conditional ideal draw obeys
\[
 \sum_{0\ne u\in M^\#}e^{-\pi s_i^2\|u\|^2/13^2}\le\delta,
 \qquad \kappa=(1+\delta)/(1-\delta).
\tag{14}
\]
Offer all \(nB\) columns \(J^aX_i\), \(0\le a<n\), \(1\le i\le B\). Negative signs and all further powers give no additional directions because \(J^n=-I\).

Choose \(j\) distinct offered pairs \((i,a)\), and fix a nonzero coefficient tuple in \(\mathbb F_{13}^j\). Group its terms as
\(\sum_i f_i(J)X_i\), with \(\deg f_i<n\). Within one sample, the selected exponents are distinct. Thus the last active sample index \(i_*\) has \(f_{i_*}\ne0\), including when some other groups vanish. Condition on every sample before \(i_*\). No later sample is active in this fixed tuple.

Projection to \(\overline M/13\overline M\) lowers the rank in (13) by at most \(d_0\). Applying the pointwise full-module residue bound (3), now in dimension \(N\), gives for every fixed quotient target \(u\)
\[
 \Pr\left[\sum_i f_i(J)X_i=u\pmod {13\overline M}
                  \mid\text{the past before }i_*\right]
 \le\kappa\,13^{d_0-N/2}.
\tag{15}
\]
If the exponent is positive this is simply a valid loose bound. More explicitly, a rank-\(a\) map on the residue space has fibers of size at most \(13^{N-a}\), and each residue has probability at most \(\kappa13^{-N}\). This is a one-sample argument: it incurs only one factor \(\kappa\), not one factor for every correlated column.

For these \(j\) offered columns, rank failure in the quotient is the union of (15) with \(u=0\) over at most \(13^j-1\) nonzero tuples. If rank does not fail, the same \(\mathbb Z_{13}\)-saturation argument as Section 3 applies to the actual rotated columns. For each first \(x\notin W\), normalize the ordinary 13-content of its nonzero quotient image. Rational containment forces that fixed nonzero primitive residue to be a linear combination of the columns. The coefficient tuple is nonzero, so (15) applies again. Neither the projected first nor its content is supplied to the algorithm.

Using \(|\mathcal F|\le3^N\), and taking the union over all offered column subsets, proves the following explicit bound for \(1\le m<N-d_0\):
\[
 \begin{split}
 &\Pr\big[\exists I,\ |I|\le m:
 (W+\operatorname{span}_{\mathbb Q}\{J^aX_i:(i,a)\in I\})
                   \cap(\mathcal F\setminus W)\ne\varnothing\big]\\
 &\hspace{6mm}\le
 \kappa(3^N+1)13^{d_0-N/2}
       \sum_{j=1}^m\binom{nB}{j}(13^j-1).
 \end{split}
\tag{16}
\]
Rank failure is again shared by all targets. Distinct selected pairs can happen to produce identical vectors; that event is included in the charged rank failure.

In particular, for fixed \(\delta<1\), the logarithm of this bound is at most
\[
 -N\log(\sqrt{13}/3)+d_0\log13
       +m\log(13nB)+O(\log(m+1)+\log\kappa).
\tag{17}
\]
Since \(\sqrt{13}>3\), a quasipolynomial bank and \(m,d_0=O(\log^2 N)\) still give exponentially small ideal-law occupancy. Equation (16) grants even all subsets, whether or not the algorithm can afford to process that entire inventory. A span of \(m\) signed, rotated endpoint differences uses at most \(2m\) offered columns and satisfies the corresponding bound with that replacement.

For actual conditional samplers the additive error is \(B\epsilon\), once per fresh sample, not \(nB\epsilon\) for its deterministic rotations. The explicit dyadic accuracy in Section 5 applies unchanged. In the unary case the sufficient smoothing condition is now
\[
 s^2/g\ge169(\tau^2+\log32/\pi)
\tag{18}
\]
for \(\delta=1/64\). Increasing the constant in the narrowed-width supplier enforces this without changing its asymptotic width or original-height exponent. In higher native rank, (16) requires precisely (14); the quotient-Gaussian proof supplies an analogous sufficient width in terms of the largest canonical slope, with the fixed-rank block factor charged. No claim replaces that largest slope by the least slope in an unstable source.

All field-factor and finite-field facts used here are proved above. Saturation, quotient coordinates and any chosen rank test are computable by ordinary integer normal forms and rational arithmetic. The probability statement permits arbitrary adaptive centers; an implementation still pays their actual written bit lengths and all work constructing them. No bound on that extra work follows merely from the number of draws. The bound makes no assumption that unknown first coordinates or an occupied label are available. It still leaves nonlinear operations, old-query cuts and nonzero score-label selection outside its scope. Sections 1–7 are preserved verbatim from the frozen source `2f5fbc06120617c53dcfab79f3814e75108a6728ba0813e5885c7bb573ff3c78`.
