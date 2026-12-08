# Joint cyclic scores: moments, normalization and conditioning

Alexander Kolpakov

This audit checks the actual coupled score supplied by the cyclic reduction, corrects an insufficient exact-frequency argument, and records the readout costs of one specified sampling family. The unrestricted exact-SVP target remains open. No numerical trials or quantum executions were performed.

The primary probability proof is [Polynomially weighted cyclic labels and shortest directions](CYCLIC_LABEL_DIRECTION_SAMPLING.md). The underlying construction and decoder are [Same-rank cyclic cube](SAME_RANK_CYCLIC_CUBE.md) and [Cayley spectral gap](CYCLIC_CAYLEY_SPECTRAL_GAP.md).

## Two kinds of moments

Put \(D=rn\), \(d_e=D/2\), and split coordinate steps into even and odd exponents. The exact centered scores satisfy
\[
 S(k)=S_0(k)+S_0(\xi k).
\]
Their mixed moment is genuinely input-dependent. Expanding \(S_0(k)S_0(\xi k)\) gives coordinate-pair terms. One integer address and two nearest-integer quotients describe each term in three integer variables; polynomial-weighted lattice-point summation computes it in polynomial bit time. This retains the common label and the actual pairing. Higher degree increases the simultaneous floor reads; its price does not follow uniformly from a fixed-dimensional theorem. [Exact floor-sum audit](COUPLED_FLOOR_SUM_AUDIT.md)

Cosine moments are different. Write \(\lambda_e,\lambda_o\) for the normalized cosine averages on the halves. Under the rough construction's bounded-relation condition through degree \(a+b\),
\[
 \mathbb E_{k\in(\mathbb Z/Q)^\times}
       \lambda_e(k)^a\lambda_o(k)^b
 = P_a^{(d_e)}P_b^{(d_e)}
   +\bigl(1-P_a^{(d_e)}P_b^{(d_e)}\bigr)
        \frac{\mu_{\rm Mob}(Q)}{\varphi(Q)}.                 \tag{1}
\]
Here \(P_j^{(d_e)}\) is the return probability of a \(j\)-step coordinate walk on \(\mathbb Z^{d_e}\). Zero displacement in the expansion requires both disjoint coordinate sets to return. Every other displacement defines a primitive additive character, whose unit average is the Ramanujan sum in (1). [Primitive-frequency proof and controls](ROUGH_CYCLIC_CUBE_QUOTIENT.md)

The two Gaussian-track controls with steps \((1,\omega,M,M\omega)\), for \(M=m\) or \(4m\) and \(m=\lfloor p^{1/4}/8\rfloor\), therefore have identical joint cosine moments through total degree \(m\), but different minima. This does not establish equality of exact centered-score moments. With \(f(t)=\operatorname{center}(t)^2\),
\[
 \int_0^1 f(t)f(Mt)\,dt
 =\frac1{144}+
 \begin{cases}
   1/(180M^2),&M\text{ odd},\\
   -7/(1440M^2),&M\text{ even}.
 \end{cases}                                               \tag{2}
\]
Indeed \(\widehat f(0)=1/12\) and
\(\widehat f(j)=(-1)^j/(2\pi^2j^2)\) for \(j\ne0\).
The finite \(p\)-grid differs from this integral by \(O(M/p)\), by the Lipschitz bound. The distinction between \(m\) and \(4m\) has order \(m^{-2}\), dominating that error for large \(p\). Since each marginal square is unchanged by the unit permutation \(k\mapsto Mk\), the second moment of the corresponding exact half-score differs too. Thus this control does not defeat a method using all exact centered-score data.

## Count successful directions

A no-wrap label for \(\ell w\), with \(w\) a minimum and \(\ell\ne0\) an integer, suffices after dividing by the integer gcd in a source basis. Bounding only the labels for \(w\) does not bound this recovery procedure.

The corrected event includes every label on a shortest rational line. More generously, grant an exact optimizer on a sampled saturated \(K\)-line. In marked rank \(r\ge2\), its success requires the line to contain some minimum. In unary rank that line is the entire source, so this grant already supplies the missing solver.

The primary proof handles these larger events. Let
\[
 L\subseteq\mathbb Z^D,\quad d=[\mathbb Z^D:L],\quad
 F=sI+W,\quad x(k)=F[ku]_Q/Q.
\]
The representatives are exactly \(L\cap F[-1/2,1/2]^D\).
For a nonzero complex physical polynomial \(p\) of degree at most
\(h\ge1\), sample nonzero labels with weights \(|p(x(k))|^2\).
Coefficients may depend on the entire input after its scale is known.
If
\[
 s\ge4\sqrt D\,\|W\|_{\rm op},\qquad s\ge32dh^2,
\]
the probability of any union of \(N\) real linear subspaces of dimension at most \(b\) is at most
\[
 \varepsilon(N,b)
 =8N(1+2s\sqrt D)^b(16dh^2/s)^D.                            \tag{3}
\]
The same bound holds on unit labels under the primary proof's explicit roughness conditions.

Independent checks of (3): the image parallelotope contains \([-s/4,s/4]^D\) and lies in \([-s,s]^D\). From a point where \(|p|=M\) is maximal, restrict \(p\) to segments into the inner cube. Markov's derivative bound is \(2h^2M\), also for complex coefficients by taking rotated real parts. At segment parameter \(1/(4h^2)\), an entire translated cube has amplitude at least \(M/2\) and side \(s/(8h^2)\). Its \(d\mathbb Z^D\)-points supply the denominator; deleting zero loses at most half. A \(b\)-plane has at most \((1+2s\sqrt D)^b\) integer points in the outer region, by packing. Granting all of them amplitude \(M\) proves the numerator bound.

For unit sampling include \(de_1\) in the rough construction's cap. Its label is a unit. Every first-coordinate grid progression then has unit increment modulo \(Q\). If its length is at least \(L_1\) and all prime divisors of \(Q\) exceed \(Y\), the nonunit fraction is at most
\[
 (\log_2 Q)(1/Y+1/L_1).
\]
Taking \(Y,L_1\ge4\log_2 Q\) retains at least half, without another loss for zero. The finite sieve interval has logarithmic length polynomial in \(\log Y\) at fixed rank. Thus the roughness, scale and prescribed suppression conditions have polynomial written size. This is a permissible oversized encoding, not a statement about every compiler scale.

There are at most \(3^D\) original shortest words. Transport their directions through the known field-linear coefficient map. Equation (3) with \(N=3^D,b=1\) bounds success after gcd normalization; \(b=n\) bounds success after exact optimization on one sampled field line. The scale dependence is respectively \(s^{1-D}\) and \(s^{n-D}\), apart from displayed factors independent of \(s\).

For \(m<r\) adaptive samples, if a previous field span \(H\) misses a minimum \(w\), the next draw can bring \(w\) into the enlarged span only by landing in \(H+Kw\). Conditioning on the entire history makes that span fixed. Summing over the first successful step gives at most \(m\varepsilon(3^D,mn)\). For a bank of \(T\) draws allowing any subsequent choice of at most \(m\), multiply further by \(\sum_{j=1}^m\binom Tj\). This allows history-dependent polynomials and exact optimization in the chosen spans. It does not cover constructing a direction outside those spans.

## Conditioning and call counts

Let \(\mathcal G\) be one of the successful-label sets above, with initial probability at most \(\varepsilon\). For any conditioning event \(\mathcal E\), including an exactly matched coarse score,
\[
 \Pr(\mathcal G\mid\mathcal E)
 \le \varepsilon/\Pr(\mathcal E).                          \tag{4}
\]
Conditional success at least \(1/A\) therefore requires
\(\Pr(\mathcal E)\le A\varepsilon\). Conditioning on an event of substantial probability cannot repair this sampling bound. A rare event may improve conditional success, but preparing it must be charged.

At actual success probability \(p\), ordinary repetitions require order \(1/p\) draws and standard amplitude amplification uses order \(1/\sqrt p\) coherent preparation/reflection calls, even if a correct success predicate is granted. Applying that procedure to exponentially small successful mass does not give a quasipolynomial bound. This concerns the specified procedure, not arbitrary algorithms using the full Gram. [Brassard, Høyer, Mosca and Tapp](https://arxiv.org/abs/quant-ph/0005055) · [Boyer, Brassard, Høyer and Tapp](https://arxiv.org/abs/quant-ph/9605034)

Direct arithmetic preparation of a conditional law need not pay rejection cost. Equation (4) does not exclude it. Such a proposal must supply an actual algorithm computing and sampling the coupled support, including normalization and failed branches. Exact mixed moments do not supply those conditional counts. Conversely, these probability bounds do not refute a deterministic moment-guided extractor or an input-dependent re-encoding.

A subsequent proof grants one specific conditional sampler entirely for free: uniform sampling from the cheap even-half ball, including its unit-label restriction. An explicit odd-coordinate grid gives many eligible labels, while the even/odd symmetry constrains at least half of every marked subspace. Even after exact optimization in fewer than (r) sampled field directions, the success bound decays as (s^{-(r-a)n/2}) for (a<r), with explicit constants and sample-bank factors. Gcd recovery is separately counted. This closes the uniform cheap-ball variant without charging conditional preparation; weighted conditional laws and exact-score slices require separate analysis. [Free conditional sampler and complete proof](CHEAP_HALF_DIRECTION_SAMPLING.md)

## Unit labels and exact divisor descent

The [variable-track construction](VARIABLE_TRACK_UNIT_ENDPOINTS.md) encodes MaxCut in the minimum over unit labels, with complete dyadic scalar orbits and unit steps. It also supplies a cheaper nonunit label, and its number of tracks grows with the graph. These are two separate limitations of that construction. The subsequent two-track proof removes the rank limitation, as checked below. Roughening either construction preserves its cheaper physical words; it does not turn the old constrained optimum into the first minimum.

### Fixed rank with the complete ordinary first shell supplied

The [two-track unit-endpoint theorem](TWO_TRACK_UNIT_ENDPOINT_HARDNESS.md) gives a deterministic polynomial disjunctive truth-table reduction from principal-ideal CVP. It also treats the unit-sector cosine maximum, either as a frequency or at polynomially specified additive precision. Two independent audits checked the written version with SHA-256 \(\texttt{0b1fa09a74151559579fa84762562b0a973bc0e1b15c6e8f52f09a32895047da}\). The menu proof establishes an OR reduction; the separate single-instance square-score proof is audited below.

The protected factor is \(L/K\simeq\mathbb Z/m\), where \(m=2^n+1\), and membership in \(K\) means that the tag is divisible by \(2-\zeta\). Unit labels therefore have a nonzero tag. Below \(B<2M^2\), that tag must be a signed monomial, and the least permitted source grade is
\[
                 b_*=M^2+\operatorname{dist}(T,aR)^2.
\]
The polynomial schedule is fixed before any oracle answers. First fix the field endomorphism \(X\), bound every full ordinary Krylov index \([K:\mathbb Z[X]mw]\) by \(Y\), and set \(H=3D(1+\lceil\log_2Y\rceil)\). Only then enlarge the progression to avoid primes at most \(H\), as well as the written exceptional determinants. Each remaining prime dividing a fixed witness's index spoils at most \(D\) of the \(H\) trials. Thus more than two-thirds retain that witness as a unit label. This is per-witness coverage; simultaneous retention is unnecessary. Every NO source is NO on every branch.

The quotient extension has coprime cyclic orders \(m,Q_0\). At primes dividing \(m\), the protected basis gives the coefficients of \(m/(2-\zeta)\) in both tracks, all units. At primes dividing \(Q_0\), the transposed Krylov determinants exclude a zero coordinate in a generator. The explicit combined generator and all normal forms have polynomial bit size. The numerical trial count \(H\), the factorial used in the progression, and all rejected queries are charged.

The constants also suffice for the claimed readout. At the winning grade the scaled square-score distortion is less than \(0.021\). Whenever the scaled cosine cost can pass the cap, its discrepancy from the square score is less than \(3\pi^2/10000<0.003\). Additive evaluation error below \(1/8\) therefore preserves the half-integer decision cutoff on every branch, including rejected ones.

The ordinary first shell can be supplied explicitly on the hard source family. In Liu–Feng–Pan's generator, \(P\ge9W+1\), the \(W\) coefficients of \(h\) are distinct unit monomials, and
\[
 q_0(a)=4(P^2+W),\qquad
 q_0(ax)\ge8(P-W)^2>q_0(a)
\]
for every nonzero, non-axis integer multiplier \(x\). Thus the tag-zero first shell is exactly the root orbit of \((a,0)\). The chosen \(M\) separates every nonzero tag from it; the compiler's integer-grade gap and scalar equivariance preserve precisely these \(2n\) ties. Their centered labels are all nonunits. [Source generator and bounds](https://arxiv.org/html/2608.23828v2#S3.SS2)

Unit-sector optimization therefore remains NP-hard under this reduction when the complete unrestricted first shell is supplied. The proof does not cover the universal rough construction's stronger promise that every affordable nonzero word has a unit label. Its hard queries violate that promise through the displayed cheaper shell.

### One deterministic square-score query

The [single-instance construction](SINGLE_INSTANCE_UNIT_ENDPOINT_CVP.md), independently checked at SHA-256 \(\texttt{8bcba06e9d37634a158f2e566f5ed3cb822b041f76ffac99b108f9e1ec1f814c}\), strengthens square-score decision to NP-completeness under a deterministic polynomial many-one reduction. It retains two tracks, unit coordinate steps and a supplied complete ordinary first shell. No finite experiment was repeated in this audit.

The source generator has \(g=2P\zeta(1+f)\) with \(\|f\|_{\rm op}\le1/9\). A truncated binomial series, with denominator \(4^lP^l\), approximates \((1+f)^{-1/2}\). The discriminant scan and factor-free coprime partition produce an integral \(V\), at a polynomial-bit scale \(S\), approximating \(S(1+f)^{-1/2}\). At each rational prime dividing \(N(V)\), exactly one prime ideal divides \(V\), with residue degree one and no ramification. Hence \(R/V^3R\) is additively cyclic even when \(N(V)\) has repeated factors.

Put \(\theta=T/g\), \(e=j-\tfrac12-\theta\ne0\), and
\[
 B_0=(V^2-1)/2+(V-1)\theta+j,\qquad
 S_0=\begin{pmatrix}V^2&B_0\\0&V\end{pmatrix},\qquad
 P_0=\begin{pmatrix}1&0\\1&1\end{pmatrix}.
\]
The denominator congruence makes \(B_0\) integral and prime to \(V\). The map
\[
             (x,y)\longmapsto B_0y-Vx\pmod{V^3R}
\]
is surjective with kernel \(S_0R^2\). The lattice \(P_0S_0^{-1}R^2\) therefore has the stated cyclic quotient. Both tracks of the generator have numerator prime to \(V\); the scalar recurrence then makes every coordinate step a unit. Most importantly, a label is a unit exactly when \(y\) is a unit modulo \(VR\).

Its exact physical cost is
\[
 2\left\|(x-(\theta+e/V)y)/V^2\right\|^2+\tfrac12\|y/V\|^2.          \tag{5a}
\]
With \(H=q_0(T)\), \(\eta=1/[2^{14}(H+1)]\) and \(A=2PS^2\), the estimates \(0.94S<|\sigma V|<1.07S\) and multiplier error below \(6\eta\) pass directly. The offset error is below \(\eta\). For a root tag, the scaled payload minimum differs in squared length from the source CVP minimum by less than \(1/8\). It also retains every returned minimizer's source grade: writing \(d\) for the source distance and \(z=\sqrt{d^2+1}+d\), the required strict inequality follows from
\[
               6\eta z^2+2\eta z<28/16384<1.
\]
A nonroot tag adds more than \(0.30/S^2\) above the root-tag baseline, exceeding the entire winning payload. The rational cutoff with \(\Delta+1\) thus separates the source's \(\Delta\) and \(\Delta+4\) cases in one query. The tag-zero shell is exactly the \(2n\) rotations of \(P_0S_0^{-1}(1,0)\); the inequality \((1.07/0.94)^4<2\) excludes every other tag-zero word, and all nonzero tags are more expensive.

This single-instance audit concerns the exact square score. A direct transfer of the menu proof's cosine estimate would be insufficient here: the tag energy is of order \(S^{-2}\), while both its quartic cosine correction and the payload scale involve \(S^{-4}\). The many-one cosine claim would require a separate estimate retaining the known tag baseline. The ordinary first minimum and the all-affordable-unit promise remain outside the hardness conclusion.

### Dividing a label changes the lattice

There is an exact way to use nonunit labels, but it does not yet select a minimum-bearing child. Fix an integer vector \(u\) of additive order \(Q\) modulo \(Q\), put
\[
 V_q=\mathbb Z^D+\mathbb Z u/q,\qquad
 E_q(a)=\sum_{i=1}^D\operatorname{dist}(a u_i/q,\mathbb Z)^2
 \quad(q\mid Q),
\]
and let \(U(q)\) be the minimum of \(E_q\) on unit labels for \(q>1\). If \(d=\gcd(a,Q)\), \(q=Q/d\) and \(a=d\ell\), then
\[
                       E_Q(a)=E_q(\ell),\qquad \gcd(\ell,q)=1.       \tag{5}
\]
This changes the denominator as well as the label. It does not divide a physical word by \(d\). Including the nonzero words in the zero coset gives
\[
 \mu(V_Q)=\min\!\left(1,\min_{\substack{q\mid Q\\q>1}}U(q)\right)
 =\min\!\left(U(Q),\min_{p\mid Q,\ p\ {\rm prime}}\mu(V_{Q/p})\right),
 \quad Q>1.                                                       \tag{6}
\]
Here \(\mu(V_1)=1\). The second formula needs only the distinct prime divisors at one step: a nonunit label is divisible by at least one of them. Each child is a sublattice of the parent. On the actual odd dyadic quotients, the reduced scalar retains order \(2n\), since its \(n\)-th power is \(-1\) at every odd prime.

Verified quantum factorization prices the list of children, of size at most \(\log_2 Q\). It does not price their minima or \(U(Q)\). Recursing through all children can visit the whole divisor set; for a product of \(s\) distinct primes this has \(2^s\) elements. No quasipolynomial bound for a pruned, minimum-retaining frontier follows from (6).

Following the gcd of a cheap incumbent is not valid even in rank one over \(\mathbb Z[i]\). Take
\[
 \pi=(2+i)(3+2i)=4+7i,\qquad
 V_{65}=\pi^{-1}\mathbb Z[i]
       =\mathbb Z^2+\mathbb Z(4,-7)/65 .
\]
The scalar residue is \(\xi=18\bmod65\). The four shortest words have squared length \(1/65\) and unit labels \(\pm1,\pm18\). The incumbent
\[
 (2+i)/\pi=1/(3+2i)
\]
has label \(20\), gcd \(5\), and squared length \(1/13<1\). Its child \(V_{13}=(3+2i)^{-1}\mathbb Z[i]\) has minimum \(1/13\) and contains none of the original shortest words. All identities follow from multiplication and the Gaussian coefficient norm; no experiment was run. Gaussian lattice reduction solves this control, so it is only a counterexample to the child-selection rule.

The same failure holds in every dyadic degree \(n\ge4\), still at ring rank one and with a cyclic quotient. Put
\[
 m=2^n+1,\quad s=2+2m,\quad f=2+\zeta,\quad F=s+\zeta,
 \qquad V=F^{-1}R,\quad Q=s^n+1.
\]
Evaluation \(\zeta\mapsto-s\) identifies \(R/FR\) with \(\mathbb Z/Q\). The coefficients of \(1/F\) are signed powers of \(s\), divided by \(Q\), and are therefore unit steps. Every nonroot integral numerator has coefficient energy at least two. The singular-value bounds for multiplication by \(F\) show that the parent's entire first shell is \(\zeta^j/F\), \(0\le j<2n\).

The primitive numerator \(f\) has label \(2-s=-2m\), whose gcd with \(Q\) is exactly \(m\). Since \(N(f)=m\), one has \(m\in fR\), and \(F=f+2m\) gives \((F,m)=(f)\). The chosen child is consequently \(fF^{-1}R\). For every nonzero \(x\in R\),
\[
 q_0(fx)=q_0(x)+2q_0((1+\zeta)x)\ge q_0(x)+4.
\]
Here \((1+\zeta)R\) is the even coefficient-sum sublattice, whose nonzero minimum is two. Thus \(fR\) has exactly the root multiples of \(f\) at energy five and every other nonzero word has energy at least six. Since \(s\ge36\) and
\[
                    \frac5{(s-1)^2}<\frac6{(s+1)^2},
\]
the child's entire first shell is \(f\zeta^j/F\). It excludes every parent minimum. Even the complete child shell and its full-dimensional scalar span do not certify retention. The modulus has \(O(n^2)\) bits; this is an exact family, not a numerical experiment or an SVP hardness result.

The [rough quotient construction](ROUGH_CYCLIC_CUBE_QUOTIENT.md) gives a more direct limitation for the unrestricted target: on an arbitrary source it makes every nonzero word through the transported incumbent cap have a unit label. Every proper-divisor child then has no nonzero word through that cap. Thus divisor descent leaves the entire required search in \(U(Q)\). It can exploit a separately verified certificate on a particular input, but it supplies no general minimum selector.

## Prime modulus without a source promise

The [prime first-minimum construction](PRIME_CANONICAL_FIRST_MINIMUM.md) replaces the general cyclic order by one prime and increases source ring rank \(r\) to \(2r\). This is an all-input reduction, including nonfree coefficient modules. Two independent reads passed its core version with SHA-256 \(\texttt{82b5327efa1621e280a7c1c45510aa2e0b0d2c8a40e9643873345a36d6d8859b}\); the subsequent starting-scale clarification was also checked. No experiment or quantum execution was repeated.

The [earlier split-syndrome reduction](../../SINGLE_SPLIT_SYNDROME_REDUCTION.md) already gives one prime, \(2r\) tracks and nonzero common-ratio steps, but its target is the index-\(p\) sublattice \(\{x\in\mathbb Z^{2D}:u^{\mathsf T}x=0\bmod p\}\). The new target is the cube overlattice \(\mathbb Z^{2D}+\mathbb Z u/p\), which is the dual of that form. An exact shortest-shell decoder does not transfer merely by taking duals. Conversely, the earlier same-rank construction already gives the overlattice and the geometric scores with a general cyclic order. The added combination here is prime order, canonical overlattice metric and a guaranteed winning nonzero frequency. This comparison does not assert priority over all ordinary lattice normal forms.

There is also a direct published ordinary predecessor: Martin's Definition 1.3 and Algorithm 3 reduce ordinary Euclidean SVP to minimizing the nonzero centered multiples of one rational vector. Theorems 4.7–4.8 give deterministic polynomial bit cost, preserving dimension and approximation factor, including the exact case. Its denominator in equation (4.4) is \(|\det M'|\), without a primality guarantee or the prescribed scalar progressions here. Thus even the specific centered-overcube objective predates this marked prime construction. [Martin, ANTS XIV (2020)](https://doi.org/10.2140/obs.2020.4.335) · [Full proof, §4](https://arxiv.org/pdf/2003.12173#page=8)

Write \(D=rn\), \(C\subset R^r\), \(d=[R^r:C]\), and let \(B\) be an integer incumbent. Here \(d\) is covolume, not Gram determinant. The prime kernel can be deterministic once \(p\equiv1\pmod{2n}\) and a root \(\omega\) are given. Let \(b\) be the largest odd integer with \(b^D<p\), and set
\[
 \chi(w)=\sum_{j=0}^{r-1}b^jw_j(\omega)\pmod p,\qquad K=\ker\chi.
\]
For \(\|w\|\le(b-1)/2\), balanced radix makes \(Z=\sum b^jw_j(\zeta)\ne0\) whenever \(w\ne0\). Its coefficient norm is at most \((b^r-1)/2\), so \(|NZ|<p\). Thus \(Z(\omega)\ne0\). Since \(p>d\), the map is surjective and \([C:K]=p\). The asserted bound \(\lambda_1(K)>p^{1/D}/8\) follows for the very large scale used in the construction. It holds for every eligible root; no SVP acceptance test or random-hyperplane coverage promise is needed.

### The generator height is removed by centering

Let \(M=\operatorname{Hom}_R(K,R)\), the conjugate of the ordinary coefficient dual. Transference and ordinary LLL supply a basis of length at most \(Hp^{-1/D}\), where the primary uses \(H=16D2^D\). Choose one basis row outside \(C^\vee\) and extend to \(r\) field-independent rows; adding the first row to any selected row in \(C^\vee\) keeps independence and makes all \(r\) rows nonintegral on \(C\). Call them \(v_i\), and put \(U=\sum Rv_i\). Their lengths are at most \(2Hp^{-1/D}\), and Hadamard gives
\[
              [M:U]\le (2H)^D d.                            \tag{7}
\]
The factor is independent of the growing prime.

The primary's factor-free patch is valid. Enumerate the at most \(D^r\) tuples of ordinary basis rows; some tuple generates at each prime by local freeness and Nakayama's lemma. The annihilator of \(M/(U+R\tau)\), powered beyond the valuations of \([M:U]R\), separates its full good and bad primary parts. Integral ideal CRT then constructs \(r\) rows \(y_i\) with \(U+\sum Ry_i=M\). All ideals and normal forms have polynomial bit size at fixed \(r\). No factorization is needed.

Center each \(y_i+U\) near \(e_i/t\), using the \(rn\) rotations of \(v_i\) as an ordinary basis of \(U\). The error is at most \(DHp^{-1/D}\), independently of the size of the initial CRT representative. If the centered row belongs to \(C^\vee\), adding \(v_1\) changes its coset modulo \(U\) by zero and makes it nonintegral. The final error is at most \((D+1)Hp^{-1/D}\). Stacking these \(r\) approximating rows and the \(r\) auxiliary rows gives exactly \(2r\) rows generating \(M\). This centering improves the earlier sketch's \(3r\)-row implementation and its unnecessary generator-length loss.

For \(A\) so constructed and \(\iota(x)=(x,0)\), the coefficient Frobenius bound is
\[
 \|tA-\iota\|_{\rm op}
 \le\sqrt{2D}(D+1)H\,t p^{-1/D}.
\]
The primary takes \(p\in[T^{2r(r+1)n},2T^{2r(r+1)n}]\) and \(t=T^{2r+1}\). The approximation margin has a factor \(T^{-1}\), while the minor-exclusion margin \(t^{r+1}/p^{1/n}\) has a factor \(T^{r+1}\). Its displayed large, polynomial-bit \(T\) therefore satisfies both inequalities. Equivalently, the exponent of \(t\) lies strictly between \(1/((r+1)n)\) and \(1/(rn)\). All construction steps after prime and root acquisition are deterministic classical polynomial bit work.

### Minor exclusion, units and readout

Put \(\mathcal V=AC+R^{2r}\) and \(W=\operatorname{im}_F A\). The rows generate \(K^\vee\), so biduality gives
\[
 Ay\in R^{2r}\ \Longleftrightarrow\ y\in K,\qquad
 \mathcal V\cap W=AC,\qquad
 \mathcal V/R^{2r}\simeq C/K\simeq\mathbb F_p.                \tag{8}
\]
For \(z=Ac+v\), \(v\in R^{2r}\), every augmented minor of \([A\mid z]\) belongs to \((\det_R K)^{-1}\), whose ideal norm is \((pd)^{-1}\). A nonzero minor consequently has coefficient norm at least \((pd)^{-1/n}\). At \(\|z\|\le2\sqrt B/t\), the coefficient product bound gives the primary's upper bound
\[
 (r+1)!\,n^{r/2}2^{r+1}\sqrt B/t^{r+1}<(pd)^{-1/n}.
\]
Every minor vanishes, and (8) recovers an actual source word. This prices every off-plane competitor under the cap, rather than just proposed source vectors.

Take \(x_0\in C\) with \(\chi(x_0)=1\). For every row \(a\) of \(A\), nonintegrality on \(C\) makes \(p\,a(x_0)\bmod pR\) a nonzero element supported at the one site \(P=(p,\zeta-\omega)\). It is a nonzero multiple of
\[
              n^{-1}\sum_{i=0}^{n-1}\omega^{-i}\zeta^i.
\]
Every actual coordinate step is therefore nonzero, with the common progression ratio \(\omega^{-1}\). The quotient has prime order, and every nonzero frequency is a unit.

The near-isometry error \(1/[100(B+1)]\) separates all source integer grades through the incumbent. A winning endpoint word lies below \(1/2\) in length and is its own centered representative. Solving \(Ax=z\) recovers a source minimum; rounding \(t^2\mu(\mathcal V)\) recovers its value. Source ties may split, but every returned endpoint minimum has the correct source grade.

The forward cosine claim also has adequate slack. At a maximizing nonzero cosine frequency, \(S\le3B/t^2\), hence it is inside the same minor guard. The scaled Taylor loss is below \(1/100\). Combined with the near-isometry error, the integer grade survives. Additive eigenvalue accuracy \(1/(32Dt^2)\) contributes less than \(1/(32\pi^2)\) to the scaled value. This audits the explicitly scaled outputs; it is not a converse for arbitrary cosine-score inputs.

The finite-window issue identified during audit is resolved by the primary's explicit enlargement schedule: test \(\lceil\log_2(2X)\rceil^2\) uniformly drawn eligible candidates, then double \(T\) and recompute the window if none passes primality. Uniform Siegel–Walfisz beyond a fixed threshold gives failure probability \(\exp(-\Omega(\log X))\) per sufficiently late stage. Only finitely many initial stages precede that threshold; bit length grows additively with the stage number. Thus the actual algorithm has polynomial expected bit cost without needing a numerical value for the analytic threshold. Its output scale is random; it is not guaranteed to use the first displayed window. The effective powerful-modulus estimate is an alternative. Prime sampling and root extraction are the only random steps. [Prime supply](RANDOM_MARKED_SUPERIDEAL.md#prime-supply-and-bit-cost)

### A filtration boundary still contains the original problem

The whole source plane can be made a canonical filtration boundary without knowing its minimum. Let \(T_C\) be the largest norm in a written ordinary basis of \(C\), and \(H_0=\operatorname{covol}(AK)\). The integral lattice \(AK\subset R^{2r}\) has \(H_0\ge1\), while the near-isometry gives \(H_0\le(2/t)^Dpd\).

For an \(R\)-stable rank-\(k\) sublattice of the orthogonal quotient, its full lift \(N\subset R^{2r}\) is integral. Orthogonal covolumes multiply, so
\[
 1\le\operatorname{covol}(N)
       =H_0\,\operatorname{covol}(N/AK).
\]
Canonical terms are \(R\)-stable by invariance under the orthogonal mark. Hence
\[
 \operatorname{nd}_{\min}(\mathcal V/AC)
 \ge H_0^{-1/n}
 \ge\frac{t^r}{2^r(pd)^{1/n}},\qquad
 \operatorname{nd}_{\max}(AC)\le 2T_C/t.                    \tag{9}
\]
The last inequality follows by projecting the bounded written basis onto each quotient and selecting independent projected vectors. Therefore
\[
              t^{r+1}>2^{r+1}T_C(pd)^{1/n}
\]
separates the entire source from the quotient. It is compatible with the same scale window. The cutoff bound alone need not imply it when \(T_C\gg\sqrt B\). A second reader independently checked these quotient and source slope estimates.

Recovering this boundary gives exactly \(AC\), whose plane is already explicitly written. Inside it, optimization remains the original full-field, rank-\(r\) problem with the intended grade-preserving metric perturbation. It supplies neither a lower-field child nor a minimum-bearing label.

Primality removes divisor branches, but iterating over \(p\) frequencies can still be exponential in the written input. Recompiling the separate unit-sector hardness instance also retains its cheaper unrestricted vectors, now with unit labels modulo the new prime. Thus the prime construction does not promote that constrained optimum into a first minimum, and no general optimization lower bound follows from this audit.

## Deterministic binary radix and the remaining joint cost

Two independent reads passed [Unrestricted binary radix endpoint](UNRESTRICTED_BINARY_RADIX_ENDPOINT.md), core SHA-256 \(\texttt{a7f4f8297ab6f389a877f7cd725c9031148f7b5717ee642036f28eac74f9563e}\). The output has \(2r\) tracks, \(b=2^s\), \(Q=b^D+1\), \(D=rn\), and a dyadic \(s\) of polynomial numerical size in the written input. Construction and decoding are deterministic polynomial bit operations, without prime sampling or factorization. No finite experiment was repeated.

The factor-free membership matrix satisfies \(x\in C\) exactly when \(x\in R^r\) and \(mx\in R^r\), with coefficients in \(d^{-1}\mathbb Z\). In interleaved order \(S^D=-I\), \(S^r\) is the original mark, and \(F=bI-S\) is \(R\)-linear. The explicit identities
\[
 \chi(x)=\sum_{j=0}^{D-1}b^jx_j\bmod Q,\qquad
 QF^{-1}e_0=(b^{D-1},\ldots,1)
\]
give the cyclic quotient and its generator, without assuming \(\gcd(d,Q)=1\). Put \(H=gI+\operatorname{round}(mF)+\operatorname{diag}(k_i)\) and \(T=H-mF\). On the graph lattice
\[
 \mathcal V=\{(y,z):y\in F^{-1}R^r,\ z-Hy\in R^r\},
 \qquad x=Fy,
\]
the decisive inclusion is
\[
                  z-Ty\in R^r+mx\subset d^{-1}R^r.          \tag{10}
\]
The entire candidate ball makes this residual have norm strictly less than \(1/d\). It is zero, forcing \(x\in C\). Conversely every source word has the exact lift \(Ax=(F^{-1}x,TF^{-1}x)\). No division by \(d\) modulo \(Q\), cancellation of a shared factor, or guessed zero carry occurs.

The unit-step search is also finitely priced. For every prime \(p\mid Q\), \(2^{sD}=-1\bmod p\) and dyadic \(s\) imply \(2s\mid\operatorname{ord}_p(2)\). Distinct divisors in increasing order satisfy \(p_j\ge2sj+1\). Their reciprocal sum is below \(1/4\); each excludes one residue of a diagonal correction \(k_i\). Fewer than all \(N=4(sD+1)\) choices fail. Gcd tests find a correction without factoring \(Q\), and the common ratio propagates the unit condition to all coordinates.

The stated operator bound \(\|tA-\iota\|\le1/[100(B+1)]\), with \(t=b/g\) and \(\iota(x)=(0,x)\), separates source integer grades. The cosine estimate keeps every maximizing nonzero frequency inside (10) and preserves its source grade. Every optimizer decodes correctly; source ties may split, and winning labels may be nonunits even though all steps are units.

The subsequent [graph recovery](BINARY_RADIX_GRAPH_RECOVERY.md) also passes a read-only check. From only the public steps, \(r\) responses and their marked rotations suffice: each response is within \(2g/(b-1)<1/(2H_0^2)\) of its true rational membership entry, whose denominator is at most \(H_0=\lfloor b^{1/4}\rfloor\). Distinct rationals in that denominator range differ by at least \(1/H_0^2\), giving unique reconstruction. The recovered graph has exactly \(C'=C\) as its source domain and its actual induced Gram. The public \(d'e_i\) incumbent and \((d')^2(1+K)^2B_{\rm phys}<1\) certify the full ball on every compiled output. Here \(d'\) is the recovered denominator, not the index \([\mathbb Z^D:C']\); they must not be interchanged in the state count below. This recovers the original optimization problem without a hidden-chart assumption, not its minimum. No graph-recovery experiment was repeated.

### Small Frobenius fields are not whole-torus sums

Put \(a=sD\). The order of \(2\bmod Q\) is exactly \(2a\): it divides \(2a\), while every proper divisor is at most \(a\), where \(0<2^j-1<Q\). All \(Q\)-th roots therefore lie in \(\mathbb F_{2^{2a}}\), whose elements have polynomial written length. This removes the potentially huge field-degree cost present for general moduli in the earlier symbolic route. Direct Frobenius-orbit summation still has at least \((Q-1)/(2a)\) nonzero orbits. [Earlier field-degree and aggregation costs](../original-target-2026-12-05/continuation/PERIODIC_SYMBOLIC_ROUTE.md#the-homogeneous-transfer-and-its-precision)

The norm-one torus for \(\mathbb F_{2^{2a}}/\mathbb F_{2^a}\) has \(Q\) points. Absolute field trace sums \(2a\) conjugates; relative trace pairs \(z\) with \(z^{-1}\). Neither is the sum over those \(Q\) torus points. An unramified \(2\)-adic lift preserves this distinction: its Frobenius automorphism takes Teichmüller roots to their squares, but is not ordinary squaring on all ring elements. At a specified polynomial precision, one orbit trace is affordable. A shortcut for the entire torus would still have to price its actual energy coefficient, normalization or comparison. The orbit count is an obstruction to direct summation, not to every implicit aggregate.

### The previous scalar carry certificate does not become affordable

Every nonzero common scalar clearer \(P\in R\) with \(P(\xi)=0\bmod Q\) belongs to the evaluation ideal of norm \(Q\). Thus
\[
 M(P)=\max_\sigma|\sigma P|^2\ge |NP|^{2/n}
          \ge Q^{2/n}>b^{2r}.
\]
The endpoint minimum satisfies \(\mu(\mathcal V)\ge(1-\varepsilon)^2(g/b)^2\mu(C)\). The actual-ball stopping test \(M(P)\cdot\mathrm{incumbent}\le h+1\) can therefore succeed only if
\[
 h+1\ge(1-\varepsilon)^2b^{2r-2}g^2\mu(C).                  \tag{11}
\]
This tests that particular certificate with every scalar clearer allowed. The explicit binomial clearer is well-conditioned, but its complementary index on all \(2r\) tracks is \(Q^{2r-1}\). Clearing the first block alone gives \(x=Fy\); the second block then enforces exactly the original membership equations. Matrix clearers and other joint methods are not excluded. [Carry stopping test](PATH_RADIX_COMPLEMENT.md#testing-the-actual-carry-ball)

For a source word through \(B\), \(|x_i|\le\sqrt B<(b-1)/2\), so the centered label is literally \(k=\sum b^ix_i\), of absolute value below \(Q/2\). Its balanced radix digits recover the source coefficients. Recovering complete carries for a proposed label is consequently cheap; choosing digits with minimum allowed joint cost remains the search.

### An exact baseline with its numerical state cost exposed

There is a cap-independent source optimizer in \(O(Dd)\) arithmetic operations after polynomial-bit setup, where \(d=[\mathbb Z^D:C]\). This extends the existing cyclic squared-distance transform to the full Smith group \(G=\mathbb Z^D/C\); it is not a bound polynomial in \(\log d\).

Let \(\alpha_j=e_j+C\). Store the minimum coefficient energy of a nonzero prefix for each residue \(g\in G\), initially infinity everywhere. On each coset of \(\langle\alpha_j\rangle\), of order \(\ell\), extending by an arbitrary integer coefficient is circular squared-distance min-plus convolution. For target \(t\in[0,\ell-1]\), three copies with indices \(s=-\ell,\ldots,2\ell-1\) suffice:
\[
                \min_s\bigl(f(s\bmod\ell)+(t-s)^2\bigr).
\]
Subtracting \(t^2\) leaves lines with ordered slopes \(-2s\). Their lower envelope and all queries take \(O(\ell)\) exact arithmetic operations, including backpointers.

The all-zero prefix is handled separately: its first nonzero coefficient seeds the subgroup \(\langle\alpha_j\rangle\). At residue \(t\ne0\), the cost is the squared centered representative of \(t\bmod\ell\); at residue zero it is \(\ell^2\), using coefficient \(\pm\ell\). This also handles \(\ell=1\). At the end the nonzero table at residue zero is \(\mu(C)\), with an actual minimizer recovered by backtracking. Finite costs are at most \(Dd^2\), so operand sizes are polynomial in the input bits. Smith mixed-radix enumeration prices the translation cycles in \(O(d)\) operations per coordinate. One can use \(O(d)\) score memory and \(O(Dd)\) stored predecessors. A second reader checked the nonzero activation and circular transform. [Existing cyclic transform](../original-target-2026-12-05/continuation/PERIODIC_SYMBOLIC_ROUTE.md#an-exact-optimizer-when-the-numerical-prime-is-affordable)

This is an exact original-source solver, but \(d\) can be exponentially large in its written length. It need not choose the endpoint's preferred member of a split source tie. For exact endpoint optimization, enumerating the source coefficient ball through numerical \(B\), checking membership and comparing actual \(\|Ax\|^2\) costs \(D^{O(B)}\operatorname{poly}(\mathrm{bits})\), including rejects and ties. Neither bound supplies the unrestricted quasipolynomial selector.

## Outcome

The priced positive operations are the mixed centered-score moment, the universal prime and deterministic binary-radix constructions, and the exact numerical-index dynamic program audited above. The verified obstructions cover polynomially weighted global sampling, uniform cheap-half conditional sampling and the stated scalar carry certificate, with their scopes separated. Exact divisor descent has no proved minimum-retaining selection or total search bound; a prime endpoint leaves no proper divisor branch at all. The binary radix removes a characteristic-two field-degree obstacle without pricing the required joint aggregate. None of these results supplies or excludes a general quasipolynomial optimizer. Published manuscripts were not edited.

