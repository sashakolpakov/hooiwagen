# Uniform cheap-half sampling still misses shortest directions

Alexander Kolpakov

The same-rank cyclic reduction writes exact SVP as minimizing
\(S(k)=S_0(k)+S_0(\xi k)\). This note grants an exact uniform sampler on the cheap half-score ball at no cost, including on unit labels. At permitted large scales, its probability of producing a shortest direction remains small after integer-gcd normalization. In higher marked rank the conclusion also grants exact optimization in the span of fewer than the source rank many sampled directions.

This addresses a specific conditional sampler, not all uses of the paired scores. No restriction is placed on the original lattice. The construction may deliberately use a large scale with polynomially many bits. The unrestricted selector remains open. [Cyclic reduction](SAME_RANK_CYCLIC_CUBE.md) · [Coupled scores](CYCLIC_CAYLEY_SPECTRAL_GAP.md)

## Input and the granted sampler

Let \(R=\mathbb Z[\zeta_{2n}]\), with \(n\ge2\) dyadic, and let
\(L\subseteq R^r\) be the integral coefficient model of the source.
Put \(D=rn\), \(d=[\mathbb Z^D:L]\), and
\[
 \mu_L=\min_{0\ne x\in L}\|x\|^2,\qquad B\ge\mu_L
\]
for a positive integer incumbent cap. In particular \(\mu_L\ge1\).
The cyclic construction gives an \(R\)-linear map \(F=sI+W\) and
\[
 F^{-1}L=\mathbb Z^D+\mathbb Zu/Q,\qquad
 z(k)=[ku]_Q/Q,\qquad x(k)=Fz(k).
\]
Here \(Q\) is odd, centered coordinates lie in \((-1/2,1/2)\), and every nonzero label gives a nonzero source word. Choose the allowed scale so that
\[
 \rho=\|W\|_{\rm op}/s\le\frac1{100(B+1)}<1/4,\qquad
 s(1-\rho)>4\sqrt B.
\]
Write \(P_e\) for the orthogonal projection onto the even coefficient positions in every track, and put
\[
 m=\min_{k\ne0}\|z(k)\|^2,\qquad
 \mathcal A=\{k\ne0:\|P_ez(k)\|^2\le m/2\}.
\]
The elementary bounds are
\[
 \frac{1}{s^2(1+\rho)^2}
 \le\frac{\mu_L}{s^2(1+\rho)^2}
 \le m\le\frac{B}{s^2(1-\rho)^2}<1/16.                    \tag{1}
\]
The stronger bound on \(\rho\) retains the cyclic reduction's integer-grade separation: an \(S\)-minimizer decodes to a word of squared cost at most \(\mu_L((1+\rho)/(1-\rho))^2<\mu_L+1\), hence exactly \(\mu_L\le B\). At least one of this label and its rotation by \(\xi\) lies in \(\mathcal A\). Thus the event contains a genuine minimum-bearing label. The probability estimates below need only the weaker \(\rho\le1/4\).

Grant the actual value \(m\), an exact uniform draw from \(\mathcal A\), and all required preparation for free. Alternatively use
\(\mathcal A^\times=\mathcal A\cap(\mathbb Z/Q)^\times\)
and the rough construction below. That event also contains a winner. There is no rejection or normalization charge hidden in the conclusion.

## An explicit large grid inside the event

Fix a computable rational upper bound
\(U\ge\max(1,\|W\|_{\rm op})\), and set
\[
 R_0=\frac{s}{8\sqrt D\,U},\qquad a_0=R_0/d\ge2.
\]
Consider the source grid with all even coordinates zero and every odd coordinate in \(d\mathbb Z\cap[-R_0,R_0]\). It is contained in \(L\), since \(d\mathbb Z^D\subseteq L\). Every grid word \(x\) has
\[
 \|x\|\le s/(8U),\qquad
 \|F^{-1}x\|\le1/6.
\]
Consequently it is its actual centered representative. Since \(P_ex=0\),
\[
 \begin{split}
 \|P_eF^{-1}x\|
 &=\|P_e(F^{-1}-s^{-1}I)x\|\\
 &\le \frac{\|W\|_{\rm op}\|x\|}{s^2(1-\rho)}
 \le\frac1{6s}
 <\sqrt{m/2},                                             \tag{2}
 \end{split}
\]
using (1). Distinct grid words have distinct labels. Their number is
\((2\lfloor a_0\rfloor+1)^{D/2}\ge a_0^{D/2}\).
Removing zero loses at most half, so
\[
                 |\mathcal A|
 \ge \frac12\left(\frac{s}{8d\sqrt D\,U}\right)^{D/2}.      \tag{3}
\]

For the unit version, use the rough pencil with its source cap enlarged to \(\max(B,d^2)\). Every \(de_j\) then generates the cyclic quotient. In each first odd-coordinate grid progression, the label increment is therefore a unit modulo \(Q\). If the progression has \(L_1\) sites and all prime divisors of \(Q\) exceed \(Y\), the proportion of nonunit labels is at most
\[
 \sum_{p\mid Q}(1/p+1/L_1)
 \le(\log_2Q)(1/Y+1/L_1).
\]
Choose \(Y,L_1\ge4\log_2Q\). At least half of every such progression survives; zero is already excluded. Hence (3) also holds for \(\mathcal A^\times\). [All-word unit guarantee and finite sieve interval](ROUGH_CYCLIC_CUBE_QUOTIENT.md)

These choices are noncircular. First construct the fixed pencil \(W\), its progression and the enlarged-cap cutoff. Then choose a dyadic \(Y\) exceeding those data and \(8d\sqrt D\,U\), and begin the scale interval at \(s\ge Y^2\). The explicit finite sieve interval gives a computable upper bound on \(\log_2Q\), polynomial in \(\log Y\) and the fixed written data at fixed rank. Increase the binary exponent of \(Y\) until that explicit bound is at most \(Y/4\). Now \(L_1\ge a_0\ge Y\), so the unit conditions hold throughout the interval. Any prescribed further scale lower bound can be included before choosing \(Y\). Bit lengths and expected roughness trials retain the earlier polynomial bound; no search through the numerical value of \(s\) is used.

## Every marked subspace has half of its directions constrained

Let \(H\subset K^r\) be a \(K\)-linear subspace of real dimension \(b\).
Set \(H'=F^{-1}H\). Both are invariant under the standard orthogonal negacyclic mark \(J\), since \(F\) is \(R\)-linear. On \(H'\) define the self-adjoint compression
\[
                     C=P_{H'}P_e|_{H'}.
\]
The mark exchanges the even and odd coordinate spaces and commutes with \(P_{H'}\). Thus
\[
                       J^{-1}CJ=I_{H'}-C.                \tag{4}
\]
Its eigenvalues pair as \(\lambda,1-\lambda\). At least \(b/2\) are at least \(1/2\). Equivalently, at least \(b/2\) singular values of \(P_e|_{H'}\) are at least \(1/\sqrt2\). Since
\(\sigma_{\min}(F^{-1}|_H)\ge1/[s(1+\rho)]\),
singular-value min--max yields
\[
 \sigma_{b/2}(P_eF^{-1}|_H)
       \ge\frac1{\sqrt2\,s(1+\rho)}.                       \tag{5}
\]
The index denotes singular values in decreasing order.

For a cheap representative \(x\in H\), equations (1) and (5) constrain its orthogonal projection onto a \(b/2\)-dimensional right singular subspace to norm at most
\[
 \sqrt B\,\frac{1+\rho}{1-\rho}\le2\sqrt B.
\]
Its other \(b/2\) coordinates have norm at most
\(\|x\|\le s\sqrt D\).
Thus all such integer points lie, in orthogonal coordinates on \(H\), inside
\(B_{b/2}(2\sqrt B)\times B_{b/2}(s\sqrt D)\).

Distinct source points have distance at least one. Pack disjoint balls of radius \(1/2\) in \(H\), enlarging both displayed factors by \(1/2\).
Writing \(v_j\) for the unit-ball volume in dimension \(j\), this gives
\[
 \#\{x(k)\in H:k\in\mathcal A\}
 \le
 2^b\frac{v_{b/2}^2}{v_b}
 (2\sqrt B+1/2)^{b/2}(s\sqrt D+1/2)^{b/2}
 \le[36s\sqrt{BD}]^{b/2}.                                \tag{6}
\]
The volume ratio is at most \(2^{b/2}\), since the product of two radius-\(1/\sqrt2\) balls lies in the unit \(b\)-ball. The unit-label numerator is a subset, so the same bound applies.

Combining (3) and (6), either granted uniform sampler satisfies
\[
 \Pr\{x(k)\in H\}\le
 \varepsilon_b(s):=
 2(8d\sqrt D\,U)^{D/2}
   (36\sqrt{BD})^{b/2}\,s^{-(D-b)/2}.                     \tag{7}
\]
The constants are uniform in the orientation of \(H\), including a subspace chosen from earlier samples and the full input.

## Recovery, adaptive spans and scope

The original source has at most \(3^D\) shortest words. Transport their directions into the coefficient model. Their count does not require that every original tie retain the same coefficient grade.

For ordinary gcd recovery use the coarser rational-line bound:
a line has at most \(1+2s\sqrt D\) integer points in the representative region. Equations (3) and this bound give
\[
 \Pr\{\text{gcd normalization returns a source minimum}\}
 \le
 2\cdot3^D(1+2s\sqrt D)
     (8d\sqrt D\,U/s)^{D/2}
 =O_{L,D}(s^{1-D/2}).                                    \tag{8}
\]
This decays for every \(D>2\) and includes all scalar multiples of every minimum.

For a sampled marked line, even grant exact optimization on its saturated source intersection. Success requires meeting one of the at most \(3^D\) minimum-bearing \(K\)-lines. Equation (7) gives \(3^D\varepsilon_n(s)\), with scale exponent
\(-(r-1)n/2\). This decays for every \(r\ge2\). For \(r=1\) the field line is the entire original source; granting its optimizer would grant the desired algorithm.

More generally, for \(a<r\) sampled directions, the probability that their \(K\)-span contains any original minimum is at most
\[
                         a\,3^D\varepsilon_{an}(s).       \tag{9}
\]
To see this, fix a minimum \(w\). If a previous span \(V\) misses \(w\), the next sample can make \(w\) enter only by landing in \(V+Kw\), of dimension at most \(jn\) at the \(j\)-th step. Condition on the entire history and apply the orientation-uniform estimate. Sum over first successful steps and original shortest words. For a bank of \(T\) samples permitting any subsequent subset of size at most \(a\), multiply (9) further by \(\sum_{j=1}^a\binom Tj\).

The same reasoning allows history-dependent choice between the even and odd halves. One may also enlarge the squared cutoff from \(m/2\) up to \(B/[2s^2(1-\rho)^2]\): the denominator grid remains, and the numerator bound still uses \(B\). Each draw must be uniform on its chosen event (with the same chosen all-label or unit-label restriction).

Choosing a sufficiently large permitted binary scale makes (8) or (9), including a prescribed sample-bank factor, smaller than any prescribed error. Its logarithm has polynomial size in the source data and the requested suppression bits. This is a failure of the specified conditional sampling-and-span procedure on legal encodings, even when the conditional sampler and every selected-span optimizer are free.

It does not cover polynomial or other reweighting *inside* the conditional event, exact half-score slices, using both halves to compute a winning address directly, different encodings, or constructing directions outside the sampled spans. In particular, the unconditional polynomial-weight theorem cannot simply be reused inside this thinner event without a new denominator proof. [Unconditional direction sampling](CYCLIC_LABEL_DIRECTION_SAMPLING.md) · [Joint-score and readout audit](CYCLIC_JOINT_SCORE_AUDIT.md)

The algebra, constants, unit restriction and scale choices were independently checked. No new finite examples were run, and no empirical success rate is claimed. Published manuscripts remain unchanged.

