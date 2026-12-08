# A polynomial menu of Gaussian phases at the shortest-vector bound

Alexander Kolpakov

Let $K=\mathbb Q(\zeta_{2n})$, $R=\mathbb Z[\zeta_{2n}]$, $F=K^+$, $E=\mathbb Q(i)$ and $m=[F:\mathbb Q]=n/2$, with $n\ge4$ dyadic. In a specified field chart consider any fractional ideal $I$ with squared norm $q_\alpha(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n$ for totally positive $\alpha\in F$. The *sector* consists of the words $x=e t\in I$ with $e\in E^\times$ and $t\in F^\times$. The chart specifies the sector. In a marked unary presentation one can choose any stated nonzero anchor $v$ and use $I=(L:v)$ [in the chart $x\mapsto xv$](../../TRACE_BOUND_EXACT_SVP.md). No conjugation invariance of $I$ is required.

**Theorem.** Write $G$ for the ordinary Gram matrix, $g=(\det G)^{1/n}$, and $X=\lfloor(B/g)^2\rfloor$ for a squared cost cutoff $B$. An input-computable list of at most $X(1+\log X)$ Gaussian representatives, for $X\ge1$, covers every word of the sector through $B$, up to a known scalar rotation and multiplication by $F^\times$. For $X<1$ there are no such words. One exact shortest-vector query on a degree-$m$ totally real ideal per representative suffices to return the least sector cost through $B$ and one witness, or certify there is none. The final exact filter reduces the number of child queries to at most $\lfloor\pi B/g\rfloor$. For $B=ng$ this gives at most $\lfloor\pi n\rfloor$ real-ideal SVP queries, with expected quantum polynomial preprocessing and postprocessing. Factoring the arithmetic input is included. Every global minimum lying in the sector is retained at this cutoff. The cost of the real-ideal queries is additional.

## Norm budget and weighted medians

In the power basis the coefficient norm has identity Gram. Multiplication of the metric by $\alpha$ and passage to the ideal give $g=\operatorname{GM}_K(\alpha)(NI)^{2/n}$. For each nonzero $x\in I$ its cofactor $A=(x)I^{-1}$ is integral. Arithmetic–geometric mean over the archimedean embeddings gives
$$
 1\le NA=\frac{|N_{K/\mathbb Q}x|}{NI}\le(q_\alpha(x)/g)^{n/2}.
 \tag{1}
$$
Minkowski applied to the Euclidean ball, which contains a cube of side $2/\sqrt n$ at radius one, gives $\lambda_1(I)^2\le ng$.

For each odd $p\equiv1\bmod4$, orient its two Gaussian primes as $\mathfrak q,\bar{\mathfrak q}$. Since $K=F(i)$ and $p$ splits in $E$, each prime $\mathfrak p$ of $F$ above $p$ has two lifts $P_+,P_-$, distinguished by which Gaussian prime they contain. The same residue degree $f_{\mathfrak p}$ occurs on both lifts. There is no ramification at $p$, so $\sum_{\mathfrak p|p} f_{\mathfrak p}=m$. Define integers
$$
 d_{\mathfrak p}=v_{P_+}(I)-v_{P_-}(I),\qquad
 h_p=v_{\mathfrak q}(e)-v_{\bar{\mathfrak q}}(e).
$$
Choose an integer weighted median $M_p$ of the $d_{\mathfrak p}$ with weights $f_{\mathfrak p}$, so both closed sides have weight at least $m/2$. For primes outside the rational support of $I$, take $M_p=0$. For $x=e t$, the valuations of $t$ agree at the two lifts and $h_p$ is independent of $\mathfrak p$. Hence
$$
 v_{P_+}(A)-v_{P_-}(A)=h_p-d_{\mathfrak p}.
$$
The sum of the two nonnegative valuations is at least the absolute difference. If $h_p\ge M_p$, the sites with $d_{\mathfrak p}\le M_p$ contribute at least $m|h_p-M_p|/2$ to the weighted sum. For $h_p<M_p$ use the opposite side. Therefore
$$
 \log NA\ \ge\ \frac m2\sum_{p\equiv1\bmod4}|h_p-M_p|\log p .
$$
Combining with (1), using $n/2=m$, gives the joint integer budget
$$
                   \prod_{p\equiv1\bmod4}p^{|h_p-M_p|}\le (B/g)^2. \tag{2}
$$
No factorization of a candidate shortest word enters (2).

There is also a center that depends only on the Gaussian relative ideal norm. Compute
$$
 D_p=v_{\mathfrak q}(N_{K/E}I)-v_{\bar{\mathfrak q}}(N_{K/E}I)
      =\sum_{\mathfrak p|p} f_{\mathfrak p} d_{\mathfrak p}.
$$
Set $M_p$ equal to a nearest integer to $D_p/m$. For any integer $h$, nearest rounding and the triangle inequality give $|h-M_p|\le2|h-D_p/m|\le(2/m)\sum f_{\mathfrak p}|h-d_{\mathfrak p}|$. Thus the same proof of (2) goes through. One may compute the relative ideal norm from the factored ideal input or by the relative determinant and cancellation of the corresponding unit-ideal determinant.

## Enumerating and pricing the corrections

For each integer $1\le d\le X$ supported on primes $p\equiv1\bmod4$, give each distinct prime divisor one of two signs and set $h_p=M_p\pm v_p(d)$ there. Set $h_p=M_p$ everywhere else. This includes $d=1$. If $\omega(d)$ counts distinct prime divisors, the number of trials is at most
$$
 \sum_{d\le X}2^{\omega(d)}
 =\sum_{\substack{u\le X\\ u\ {\rm squarefree}}}\lfloor X/u\rfloor
 \le X(1+\log X).
$$
For each resulting finite exponent vector, take a Gaussian generator $\pi_p$ of each oriented prime and form
$$
 e_h=\prod_p \pi_p^{\max(h_p,0)}\bar\pi_p^{\max(-h_p,0)} .
$$
Any Gaussian $e$ with this vector differs from $e_h$ by a nonzero rational scalar, a Gaussian unit and $(1+i)^\epsilon$ for $\epsilon\in\{0,1\}$. Indeed inert Gaussian primes are rational, conjugate prime pairs contribute rational factors, and $(1+i)^2=2i$. For $n\ge4$, $1+i=\zeta_8\sqrt2$, with $\zeta_8\in R^\times$ and $\sqrt2\in F$. Gaussian units are also scalar rotations. Thus all such $eF$ are rotations of $e_h F$, each with identical cost and membership under the corresponding rotation. For $n=2$ the ambient field is already Gaussian and ordinary planar reduction suffices.

Compute $J_h=(e_h^{-1}I)\cap F$ by rational linear algebra and HNF. This is a fractional ideal of the ring of integers of $F$. The cost on it is $N_{E/\mathbb Q}(e_h)\operatorname{Tr}_{F/\mathbb Q}(\alpha t^2)/m$. Call exact real-ideal SVP on this marked real ideal, compare the lifted answers in the original metric, and discard costs above $B$. Every enumerated word lies in the sector and (2) includes the phase of every affordable word, proving the theorem. Solving SVP in each child returns a witness. Enumerating every tied shortest word in the children is an additional output requirement if the complete sector shell is requested.

Fractional ideal valuations have polynomial total written weight upon clearing denominators. In particular $\sum_p |M_p|\log p$ is polynomial in the input length, and (2) adds at most $\log X$ to the written height of $e_h$. Integer norm factoring is available in zero-error expected quantum polynomial time with multiplication and primality verification. Once the rational primes are known, finite-field factoring, Gaussian gcds and ordinary ideal arithmetic give the prime data in expected polynomial time. The correction integers can be sieved up to $X$. The cap comparison uses integer powers of $\det G$ when necessary. At $B=ng$ one simply sets $X=n^2$. These bounds include the construction and checking of rejected phases.

For the sector optimum with no prescribed cap, caps can be doubled until the first successful sweep. Its price depends on the actual sector minimum divided by $g$, which may exceed $n$. At the global cutoff the theorem works on every marked input, but establishing that some global minimum lies in the chosen $E^\times F^\times$ sector needs a separate argument. The earlier conjugation-stable descent and the optimization of separately principal prime-pair motions address different parts of this search. [Conjugation-stable descent](real-square-profile-ray/README.md) · [One-prime-pair optimization and joint class cancellation](LOCAL_PHASE_BALANCING.md)

## At most a linear number of real-ideal queries

The following exact filter and circle-packing argument are due to Trace. Put $U=B/g\ge1$. Jensen's inequality on the unrounded Gaussian relative norm gives, for every affordable phase,
$$
             \prod_{p\equiv1\bmod4}p^{|m h_p-D_p|}\ \le\ U^m . \tag{3}
$$
Indeed at each $p$ the exponent on the left is at most $\sum_{\mathfrak p|p} f_{\mathfrak p}|h_p-d_{\mathfrak p}|$, and the sum of the corresponding contributions to log norm is bounded by (1). Test (3) before a child oracle call. Its exponents are integers and the right side can be compared by integer powers, or taken to be $n^m$ at global cutoff.

For two different surviving vectors $h,h'$, the triangle inequality in (3) gives
$$
                \prod_{p\equiv1\bmod4}p^{|h_p-h'_p|}\le U^2 .
$$
Map $h$ to the unit-circle point $e_h/\bar e_h$. The quotient of the points for $h,h'$ is $z/\bar z$, where $z$ is the Gaussian integer built from the signed difference $h-h'$ by the same product rule as $e_h$. Indeed $e_h/e_{h'}$ differs from $z$ by a positive rational factor. Then $|z|^2=\prod p^{|h_p-h'_p|}\le U^2$. At some split prime its valuations differ, so $z$ is nonreal. Its imaginary part is a nonzero integer. The chord between the two circle points therefore has length $|z-\bar z|/|z|\ge2/U$. Each consecutive arc is at least as long as its chord. Circumference $2\pi$ gives **at most $\lfloor\pi U\rfloor$ surviving phases**, including the cases of zero or one point. Thus the global cutoff requires at most $\lfloor\pi n\rfloor$ exact real-ideal SVP queries, with the original polynomial preprocessing charging every rejected candidate.

The linear order is sharp for covering *every affordable line*, as Trace observed. For $I=R$, $\alpha=1$ and $B=n$, take Gaussian words $a+ib$ with $1\le a,b\le H=\lfloor\sqrt{n/2}\rfloor$, $a$ odd, $b$ even and $\gcd(a,b)=1$. All cost at most $n$. Möbius inversion on odd divisors gives $(H^2/4)\prod_{p\ {\rm odd}}(1-p^{-2})+O(H\log(2H))$ such pairs. Their norms are odd and they have no common conjugate prime factors, so their odd exponent differences distinguish their positive-quadrant Gaussian representatives. A rotation equivalence between two real lines would make the quotient of their phases a root of unity and hence leave all these differences unchanged. This gives $\Omega(n)$ actual affordable lines. The example has an easily found shortest word and imposes no lower bound on algorithms seeking only one minimum.
