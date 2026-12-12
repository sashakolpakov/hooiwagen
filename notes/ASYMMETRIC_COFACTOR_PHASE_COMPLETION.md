# Prescribed Hermitian norm with small changes of ideal valuations along the conductor tower

Let $K=\mathbb Q(\zeta_{2n})$ have dyadic degree $n$, let $R=\mathcal O_K$, and let $I$ be a fractional ideal. Given totally positive $h\in K^+$, seek $x\in I$ with $x\bar x=h$. For an integral ideal $B$ at a quadratic tower step, write $\tau(\zeta)=-\zeta$ and set
$$
 D(B)=\frac{\tau B}{\gcd(B,\tau B)},\qquad
 \delta(B)=N_K(D(B))^{1/[K:\mathbb Q]}.
$$
The gcd is the ideal sum. The numerator left after cancellation has the same norm as $D(B)$. At every $\tau$-fixed prime, including the dyadic prime, the contribution cancels.

**Theorem.** Fix $c<\sqrt 2$. Suppose at least one solution has $\delta(B)\le c$ at every quadratic step down to $\mathbb Q(i)$. At the first step $B=(x)/I$; at each successive step use the largest lower-field ideal whose extension divides the preceding $B$. Then one solution is recoverable in bounded-error quantum $n^{O_c(\log n)}\operatorname{poly}(\text{input bits})$ time. No prime support, class relations, relative valuations, or a bound on $N(B)$ is supplied. Every reported solution verifies exactly. The algorithm also yields a polynomial number of Gaussian lines covering all solutions satisfying the promise. If the prescribed value is that of a shortest vector, the terminal part of each realizing line contains only four shortest words. For unrestricted prescribed values a factored description can represent a large Gaussian shell.

The previous norm-completion bound assumes $N_K(B)^{2/n}<2$ with fixed slack. Since the lower cofactor's squared norm is at most the parent's norm and $N(D(B))\le N(B)$, that condition implies the new one. [Earlier completion theorem](DYADIC_NORM_COMPLETION.md)

## A phase ratio in an unknown fractional overideal

At a step of degree $n\ge4$ set $A=I/\tau I$, $a=x/\tau x$ and $u=h/\tau h$. Here $a\bar a=u$, $N(A)=1$ and $\mathrm{GM}(u)=1$, with geometric mean over all embeddings. One has
$$
 (a)=A\frac B{\tau B},\qquad a\in A D(B)^{-1}.
$$
We can compute $r\in A$ for which $(a-r)/2\in A D(B)^{-1}$ without knowing $D(B)$. At the unique dyadic prime take a local generator $v\in I$, by choosing an ordinary basis element of $I$ with minimal dyadic valuation. Let $\pi=1-\zeta$ and let $t=v_\pi(B)$. A local unit $s$ satisfies $\tau s\equiv s\bmod 2$, since the sign change on $\zeta$ acts trivially on the power basis modulo two and preserves inverses of units. Writing $x=v\pi^t s$ gives
$$
  a\equiv \frac{v}{\tau v}(\pi/\tau\pi)^t\pmod{2R_{(\pi)}} .
$$
The valuation of $\pi/\tau\pi-1=-2\zeta/(1+\zeta)$ is $n-1$. Its square as a unit, $(\pi/\tau\pi)^2$, is therefore $1\bmod 2$. Two residues suffice even without knowing $t$; here $2t=v_\pi((h)/(I\bar I))$ is known from the input. Reject a negative or nonintegral half valuation. Reduction of a basis of $A$ identifies $A/2A$ with $R/2R$ because its dyadic localization is the full ring. Lift the indicated residue to $r\in A$ by binary linear algebra. Since $D(B)$ is odd, this proves the assertion at two. Away from two it follows from $a,r\in A D(B)^{-1}$. All these computations use polynomial bit size.

Choose $k$ depending only on $c$ with $\sqrt{k+1}\,(c/\sqrt2)^k<1$, and set $d=k+1$. Use the known lattice of polynomials
$$
 L=\bigoplus_{j=0}^{k}(2A)^{-j}(T-r)^j,\qquad
 q(P)=\operatorname{av}_{K}\sum_{j=0}^{k}u^j|P_j|^2,\quad
 P(T)=\sum_{j=0}^kP_jT^j .
$$
The metric is on **unshifted** coefficients. Translation changes the coefficient basis by a triangular matrix of determinant one. The coefficient ideals and $\mathrm{GM}(u)=N(A)=1$ therefore give the length-normalized covolume $\operatorname{nd}(L)=2^{-k/2}$. For the true evaluation, every summand contributes to $D(B)^{-j}$, so $\operatorname{ev}_a L\subseteq D(B)^{-k}$. Cauchy--Schwarz at each embedding gives $\|\operatorname{ev}_a P\|_0\le\sqrt d\|P\|_q$ because $|a|^2=u$. Thus evaluation contracts distances into $D(B)^{-k}$ equipped with ordinary coefficient lengths divided by $\sqrt d$. Every sublattice of this target has normalized determinant at least $\delta(B)^{-k}/\sqrt d$: a coefficient ideal is semistable by the irreducible isometric root action.

The first nonzero term of the canonical filtration of $L$ is semistable with normalized determinant at most $2^{-k/2}$. If evaluation had nonzero image on this term, its image would have normalized determinant at most that of the term. Indeed orthogonal quotient by the saturated kernel has this upper bound by semistability, and the induced map contracts lengths. This contradicts $\delta(B)^{-k}/\sqrt d>2^{-k/2}$. Hence any nonzero polynomial in the computed term vanishes at $a$. Factor it over $K$ and try its at most $k$ roots. The input to the filtration is only $I,h,r$ and $k$. Charging the norm of the unidentified target overideal in the proof avoids enumerating it or its divisors. [Canonical filtration algorithm, Corollary 9.9](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L385)

## Descent, terminal pricing, and bit cost

Keep only roots with $a\bar a=u$ and $a\tau a=1$. Solve $w=a\tau w$ by rational linear algebra. Its nonzero solutions form one line over $E=K^\tau$. For a nonzero $w$ on that line, compute $I_E=w^{-1}(I\cap wE)$ and $h_E=h/(w\bar w)$. Require $h_E\in E^+$ and recurse; a returned $x_E\in I_E$ with $x_E\bar x_E=h_E$ returns the checked parent solution $wx_E$. For a true branch, the child cofactor is independent of this choice of $w$. Indeed $C=((x/w))/I_E$ satisfies
$$
 C^{-1}=\{s\in E:sx\in I\}.
$$
For any lower prime $\mathfrak p$ its valuation is
$$
 v_{\mathfrak p}(C)=
   \min_{\mathfrak P\mid\mathfrak p}
        \left\lfloor v_{\mathfrak P}(B)/e(\mathfrak P/\mathfrak p)\right\rfloor .
$$
This follows by testing $v_{\mathfrak P}(s)\ge-v_{\mathfrak P}(B)$, so $C$ is exactly the claimed largest extended ideal factor, in divisibility order. In particular at split primes the smaller exponent passes to the child and the excess is priced once. At an inert prime the exponent passes to the child unchanged. At the dyadic prime its halved integer part passes. Consequently
$$
 N_K(B)=N_E(C)^2 N_K(D(B))\,2^{\,v_\pi(B)\bmod 2}.
$$

At the Gaussian leaf compute a principal generator $g$ of the fractional ideal there. Reject unless $M=h_E/(g\bar g)$ is a positive integer. Factor $M$ by quantum integer factoring, checking primality and multiplication. An odd exponent at a prime $3\bmod4$ is impossible. Otherwise the Gaussian integer of norm $M$ is found from $1+i$, the inert rational primes, and one Gaussian prime above each split rational prime, obtained by modular square root of $-1$ and a Gaussian gcd. For each split prime of exponent $e$, distributing the $e$ copies between the two conjugates gives a compact list of all possibilities, up to four units. Every solution in this leaf yields a true parent word. For a global minimum one must have $M=1$: otherwise replacing the Gaussian factor by $1$ divides its length squared by $M$ while staying in the original ideal. For arbitrary values at fixed degree there can be exponentially many Gaussian representations in the number of distinct prime factors, so expanded listing needs its own output cost.

There are $O_c(1)$ branches across any edge of a tree of depth at most $\log_2 n$. The fixed-rank canonical filtration can be certified or amplified over this polynomial-size tree. To prevent height growth on failed trials, retain each node as a saturated physical sublattice of the original $I$ in the root metric $\operatorname{av}(z\bar z/h)$. On a true line, the rotations of $x$ by the lower-field power basis are orthonormal in that metric. Thus any node with physical covolume greater than one can be discarded. Clear the root Gram denominator once and LLL-reduce the surviving physical bases. The integral Gram determinant is bounded by that denominator to the node dimension; LLL and the smallest eigenvalue bound for the input Gram then give polynomial bit height in root coordinates. Use one refreshed nonzero vector for the chart, with its ideal and value obtained again from the root data; this controls the height of all local generators, evaluation polynomials, roots, and trial intersections. The polynomial number of fixed-rank filtration calls gives the stated complexity. [Full physical-basis argument](DYADIC_NORM_COMPLETION.md)

## A tower beyond the absolute norm cutoff

Let $F(T)=1-T+T^3$. Use the compatible roots $\zeta_{2m}=\zeta_{2n}^{n/m}$ and take
$$
 I=R,\qquad x=\prod_{m=64,128,\ldots,n} F(\zeta_{2m}),\qquad h=x\bar x.
$$
At each degree $m\ge64$, all factors at lower conductors extend from the child. The two ideals generated by $F(\zeta_{2m})$ and $F(-\zeta_{2m})$ are coprime: their sum as elements is $2$, while $F(1)$ is odd. Thus the true child cofactor is exactly the remaining lower product and the defect root is $|N(F(\zeta_{2m}))|^{1/m}$. The cofactor at the Gaussian leaf is trivial.

The real root of $F$ is $-\rho$, with $1<\rho<4/3$, and its two complex roots each have modulus $\rho^{-1/2}$. The resultant with $T^m+1$ consequently satisfies
$$
 |N(F(\zeta_{2m}))|^{1/m}\le 2^{3/m}\rho
                  \le 2^{3/64}(4/3)<1.38<\sqrt2 .
$$
Moreover the log of this norm root is $\log\rho+O(\rho^{-m/2}/m)$ as $m$ tends to infinity. Taking the product over the tower gives original cofactor root $N_K((x))^{1/n}=\Theta(n^{\log_2\rho})$. Thus all stage bounds hold with uniform slack but the former absolute cofactor bound fails by an unbounded factor, even after removing all Gaussian content. This example establishes strict coverage for prescribed values; it makes no assertion that the displayed $x$ minimizes an invariant form.

## Why the smallest ideal in the cofactor class can miss every minimum

There is an open set of metrics on the free ideal where this shortcut fails even though the known and missing ideals and all their Galois quotients are principal. Put
$$
 L(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1,\qquad v=L(\zeta).
$$
At $n=64$ the absolute norm of $v$ is $16129=127^2$. Also $\operatorname{Res}(L(T),L(-T))=9216=2^{10}3^2$. Thus $(v)$ and $(\tau v)$ are coprime at this degree. Take $I=R$ and $\alpha=s/(v\bar v)$ with arbitrary real-field $s$ having all embedding values in $[1,1.01]$. Multiplication by a rational common denominator makes the Gram integral. A nonintegral $x/v$ has coefficient squared length at least $n/(4\log_2|N(v)|)>1.01$, by the denominator-energy inequality. An integral $x/v$ other than a signed coefficient axis has positive squared length at least two. Hence the entire shortest shell is $v$ times the signed axes, and the shortest cost is $\operatorname{av}s$. [Denominator-energy inequality](SHARP_DENOMINATOR_ENERGY_GAP.md)

Every word in this shell has word cofactor $(v)$ of positive index, although $R$ represents its class with norm one. Testing all generators of $R$ still misses every minimum. The scalar value cofactor is $B=(v\bar v)=(v)^2$ since $L$ is reciprocal. The unknown value is $b=s$ and the value ideal is $V=(s)/B$. Consequently $(b/\tau b)=(V/\tau V)(B/\tau B)$, and $b/\tau b\notin V/\tau V$ since $(B/\tau B)$ has norm one but is nontrivial. Coprimality shows the full factor $B$ moves at this very first halving. In the $s=1$ case, the bare archimedean ratio test is $2$, and the cofactor norm root and the sum trace ratio are both $16129^{2/64}<1.36$. Replacing the correct fractional ideal by any ideal solely because it has the same ideal class loses precisely the information these examples require. The interpolation charge by the *unknown denominator size* gives a positive alternative on this particular example, since $1.36(1+1.01)<\sqrt8$ and the other gates retain slack.

The phenomenon persists with an exponentially large moving cofactor at arbitrarily high degrees. To verify the root bounds without an asymptotic prime hypothesis, write $L(T)=T^5 P(T+1/T)$ with $P(z)=z^5+z^4-5z^3-5z^2+4z+3$. Its signs at $-2,-7/4,-1,0,1$ alternate starting negative, and it is negative at $2$ and positive at $59/50+50/59$. Thus $L$ has one exterior positive root $1<\rho_L<1.18$, its reciprocal, and eight roots on the unit circle. Hence $|N(v)|\le 2^{10}\rho_L^n$. For each unit root $z$, the event $|1+z^n|<2^{-10}$ can occur at most once among nine consecutive dyadic degrees: its next eight doublings have distance at most $2^8 2^{-10}$ from $+1$. At least one degree in each block of nine therefore has no such event for any of the eight roots. Along these degrees $2^{-80}\rho_L^n\le |N(v)|$, so $|N(v)|^{1/n}\to\rho_L$. The two ideals remain coprime. The resultant restricts a common prime to two or three; the value $L(1)$ is odd, and the residue degree above three is at least $\operatorname{ord}_{128}(3)=32$ at every dyadic $n\ge64$, whereas $\deg L=10$. The denominator-energy lower bound for nonintegral words exceeds $1.01$ for all sufficiently large degrees here, and $\delta(B)\to\rho_L^2<1.393$. Thus the same perturbation cone and all the displayed strict gates apply. This rules out a class-only substitution, without a general lower bound on cofactor search.

The exact PARI/GP replay verifies both resultants, the strict degree-64 numerical gates, and the first five tower norms. At degree 1024 the moving defect has 416 bits and still meets its local cutoff; the global cofactor has 2,078 bits. [Resultant and cutoff replay](../code/experiments/cofactor_phase_tower.gp)
