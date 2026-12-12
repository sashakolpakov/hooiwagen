# A shortest-vector selector on two complete half-field ideals

Let $F=\mathbb Q(Y)$ with $Y^m=-1$ of dyadic degree $m$, and let $O=\mathbb Z[Y]$. Take two nonzero full integral ideals $A,C\subseteq O$. At a specified split prime impose an $O$-linear residue check on $A\oplus C$ with nonzero image in $\mathbb F_p$. Write $M$ for its kernel. In the native case the check is $a(\theta)+\omega b(\theta)=0$, $\theta=\omega^2$, and the original physical word is $a(X^2)+Xb(X^2)$. The input may provide the ideals by bases. No generators of principal ideals or data about units are required.

Give $A\oplus C$ the auxiliary metric
$$
 q_w(a,b)=m^{-1}\operatorname{Tr}_{F/\mathbb Q}
             (w_L a\bar a+w_R b\bar b)
$$
for totally positive weights $w_L,w_R\in F^+$. The original positive rational Gram matrix $q$ remains the objective. All signs and determinants below use the normalized trace across all $m$ embeddings, including conjugates. Put $g(L)=\operatorname{covol}(L)^{2/\dim_{\mathbb Z}L}$ in the auxiliary metric and write $N$ for absolute field or ideal norm. Define
$$
 G_A=(NA)^{2/m}N(w_L)^{1/m},\qquad
 G_C=(NC)^{2/m}N(w_R)^{1/m},\qquad H=\sqrt{G_A G_C}.
$$

For each fixed rational $0<c<\sqrt e$ there is a quasipolynomial-time bounded-error quantum algorithm that returns an original nonzero word of $q$-energy at most $q(f)$ whenever $f=(a,b)\in M$ has $ab\ne0$ and
$$
          q_w(f)\ \le\ c\min\{p^{1/m}H,\ G_A+G_C\}.                 \tag{1}
$$
In particular, a covered original minimum gives an exact shortest vector. The algorithm handles all elements of the input ideals under this condition, including all unknown unit multiples. A menu of ideals and metrics costs the sum of the construction and search costs of its members. The theorem does not show how to choose a covering menu on every native input.

## The determinant at the first cut and every mixed child

The power basis is orthonormal in the unweighted normalized trace metric. The Gram determinant for one weighted ideal $A$ is $(NA)^2 N(w_L)$. The check has index $p$ because its nonzero image is an additive subgroup of the prime field. Consequently the rank-two lattice of integer dimension $2m$ has
$$
 \det G_M=p^2(NA\,NC)^2N(w_Lw_R),\qquad g(M)=p^{1/m}H.
$$
If the check vanishes identically on the chosen pair of ideals, its index is one and the factor $p^{1/m}$ drops out.

Every mixed $F$-line has the form $(s,\lambda s)$ with $\lambda\in F^\times$. Its saturated intersection with $M$ is parameterized by the full ideal $J=\{s:(s,\lambda s)\in M\}$. Both inclusions $J\subseteq A$, $\lambda J\subseteq C$ hold with the actual native check imposed. Direct computation gives
$$
 g(M\cap V)=(NJ)^{2/m}N(w_L+\lambda\bar\lambda w_R)^{1/m}\ \ge\ G_A+G_C\ \ge\ 2H.    \tag{2}
$$
For the first inequality, the geometric mean of positive vectors is superadditive. To see this, normalize the two vectors to geometric mean one, then use concavity of $\log$ on their convex combination with weights proportional to their original geometric means. Apply this to the vectors of embedding values of $w_L$ and $\lambda\bar\lambda w_R$. Multiply by $(NJ)^{2/m}$, using $NJ\ge NA$ and $|N\lambda|NJ=N(\lambda J)\ge NC$. In particular, when $p^{1/m}\le2$, every mixed child's normalized determinant exceeds or equals the parent value for all such weights.

Choose a weighted threshold $B\le c\min\{g(M),G_A+G_C\}$ including the weighted costs in (1). A single positive integer scaling makes the weighted Gram integral; take the floor of the correspondingly scaled right side. The cap and its floor can be computed by exact real algebraic arithmetic. The two ideal terms in the sum are positive rational $m$-th roots, so their joint degree is at most $m^2$. The first binary form, constructed on the actual projective rank-two module, vanishes on every $x\in M$ through threshold $B$ and gives $O_c(\log(m+2))$ rational lines. This first call needs only $B\le c g(M)$. For a mixed target one may skip the two axes. A pure target, when needed, can be tested separately on its actual axis ideal under the rank-one cost condition. [Binary form construction and determinant calculation](BINARY_FORM_DESCENT.md)

For each mixed line compute the saturated intersection by integer linear algebra. Use the **restricted weighted metric** for every subsequent cut. The child is rank one over $O$; its normalized trace metric is invariant under multiplication by $Y$. Rank-one semistability implies that every further sublattice has squared normalized determinant at least the value in (2), so all descendants containing a covered word satisfy the binary-form threshold. Prune $g(L)>B$ since then even the rank-one integer span of a weighted-affordable word would violate semistability. A child at equality may be retained. At field degree at most two, minimize the **original** $q$ over the actual nonzero points in the terminal lattice. The covered word reaches such a leaf. A better leaf candidate in the original metric is also a valid native word. If the task requires membership in the weighted ball itself, retain that inequality in the fixed-dimensional leaf optimization.

There are $O(\log m)$ levels with logarithmic branching. After clearing the single common metric denominator, every retained lattice of integer dimension $k$ has Gram determinant at most $B^k$. LLL reduction in that metric bounds a refreshed integral basis in the original coordinate chart by polynomial bit height, using the inverse of the original **weighted** Gram there. Store the original objective in that chart and restrict it afresh at each terminal lattice. This bounds the descriptions of successful and failed branches by the bit estimates of the binary-form descent. The precision, construction and amplification costs are as in that proof, for fixed $c$. [Tower arithmetic and retained-basis heights](BINARY_FORM_DESCENT.md)

## A coupled metric from signed rotations

For $w_L=t\,u\bar u$ and $w_R=t^{-1}v\bar v$ with known $u,v\in F^\times$ and positive rational $t$, write the diagonal energy as $W$. For $0\le\rho<1$ rational and each of the $2m$ signed rotations try
$$
 Q_{\rho,j}(a,b)=W(a,b)-2\rho\langle ua,Y^j vb\rangle,\qquad
 \langle x,y\rangle=m^{-1}\operatorname{Tr}_{F/\mathbb Q}(x\bar y).
$$
These are positive invariant Hermitian metrics. Each embedding determinant is $1-\rho^2$ times the diagonal determinant. Thus $g_\rho(M)=p^{1/m}H\sqrt{1-\rho^2}$. By weighted Cauchy–Schwarz, $Q_{\rho,j}\ge(1-\rho)W$ as quadratic forms, so every mixed line has $g_\rho(M\cap V)\ge(1-\rho)(G_A+G_C)$. Replace the two entries of the minimum in (1) by these new bounds. All further steps use this same coupled metric, with the original objective at leaves.

If $p^{1/m}<2$, all mixed lines still satisfy $g_\rho(M\cap V)\ge g_\rho(M)$ for
$$
              0\le\rho\le\frac{4-p^{2/m}}{4+p^{2/m}}.
$$
For every mixed target $Z=\max_j\langle ua,Y^j vb\rangle>0$ since signed rotations of $vb$ span $F$. The best signed lag therefore reduces its root ratio to
$$
             \frac{W-2\rho Z}{p^{1/m}H\sqrt{1-\rho^2}},
$$
which strictly improves on the diagonal ratio for sufficiently small positive $\rho$. The full finite lag menu is priced without the target. The amount of improvement depends on the word. A fixed tested $\rho$ gives a direct sufficient condition.

## The degree-64 input

Take $p=67073,\omega=1266,m=32$. Test primes of the form $q=1+64i$ for $1\le i\le4$, obtaining 193 and 257. Independently select one root of $Y^{32}+1$ at each prime and set $A$ to the product of the corresponding two lower prime ideals, $C=O$. The menu has $32^2=1024$ full ideal pairs. An alternative source is the odd half of LLL row 43 in the earlier native replay: its two prime factors have different Galois alignment exponents 45 and 51, so no single conjugate supplies the required ideal. Independently conjugating those factors supplies it. [Source ideals and minimum orbit audit](GALOIS_UNIT_ARM_JOIN.md)

The normalized finite calculation sets the right word to one. The only compatible left word through original joint energy four in this panel is $a=-Y^2-Y^{12}-Y^{21}$, at the two labeled roots $(160,246)$. This word is $Y^{12}h$ for $h=-1-Y^9+Y^{22}$. The original output $a(X^2)+X$ has squared energy four. The input is known independently to have 128 original minima, one signed rotation orbit.

* **Diagonal certificate.** Use $w_L=|3-Y^j|^2/5,w_R=5$ and try all odd $1\le j<32$. For $j=9$, $(3-Y^9)h=-3-2Y^9+Y^{18}+3Y^{22}-Y^{31}$, of squared length 24. Therefore $W=49/5$ and $H=[49601(3^{32}+1)]^{1/32}$. The root ratio is $1.6464218776\ldots<206/125<\sqrt e$, with the first comparison certified by $(49\cdot125)^{32}<(5\cdot206)^{32}\,49601(3^{32}+1)p$. Here $p^{1/32}<2$, so the same threshold covers all mixed descendants. The finite replay also finds $j=19$.
* **Coupled certificate with scalar weights.** Set $u=v=1,t=3/5$. The diagonal energy is $52/15$ and its root ratio is $1.7472232170\ldots>\sqrt e$. The signed-lag menu has $Z=1$. At $\rho=1/4$ the coupled energy is $89/30$ and $g_\rho(M)=(49601p)^{1/32}\sqrt{15}/4$. The new ratio is $1.5442564398\ldots<206/125$, equivalently $(89\cdot4\cdot125)^{32}<(30\cdot206)^{32}15^{16}\,49601p$. Every mixed child has $g_\rho\ge(3/2)49601^{1/32}>g_\rho(M)$ since $p^{1/32}<6/\sqrt{15}$. This certificate uses all signed lags on the unfiltered left and right words.

The finite replay generates both split primes and all labeled roots from the specified small panel, joins physical signed digits under the original and both lower-prime equations, and checks the weighted certificate and normalization. A separate full native shell enumeration excludes all 341,504 nonzero words below four and checks the 128 minimizers at four. The classical replay tests the determinant comparisons, including all 64 signed cross terms on its surviving record. The general algorithm builds binary forms using the released approximate short-vector subroutine and allows both components to vary throughout their ideals. The small-prime menu and tested weights were chosen after studying this input. [Finite selector and shell verification](../code/experiments/diagonal_half_ideals.py)

## A single lower prime suffices

Keep only the first split prime, $193$, with its $32$ possible roots. On the chart containing the normalized target, take $u=3-Y^j,v=1,t=1/5,\rho=3/8$ and scan the odd $j$ and all signed rotations in the cross term. For $j=9$ the coefficients of $ua$ include $-3$ at sites $2$ and $12$. With the convention $\langle ua,Y^k b\rangle$ above, the signed choices $k=34,44$ give correlation $3$ at $b=1$. The coupled energy is $49/5-(3/4)\cdot3=151/20$. The parent has
$$
       g_\rho(M)=\frac{\sqrt{55}}8
                [193(3^{32}+1)p]^{1/32}.
$$
The root ratio $1.6273503311\ldots$ is below $206/125$ by
$$
 (151\cdot125\cdot8)^{32}
     <(20\cdot206)^{32}55^{16}\,193(3^{32}+1)p .
$$
Moreover $G_A=193^{1/16}(3^{32}+1)^{1/16}/5>5/2$, using $193\cdot18^{16}>25^{16}$, and $G_C=5$. Consequently every mixed child has $g_\rho>(5/8)(5/2+5)=75/16$. The child ratio is below $604/375<206/125$. This selects across a whole ideal at one site while allowing both physical halves to vary.

## A native chart with no auxiliary primes

Set $A=C=O$ and $t=1/2,\ \rho=2/3$. Use the following rational unitary multipliers and signed shifts, supplied without a target word:
$$
 T_j=\left(\frac{2+3Y^j}{2+3Y^{-j}}\right)^2,\qquad
 D_{j,k}=Y^kT_j,\qquad 0\le j<m,\quad 0\le k<2m .
$$
The denominator never vanishes and $D_{j,k}\overline{D_{j,k}}=1$. Thus replacing the rotated right view by $D_{j,k}b$ preserves the embedded determinants. In these conventions the exact expression being tested is
$$
 \begin{aligned}
 Q(a,b)&=\tfrac12 q(a)+2q(b)-\tfrac43\langle a,D_{j,k}b\rangle\\
       &=\tfrac12 q\left(a-\tfrac43 D_{j,k}b\right)+\tfrac{10}{9}q(b),
             \qquad q(z)=m^{-1}\operatorname{Tr}(z\bar z).
 \end{aligned}
$$
The correlation is the constant coefficient of $\bar aD_{j,k}b$ modulo $Y^{32}+1$; conjugate symmetry makes it equal to $\langle a,D_{j,k}b\rangle$. Inverting $2-3Y^{23}$ modulo $Y^{32}+1$ and using $j=9,k=26$ gives for the same normalized pair $(a,1)$
$$
 \langle a,D_{9,26}\rangle=
 \frac{4781258484795828315058201777584}
      {3433699737633179121533327424769}>\frac{11}{8}.
$$
Hence $Q(a,1)<7/2-(4/3)(11/8)=5/3$. The parent has $g_\rho(M)=p^{1/32}\sqrt5/3$; the comparison $(5/3)/g_\rho(M)<206/125$ is equivalent to $125^{32}5^{16}<p\,206^{32}$. For every mixed line the second projection is a nonzero full integral ideal and the completed square gives $g_\rho(M\cap V)\ge10/9$. Thus $(5/3)/(10/9)=3/2<206/125$ controls every such line and its descendants.

There is also a direct finite price for this particular threshold. Any mixed candidate below $5/3$ has $q(b)=1$ by the second projection bound. Simultaneous multiplication of the two words by the inverse signed monomial normalizes $b=1$ and preserves the check, both metrics and the chosen multiplier. The entire remaining set lies in the coefficient ball
$$
                   q\left(a-\tfrac43D_{j,k}\right)\le \tfrac{10}{9}.
$$
All coordinates of the center are rational and known. Enumerate integral points there and verify $a(\theta)+\omega=0$. This uses no assumption on the left support. For instance, relative to coordinatewise nearest-integer rounding there are at most four changed coordinates, each changed by just one, giving $O(m^4)$ candidates per center. In fact the count is at most $2^{22}(2m+1)$. In a nonempty ball the squared distances from its center to the nearest integers sum to at most $10/9$. At most 22 coordinates have distance greater than $2/9$, and each such coordinate has at most two possible integers. Changing the rounded value at two other sites adds at least $2(1-4/9)=10/9$ to the squared distance. Equality leaves no room for the base distance, while an integral center costs at least two for those changes. Thus at most one of the other coordinates changes. The [exact ball replay](../code/experiments/native_phase_ball.py) folds every signed shift into a final residue lookup. Its 32 balls required 5,056 search nodes and 275 native lookups on integral leaves. Only $(j,k)=(9,26)$ returns a mixed word, giving the normalized minimum above. The pure-left check examined 41,729 leaves separately. This fixed threshold implies $q(a)\le(4/3+\sqrt{10/9})^2<6$ and hence $q(a)+q(b)\le6$ for any mixed output. It cannot reach an unbounded sequence of squared minima. The finite phase family was chosen on this fixture.

**Scope of the mixed-child certificate.** On bare ideals and unfiltered components ($u=v=1$), let $D$ be any input unitary scalar and allow arbitrary $t,\rho$. Besides the mixed-line bound $(1-\rho)(t+t^{-1})$, the two Schur complements give mixed-line lower bounds $(1-\rho^2)t$ and $(1-\rho^2)t^{-1}$. A target satisfying the child test with $c<2$ and the maximum of these three lower bounds necessarily has a monomial component. If the first bound wins, then $Q\ge(1-\rho)(tq(a)+t^{-1}q(b))$ gives $\min(q(a),q(b))\le c$. If the second or third wins, the corresponding Schur complement gives $q(a)\le c$ or $q(b)\le c$. For mixed integral words these are positive integers. An individually computed child determinant, more general ideals or filtered components can give different coverage. The phase example proves native target selection on its instance; this coarse bare-ideal certificate cannot cover two nonmonomial halves.

On the degree-64 inputs with two nonmonomial halves, the determinant of the attained line can be computed at the first cut. One extra conductor level in the phase family recovers a shortest word on a prime missed by the original family. A second construction intersects two induced conjugations and covers every native minimum with two signed binomial halves. [Actual line determinants and the held-out trial](BALANCED_NATIVE_LINE_TRANSFER.md) · [Projective conjugation cuts](PROJECTIVE_CM_PHASE_CUTS.md) · [Relative trace coordinates](RELATIVE_TRACE_PHASE_CUTS.md)
