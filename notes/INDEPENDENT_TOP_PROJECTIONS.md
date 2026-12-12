# Two independent pencil parameters on the top conductor projection

Let $K=\mathbb Q(\zeta_{2n})$ for dyadic $n\ge4$, $I$ a fractional ideal, $q$ an invariant positive rational metric and $g_I$ its squared normalized determinant. In coefficient normalization, $q(x)=n^{-1}\sum_\sigma \sigma(\alpha)|\sigma x|^2$ for a totally positive $\alpha\in K^+$ and $g_I=N(\alpha)^{1/n}(NI)^{2/n}$. Put $\tau(\zeta)=-\zeta$ and $P=(1-\tau)/2$. For $u\in I\setminus\{0\}$ put $A(u)=v((u)I^{-1})$, its integral prime-exponent array. Supply two pairs $(a_i,b_i)$ of nonzero words of energy at most $Gg_I$, $G\ge1$, with both $a_i/b_i$ nonreal. For independent primitive rational-integer pairs $s_i=[x_i:y_i]$ write $u_i=x_i a_i+y_i b_i$. Supply signs $e_i\in\{-1,1\}$ or try all four choices.

**Theorem.** In time polynomial in $n,\lceil G\rceil$ and the input bit length one can list a set containing $P A(f)$ for every $f\in I$ with $0<q(f)\le n g_I$ for which some $s_1,s_2$ satisfy
$$
                   P A(f)=e_1 P A(u_1)+e_2 P A(u_2).
$$
Every qualifying global minimum is covered. The algorithm uses bounded-error quantum polynomial-time integer factoring. An infinite family of parameter pairs on a projective linear graph contributes one computable array. For the other large pairs the algorithm isolates actual rational parameters. Acquiring the other layers and pricing the full ideals retain their separate costs. [Combining projections across the tower](COMBINING_GALOIS_WINDOWS.md)

## Divisibility shared by the two parameters

Set $X_i=\max(|x_i|,|y_i|)$, $l_i=\log X_i$, $l=\max l_i$ and $L=\log(8n\lceil G\rceil)$. Use the normalized divisor norm $\|v\|=n^{-1}\sum_{\mathfrak p}|v_{\mathfrak p}|\log N\mathfrak p$. Put $J_i=(a_i,b_i)$, $c_i=v(J_i/I)$ and $z_i=v((u_i)/J_i)$. Both arrays are nonnegative. The mean inequality gives $\|A(f)\|\le\frac12\log n$ and $\|c_i\|\le\frac12\log G$.

The root of the $i$th linear form is $r_i=[-b_i:a_i]$. Its absolute projective logarithmic height satisfies $h(r_i)\le\tfrac12\log(2G)$. Indeed the finite content is $J_i\subseteq I$, and the geometric mean of $\max(|a_i|,|b_i|)$ at the embeddings is at most $(NI)^{1/n}\sqrt{2G}$ by weighted AM–GM. One has
$$
                 l_i-L\le\|z_i\|\le l_i+L.
$$
The lower bound uses $X_i\le 2\sqrt G\exp(\|z_i\|)$ from the nonreal minor $a_i\bar b_i-b_i\bar a_i$. The upper bound follows from $|u_i|\le 2X_i\max(|a_i|,|b_i|)$ at each embedding. [Single-pencil height bounds](PACKET_PENCIL_INTERPOLATION.md#the-norm-form-and-its-discriminant)

If $\tau r_i=r_i$, then $u_i/a_i$ is $\tau$-fixed and that pencil contributes the known constant $P A(a_i)$. If both are stationary return their signed sum. For an active pencil,
$$
             \|\min(z_i,\tau z_i)\|\le\log(2G)\le L.
$$
The minor $D_i=a_i\tau b_i-b_i\tau a_i$ is nonzero. The identities for $x_iD_i$ and $y_iD_i$ in terms of $u_i,\tau u_i$ and primitivity show the gcd ideal of the normalized words divides $(D_i)/(J_i\tau J_i)$. The normalized log norm of this last ideal is at most $\log(2G)$ by weighted Cauchy–Schwarz. Thus $\|Pz_i\|=\|z_i\|-\|\min(z_i,\tau z_i)\|\ge l_i-2L$. If just one pencil is active, its projected mass is bounded by the target and the stationary source masses plus its own content. Hence $l_i\le5L$, and exhaustive search suffices.

Assume both are active. Set $\delta=1$ when $e_1=-e_2$ and $\delta=\tau$ otherwise. Since $P\tau=-P$, the hypothesis gives $e_1 P A(f)=P(A(u_1)-\delta A(u_2))$. Thus $\|P(z_1-\delta z_2)\|\le2L$. The preceding bounds imply $|l_1-l_2|\le6L$. Subtract the componentwise minimum with its $\tau$-translate from each of $z_1,\delta z_2$. The resulting nonnegative arrays $w_1,w_2$ each occupy at most one site of a two-element orbit and vanish on fixed sites. On each orbit,
$$
 \|P(w_1-w_2)\|=\|w_1\|+\|w_2\|-2\|\min(w_1,w_2)\|.
$$
The subtracted arrays are $\tau$-fixed. Therefore $\|\min(z_1,\delta z_2)\|\ge(l_1+l_2)/2-3L\ge l-6L$. Discarding the unique dyadic prime loses at most $L$ by the self-minor bound. Denote the remaining mass by $\Gamma$. Then $\Gamma\ge l-7L$.

Let $d_i=[\mathbb Q(r_i):\mathbb Q]$ and $d=[\mathbb Q(r_1,\delta r_2):\mathbb Q]$, using the coordinate ratios. Within the cyclic group $\langle5\rangle$ of order $n/2$, every nontrivial subgroup contains $\tau$. Hence $n/2\le d_i\le d\le n$. For $d<1024$ one may enumerate the original ball through $n g_I$ in bounded dimension and output its projections. The mean inequality gives $q(x)\ge g_I$ for every nonzero $x\in I$. Exact LLL and sphere enumeration then cost $2^{O(n^2)}\operatorname{poly}(S)$, an absolute constant factor times polynomial bit work in this case. We henceforth take $d\ge1024$.

## Recovering a parameter from repeated local roots

For each odd $p$, choose a place of $K$ above $p$. Locally normalize projective coordinates by making the smaller valuation zero. A match at depth $h$ means that the determinant with the primitive rational pair vanishes modulo $p^h$. All these extensions at odd $p$ are unramified. Write $m_{i,p,h}$ for the number of distinct conjugates of $r_i$ matching $s_i$. Its value is independent of the chosen place. Set
$$
 C_i=\sum_{p,h:m_{i,p,h}\ge2}m_{i,p,h}\log p,\qquad \epsilon=1/32.
$$
These quantities occur only in the coverage proof. The search always computes both individual lists.

Use the rational residue trees of the primitive norm form at its discriminant primes. Every node $v$ containing at least two conjugates receives its multiplicity $m_v$. Pair determinants give $V_i=\sum_v m_v^2\log p_v\le2d_i^2 L$. We use the following interpolation rule also for other nonnegative integer node weights $t_v$. Insert any missing ancestors with weight zero. At each node require the substituted dehomogenized polynomial to have all coefficients divisible by $p$ to the sum of the weights on the path. Moving from parent to child translates the parent polynomial and scales the indeterminate by $p$. Its coefficient of degree $j$ thus needs at most $(t_v-j)_+$ additional powers. The logarithm of the coefficient lattice index is at most $\sum_v t_v(t_v+1)\log p_v/2$. Either projective chart gives the claimed valuation on every rational parameter reaching the node. [Tree construction and interpolation](PACKET_PENCIL_INTERPOLATION.md#interpolation-for-every-height)

Take degree $k=\lfloor d_i/128\rfloor$. LLL gives a nonzero homogeneous integer polynomial with log Euclidean coefficient length at most $k\log(2)/2+V_i/(k+1)$. At $s_i$ its integer value has log absolute value, if nonzero, at most this bound plus $k l_i+\tfrac12\log(k+1)$. If $C_i\ge\epsilon d_i l_i$ and $l_i>20000L$, the forced divisibility exceeds this bound. Indeed $d_i/(k+1)<128$ and $\epsilon-1/128=3/128$. Factor the polynomial and retain all its rational projective roots. Two large cluster masses therefore give both parameters directly.

Suppose one parameter has been recovered and the other has small cluster mass. Factor the recovered word's normalized ideal, exchanging the roles of the pencils and conjugating by $\delta$ as required so the common divisor has mass $\Gamma$. For every odd prime power $\mathfrak p^h$ in that ideal (all depths through the valuation), compute the rational projective class modulo $p^h$ of the other algebraic root at $\mathfrak p$, if one exists. A locally unit coordinate supplies a chart. Whether the quotient lies in the image of $\mathbb Z/p^h$ and its preimage are ordinary integer lattice problems. Retain the node only if exactly one of its $d_o$ distinct conjugates matches there. Add $f_{\mathfrak p}/n$ to its weight $w_v$, where $f_{\mathfrak p}$ is the residue degree. The rational class and the count of matching conjugates can also be tested by reducing the normalized conjugates one at a time.

One has $w_v\le1/d_o$. Indeed, even if the recovered ideal is ignored, at each place at most one of the $d_o$ conjugates matches this rational class. The sums over all places, weighted by residue degrees, are the same for each conjugate. Their total is at most $n$. Also $\sum_v w_v\log p_v\le l+L$, since the recovered ideal pays for each retained layer. Consequently $M_2=\sum_v w_v^2\log p_v\le(l+L)/d_o$. The actual path of the other parameter receives mass at least
$$
       \Gamma-C_o/d_o \ \ge\ (1-\epsilon)l-7L .
$$
At a discarded multiple-contact layer the total contribution over the other root's places, even without the known-ideal restriction, is $m_{o,p,h}/d_o$ by the same double count. Thus this loss includes every discarded common contact.

Apply the interpolation rule with integer weights $nw_v$, degree $k=n/4$. The log index is at most $n^2M_2$ since $u(u+1)/2\le u^2$ for integral $u\ge0$. The actual integer evaluation has divisibility of logarithm at least $n((1-\epsilon)l-7L)$. Its nonzero archimedean bound is $k l+\tfrac12\log(k+1)+k\log(2)/2+4n(l+L)/d_o$. For $d_o\ge512$ and $l>20000L$ the former is strictly larger. The rational roots therefore recover the missing parameter. This branch uses the computed known word and requires no bound on the numerical value of its parameters. The interpolation coefficient bound and the rational root bound give polynomial bit length for those parameters and their ideal factors.

## Recovering two parameters from simultaneous contacts

Let $\Omega$ be the $d$ distinct conjugates of $(r_1,\delta r_2)$. For a rational parameter pair, put $N_{p,h}$ equal to the number of members of $\Omega$ matching in both coordinates at depth $h$. At odd primes,
$$
                  \sum_{p,h} N_{p,h}\log p=d\Gamma.
$$
Indeed each orbit point has $n/d$ lifts to full embeddings, and a prime of residue degree $f_{\mathfrak p}$ has $f_{\mathfrak p}$ embeddings into the chosen local algebraic closure. If $N_{p,h}>1$, some coordinate $i$ has at least two distinct conjugates matching, and $N_{p,h}\le(d/d_i)m_{i,p,h}$. When both $C_i<\epsilon d_i l_i$, this gives
$$
 \sum_{p,h:N_{p,h}>0}\log p
 \ \ge\ d(\Gamma-C_1/d_1-C_2/d_2)
 \ \ge\ d((1-2\epsilon)l-7L).
$$
Any integral bihomogeneous form that vanishes on $\Omega$ has evaluation divisible by $p^h$ at every such match. This uses a unit chart in each coordinate, and $N_{p,h}>0$ holds on an initial interval of depths for each $p$. Consequently every such form of total bidegree at most $0.8d$ and log coefficient $\ell^1$ norm at most $20dL$ vanishes at the actual rational pair if $l>20000L$.

We construct these forms using absolute heights to allow large coefficients at individual complex embeddings. In a rectangle of bidegree $(k_1,k_2)$ with $R=(k_1+1)(k_2+1)$ monomials, compute the integer lattice of forms vanishing at the given algebraic pair by exact arithmetic in $K$. Its rank $b$ is at least $R-d$. Its Euclidean log covolume in its own real span is at most
$$
             d\big(k_1h(r_1)+k_2h(r_2)+\tfrac12\log R\big).
$$
To see this, span the rational equation space by a maximal independent set of conjugate evaluation rows over $K$. Their wedge is a scalar multiple of the rational primitive Plücker vector. Its absolute logarithmic height, with Euclidean archimedean norm and maximum finite-place norm, equals the log length of that primitive integer vector by the product formula. Archimedean Hadamard and the finite-place minor bound give the displayed estimate by summing the absolute heights of the chosen rows. Complementary primitive minors give the same covolume for the integer kernel. LLL therefore yields a nonzero form of log Euclidean length at most $b\log(2)/4+(\log\operatorname{covol})/b$ if $b>0$.

First take $t=\lceil2\sqrt d\rceil$ and $(k_1,k_2)=(t,t)$, so $4d\le R\le5d$. Factor the resulting $F_0$ over $\mathbb Q$ and keep a primitive rational irreducible factor $H$ vanishing at the pair. Compute factors in the finite charts and bihomogenize to their own bidegrees. Both coordinates of the algebraic pair are finite and nonzero. Neither a univariate factor nor a chart boundary can contain it since $d_i\ge d/2>t$. One has $\log\|H\|_1\le20dL$. Explicitly the substitution $(X,Y)=(T^{t+1},T)$ separates all coefficient positions of each factor and of $F_0$, and gives univariate degree less than $(t+1)^2$. The Mahler measure of each primitive integer factor after substitution is at most $\|F_0\|_1$, by multiplicativity and the lower bound one for a nonzero integral polynomial. The sum of its absolute coefficients is at most $2^{(t+1)^2}\|F_0\|_1$. The LLL estimate with $R-d\ge3d$, $h(r_i)\le L/2$ and $R\le5d$ gives the stated bound with room. The total bidegree of $H$ is at most $2t<0.8d$.

If the bidegree is $(1,1)$, the irreducible rational form describes the graph of an invertible rational projective transformation $S$. Its image of $r_1$ is $\delta r_2$. Write $G_i(X,Y)=a_iX+b_iY$. For any rational matrix representing $S$, the linear form $(\delta G_2)\circ S$ equals $cG_1$ for a computable $c\in K^*$ since they have the same root. At primitive rational pairs on this graph the actual two word values consequently satisfy $\delta u_2=c\lambda u_1$ with $\lambda\in\mathbb Q^*$. Rational scalars have $\tau$-fixed divisors. Include the single computable output
$$
                       e_1 P\,v\big((\delta I)/(cI)\big).
$$
This covers the entire graph regardless of the sizes of its parameters.

Otherwise choose the second coordinate to be one in which $H$ has degree $b_2\ge2$, exchanging the two variable roles for this construction if needed. Set $T=\lceil 3d/(2b_2)\rceil-1$. In the rectangle $(T,b_2-1)$ we have $1.5d\le R\le2d$, and $T+b_2-1<0.8d$. For the latter inequality use convexity of $3d/(2b)+b-1$ on $2\le b\le t$ and check both endpoints, using $t\le2\sqrt d+1$ and $d\ge1024$. The kernel rank is at least $d/2$. The same LLL estimate gives a form $W$ of log coefficient $\ell^1$ norm at most $20dL$. It cannot be divisible by $H$ because its second degree is smaller. Thus the nonzero forms $H,W$ are coprime and have only finitely many common points in $\mathbb P^1\times\mathbb P^1$. Enumerate their rational joint roots using resultants, univariate factorization, substitution and the chart boundaries. Both forms vanish at the actual large rational pair by the preceding divisibility bound. Return the signed projected sums of words for all enumerated pairs.

Finally scan both primitive pairs directly when $X_1,X_2\le (8n\lceil G\rceil)^{20010}$. Outside this rectangle $l>20010L$, so comparability gives $l_i>20000L$ for both pencils. Run all the interpolation branches without testing the unknown masses. The individual lists have polynomial size, the known-ideal trees have polynomial bit size, and the coprime intersection has polynomial degree. Rational and number-field arithmetic, polynomial factoring, HNF and LLL involve polynomial-size matrices and polynomial-bit coefficients. Factor principal ideals for the returned projections, amplifying the factoring calls to the desired common success probability. The small rectangle has polynomial size in the *numerical* input energy ratio $G$ and $n$, with an absolute exponent. Coverage still requires that the signed top projection actually be represented by the two given pencils.
