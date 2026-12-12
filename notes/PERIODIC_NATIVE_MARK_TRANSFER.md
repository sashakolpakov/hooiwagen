# Exact native grade moments on a four-track cyclic transfer

Let $R=\mathbb Z[X]/(X^n+1)$, with $n=2m$ dyadic and $4\mid m$. The input contains an odd prime $p$ and a root $\omega$ of order $2n$. This note prices genuine native moments on a recognized family without a table of size $p$ or a supplied physical word. Exact output includes the occupation counts at every attained grade and the fixed-pivot moments used in the [phase decoder](NATIVE_PAIR_ORBIT_ALIAS.md).

## Recognize the transfer from the input

Put $Y=X^2$, $a=2b^2$ for a nonzero integer $b$, $Q=a^m+1$, and
\[
 W=Y^{m/4}-Y^{3m/4},\qquad g=X-bW.
\]
Check $p\mid Q$ and $\omega=b(a^{m/4}-a^{3m/4})\pmod p$. The first proposal for $a$ is the least positive representative of $\omega^2$. Test whether $a/2$ is a square and try both signs of $b$. The same test can use an odd power of $\omega$ and undo the resulting integral signed coordinate permutation. No word from the cap enters this test. Write $c=Q/p$. The cost below depends polynomially on $c$ as a numerical parameter.

In the $Y$ ring, $W=\bar W$ and $W^2=2$. The relative quadratic norm of $g$ is $a-Y$, since $g(-X-bW)=a-Y$. Its absolute norm is $Q$. Set $\hat\omega=b(a^{m/4}-a^{3m/4})$ in $\mathbb Z/Q$. Then $\hat\omega^2=a$, $\hat\omega^n=-1$, and $g(\hat\omega)=0$. Evaluation at $\hat\omega$ is onto $\mathbb Z/Q$ and its kernel has the same index as $gR$. Hence $R/gR\simeq\mathbb Z/Q$, by that evaluation. The native lattice $P$ is the preimage of the multiples of $p$ in this quotient. In particular $g$ itself gives an input cap $a+1$.

The $c$ cosets of $gR$ in $P$ have representatives $kp$, $0\le k<c$. The integer coefficient polynomial
\[
 U=(-X-bW)\sum_{j=0}^{m-1}a^{m-1-j}Y^j
\]
satisfies $gU=Q$. Therefore the chart of index $k$ consists exactly of words $f=gt/c$ with $t\in R$ in the coefficient residue class $t\equiv kU\pmod c$. These charts partition $P$ and present every physical word once. The fractional cosets and their full residue arrays are available before the grade computation.

## Price the capped charts in bit length

Search through an integral $B\le K(a+1)$. The spectral minimum of multiplication by $g$ is at least $\sqrt a-1$, since the embedded $X$ has magnitude one and $bW$ has magnitude $\sqrt a$. Consequently every affordable $t$ has $S=q(t)\le S_* = \lfloor c^2 B/(\sqrt a-1)^2\rfloor=O(c^2K)$. Integer squaring tests compute this floor exactly. Each coordinate of $t$ is in one progression of step $c$. Within the bounded radius it has $O(1+\sqrt K)$ options even when $a$ and $B$ are exponentially large.

Group physical indices by residue modulo $L=n/4$. Each of the $L$ packets has four tracks. Within a packet the operation $W=X^L-X^{3L}$ is $J_4-J_4^3$, where $J_4$ is signed circular shift. The original $X$ shift reads the previous packet on each track. Its wrap at the first packet applies the known twist $J_4$ to the terminal packet. Given current quotient packet $t'$ and previous packet $v$, the emitted physical packet is exactly $(v-bWt')/c$. It is integral by the fixed residue chart. To price possible successors, the packet energy bound is the four-dimensional ball around $Wv/(2b)$ in the quotient packet with squared radius $c^2 B/a$. Its coordinate intervals contain $O(1+\sqrt K)$ admissible values each. Scan these local possibilities and check their exact four-dimensional energy. This step does not inspect a whole physical word.

Pin only the four-coordinate terminal quotient packet. Starting at its twisted copy, transfer the allowed transitions and require the named terminal packet at the end. Each state records the current packet, accumulated squared quotient length, and emitted energy. Although the last coordinate is stored as a binary integer, it takes only polynomially many attained values. For the whole word,
\[
 c^2 q(f)=(a+1)S-2bD,\qquad D=\langle Xt,Wt\rangle.
\]
At a prefix the coefficient of $S$ has the same form, with the additional known difference between squared lengths of the initial twisted packet and the current packet. Indeed the preceding packets in the shift are precisely the current prefix with that replacement. The integer partial $D$ has magnitude at most $2S_*$ by Cauchy–Schwarz, using that the shifted prefix may include the initial packet and that $W$ acts by a similarity of scale $\sqrt2$. Thus the two scalar labels have at most $O((1+c^2K)^2)$ combinations. The protocol scans at most four-coordinate packet boxes, occupied state dictionaries and $c$ cosets. Its bit cost is polynomial in $n,c,K,\log(a+1)$. The case $c,K$ quasipolynomial gives quasipolynomial total cost. The pure-state version un-ranks by exact backward counts, and erases the coset and quotient path by recomputing $t=cg^{-1}f$ from the emitted word.

## Exact field marks from the same transitions

Every fixed product of physical digit marks can be attached locally to the emitted packet. The replay contracts all the field moments for one fixed pivot in a single pass. Write $u,v,w$ for the additive readings $f,\bar f,\sigma_3(f)$ of the emitted prefix. Keep its weighted count, the three first moments, and the three cross moments $uv,u^2,wv$. The site-zero packet multiplies by $f_0^2$, optionally also by a test of its magnitude. To update one cross moment, for example, add the packet readings $(u',v')$ by
\[
 \sum (u+u')(v+v')=\sum uv+u'\sum v+v'\sum u+u'v'\sum1.
\]
Use multiplication and reduction in the known cyclotomic ring for these displayed quantities. The first moments and the other cross moments update the same way. This adds a constant number of field operations per transition. The cumulative energy label enforces the literal requested grade and the closing condition enforces the original prime. At every grade the resulting mass and field sums have their exact integer normalization.

At a first shell with one signed orbit, the unmarked occupation is $2n$, giving an independent single-orbit certificate. The fixed-pivot mass $m_0$ and sums $H_0,A_0,A_1$ of $uv,u^2,wv$ give
\[
 C=(H_0/m_0)^2\overline{A_1/A_0}.
\]
The first-shell proof guarantees $A_0\ne0$. Use the exact field decoder and test every original word. For a mixture the transfer still prices all three sums exactly. One may try a pivot bin, verify any complete decoded orbit, and subtract just that orbit's moments from the genuine full-grade totals. A subsequent remainder with count $2n$ is again a certified single orbit. All pivot values to try can be collected from emitted first-packet digits during unmarked transfer, even when the numerical digit range is large. This is an exact readout strategy when it succeeds. It makes no claim that every mixture exposes an orbit in a pivot bin. Higher marked moments or direct un-ranking are available from the same transfer.

## Input-only controls

* At $(n,p,\omega)=(16,11763130845074473217,11760921391497905837)$ the input test discovers $a=242$, $c=1$. Through the input cap 243, the transfer counts only zero and 32 words of energy 243. It visits 254 count states and uses 286 transitions. A marked pass computes pivot mass 486. The field decoder takes the 32 branches at auxiliary prime 97 to precision $97^{63}$ and restores all 32 words. An independent spectral check after the acquisition leaves only signed monomials as the $g$ quotients through this cap.
* At $(16,113607841,11572141)$ the input test discovers $a=18$, $c=97$. The exact transfer has only zero and 64 words at grade 19. It prices the full moments and then tries the first two nonzero pivot magnitudes. Magnitude one fails the integral field normalization. Magnitude two has mass 24 and recovers a 32-word native orbit. Subtracting its contribution leaves a second exact 32-word orbit, which the same decoder recovers. The two orbits are disjoint and each reported word is physically checked at the original prime and grade. A separate exact reduced-basis search confirms all lower grades are empty in 941 nodes. No member of either orbit was used to build the transfer or its initial moments.

The exact counting transfer is conditional on recognizing the written arithmetic family with an affordable $c$. It establishes an instance class for genuine input-derived moments. A corresponding cheap supplier for an arbitrary native prime and root remains open. [Replay](../code/experiments/periodic_native_mark_transfer.py)

## An alternative when the written prime has a narrow expansion

For a polynomial numerical base $a$ and a polynomial numerical cap, there is a different certificate that need not enumerate $c$. Write $f=A(Y)+XB(Y)$ and $y=A+bWB$. Supply an integer polynomial $H(Y)$ with $H(a)=p\pmod Q$ whose coefficients have polynomial magnitude and whose shifts are within $w$ places of a multiple of $m/4$. This is an input-checkable certificate. The canonical base-$a$ digits of the integer $p$ give one candidate. Work with all base-$a$ words $T$ of length $m$ and one extra record $T=-1$. Their evaluations at $a$ represent every element of $\mathbb Z/Q$ once. The test is the ring equality
\[
 y-HT=(a-Y)h\quad\text{in }\mathbb Z[Y]/(Y^m+1).
\]
The evaluations of the left side at $a$ vanish precisely under the written equality for some integral $h$, since the index of $(a-Y)$ is $Q$. Multiplication by $p$ on $\mathbb Z/Q$ has image the native residues and kernel of size $p$. Each genuine word therefore has exactly $p$ witnesses $(T,h)$, with unique $h$ for each $T$. Divide the exact marked totals by $p$. This division also applies to signed marks.

The inverse of $a-Y$ in the coefficient maximum norm has operator norm at most $1/(a-1)$ by its geometric expansion. Thus each digit of $h$ has magnitude at most $((1+2|b|)\sqrt B+(a-1)\lVert H\rVert_1)/(a-1)$. Group positions by residue modulo $m/4$ again. The terms from $W$ are within one packet, the $h$ recurrence uses adjacent packets, and $HT$ uses at most $w$ preceding or following packets with signed wrap. Choose the $T,h,B$ digits, emit the uniquely forced $A$ digits from the equality, and price the cumulative emitted energy by a counter through the original cap. The active window and initial wrap labels have $O(w+1)$ digits on each of four tracks. This gives bit-polynomial work at fixed $w$ and quasipolynomial work at polylogarithmic $w$, with no numerical dependence on $c$ or $p$. The moments and exact fixed-grade normalized source follow from the same transfer. For coherent erasure, if the emitted word has $y(a)=kp\pmod Q$ with $0\le k<c$, its admitted $T$ evaluations are $k+jc$ for $0\le j<p$. Thus after computing the witness quotient $j$, the uniform extra register is independent of the physical word. The example $m=32,a=2,p=641$ has the written expansion $H=1+Y^7+Y^9$ with shifts within one place of a multiple of eight. The executable replay above tests the coset method. It does not test the larger redundant-witness transfer.

## A limit for one short-track principal chart on hard primes

Consider the broader chart $g=X-G(X^L)$, with $s=n/L$ polylogarithmic and arbitrary integral coefficients of $G$ of degree below $s$. Suppose $g$ is native, $c=|N(g)|/p$ is quasipolynomial, and the full coefficient radius parameter $B/\sigma_{\min}(g)^2$ is quasipolynomial, with $B\ge1$. These are sufficient budget parameters for the analogous coset and packet transfer. The last condition gives a lower bound on every embedded magnitude of $g$.

For each embedding $\eta$ of the lower field there are $L$ upper embeddings $\xi$ with $\xi^L=\eta$. The corresponding magnitude of $g$ is at least $|G(\eta)|-1$. At the other embeddings use $\sigma_{\min}(g)$. Hence if $|G(\eta)|>1$,
\[
 (|G(\eta)|-1)^L \sigma_{\min}(g)^{n-L}\le |N(g)|.
\]
For $2^{n/4}\le p<2^{1+n/4}$ these bounds imply that every embedded magnitude of $G$ is quasipolynomial in $n$. Parseval gives the same bound on its integer coefficients. Thus, at fixed polylogarithmic budgets, there are only quasipolynomially many such coefficient polynomials and their nonzero norms are independent of the input prime. Each norm has quasipolynomially few divisors in the hard interval. This rules out an all-input acquisition using only a single affordable chart of this form, even when candidate coefficients are initially allowed arbitrary heights. It does not rule out narrower transfers whose geometry comes from several coupled checks or from the exact conditioned grade.
