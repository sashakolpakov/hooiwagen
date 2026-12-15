# Exact shortest vectors with hidden cyclotomic filters of arbitrary height

**Alexander Kolpakov — Advent 2026**

Suppose we know how to measure a lattice vector and to rotate it, but the basis in which it splits into two shorter blocks is hidden. Can we recover the blocks and tell which vectors have least length? We study this question in a tower of cyclotomic fields.

For a power of two $n$, let $K_n=\mathbb Q(\zeta_{2n})$, where $\zeta_{2n}$ has order $2n$. The marked input consists of a positive integral Gram matrix $G$ and the matrix for multiplication by $\zeta_{2n}$ on the same lattice. We seek every nonzero vector of least squared length $x^{t}Gx$. Write $\operatorname{av}$ for the average over the embeddings of the field. Choosing a rational field basis identifies the lattice with a fractional ideal $I$ and its squared length with $\operatorname{av}(\alpha x\bar x)$ for a totally positive $\alpha$. Multiplying the metric by a filter means multiplying this $\alpha$ by the indicated field element.

At a binary step of degree $m$, a positive filter of the form
\[
  f=A+B\theta_a,\qquad \theta_a=\zeta_{2m}^{\,a}+\zeta_{2m}^{-a}
\]
couples the even and odd coefficient blocks. The problem here is to recover the entire sequence of these filters from the marked Gram. The integer coefficients, their bit lengths and the odd exponents may differ at every step. The test below reads the coefficient ratio using ordinary integer rational reconstruction. Its cost is polynomial in the written input length.

Write \(X_m=\zeta_{2n}^{\,n/m}\) and \(R_m=\mathbb Z[X_m]\) for each
power of two \(m\) dividing \(n\). At every step down the tower the
new generator is \(X_m^2\). The precise promise is as follows.
For some dyadic \(e\leq d\), there are a fractional ideal \(J\) of
\(R_e\), a nonzero \(c\in K_n\) and a totally positive real element
\(\beta\in K_e\) such that
\[
 I=cJR_n,\qquad
 \alpha c\bar c=\beta\!
 \prod_{m=2e,4e,\ldots,n}
 \bigl(A_m+B_m(X_m^{a_m}+X_m^{-a_m})\bigr).
\]
Here \(JR_n\) consists of sums of products of an element of \(J\) and
an element of \(R_n\); a fractional ideal is an ideal after multiplication
by a common integer denominator. Total positivity means that every
real conjugate is positive. The unknown \(c\) accounts for the choice
of coordinates. The matrices tell us how to take an inner product and
how to rotate a vector. They need not tell us a basis of \(J\), any of
the factors, or even the degree \(e\).

**Theorem.** Under this promise, suppose each outer filter has \(B_m\ne0\) and \(A_m\ge3|B_m|\). A deterministic classical algorithm finds the complete shortest shell in
\[
                  2^{O(d)}\operatorname{poly}(\text{written bits}).
\]
It needs only the Gram and scalar action, and may use an upper bound on $d$. One may absorb common positive rational factors in the base metric, so normalize each pair to coprime integers with $A>0$. The small levels through degree eight can be absorbed in the base at constant cost. The case $d=O(\log n)$ gives polynomial time, and $d=O(\log^2 n)$ gives the literal bound $n^{O(\log n)}\operatorname{poly}(\text{written bits})$. At the boundary $A=3|B|$, mixed-block minimizers must be retained; the proof below enumerates them with polynomial overhead. The theorem still requires the stated tower structure and does not cover arbitrary invariant metrics. [Fixed-coefficient theorem](HIDDEN_TRINOMIAL_TOWER_SVP.md) · [Earlier quantum descent](RECURSIVE_NEAR_ISOMETRY.md)

## An integer congruence from an ideal

Write \(X=\zeta_{2n}\), let \(S\) be its supplied matrix and put
\(\langle b,c\rangle=b^tGc\). Each pair of input basis vectors gives
an element of \(R_n=\mathbb Z[X]/(X^n+1)\) by the formula
\[
 h_{ij}=\sum_{k=0}^{n-1}\langle e_i,S^ke_j\rangle X^k.
\]
To see what the calculation measures, choose any nonzero rational
vector \(b\) and identify \(S^k b\) with \(X^k\) for \(0\le k<n\).
These vectors are a rational basis because \(X^n+1\) is irreducible.
Writing the input lattice in this basis gives the fractional ideal \(I\),
a full integer lattice in \(K_n\) stable under multiplication by \(X\).
If \(e_i\) maps to \(x_i\), then \(h_{ij}=\alpha x_i\bar x_j\).
Indeed the average of \(X^j\) vanishes for \(0<|j|<n\), so
\(\operatorname{av}(tX^{-k})\) extracts the coefficient of \(X^k\)
in \(t\). Applying this to \(t=\alpha x_i\bar x_j\) gives precisely
the displayed inner product. The integer span of all these products
is \(V=\alpha I\bar I\), since the \(x_i\) form an integer basis of
\(I\). Thus the coefficient columns of the \(h_{ij}\) give a basis for
\(V\) by Hermite normal form, even when a generator of \(I\) is unknown.
The ideal quotient \(U/W\) consists of those field elements \(t\)
for which \(tW\subseteq U\). At a promised outer level \(V=(f)W\)
with \(\tau W=W\), since the remaining value ideal extends from the
field fixed by \(\tau\). Thus \(W\) cancels in \(V/\tau V\).

At degree $m$ put $R=O_{K_m}$ and let $\tau$ negate $\zeta_{2m}$. Initially the public value ideal is $V=\alpha I\bar I$; at subsequent levels use the contracted ideal defined below. On a true level $V/\tau V=(f)/(\tau f)$. Put $D_0=V/\tau V$ and $P=(R+D_0^{-1})^{-1}=R\cap D_0$, its integral numerator in lowest terms. These are lattice operations on fractional ideals. At an odd prime dividing both $f$ and $\tau f$, their sum and difference would give $A=B\theta_a=0$ in the residue field. But $\theta_a$ is a unit away from two, as $1+\zeta_{2m}^{2a}$ has only dyadic divisors. Coprimality excludes this possibility. At the dyadic prime $\mathfrak p=(1-\zeta_{2m})$, $\theta_a$ has valuation two. Since $m\ge16$, the common valuation of $f,\tau f$ is $\delta=0$ when $A$ is odd and $\delta=2$ when it is even. Thus $P=(f)\mathfrak p^{-\delta}$.

At degree \(m\ge16\), write \(x=X_m\). The ring is
\(\mathbb Z[x]\) with \(x^m=-1\). Modulo \(1-x\) this gives
\(\mathbb F_2\). Moreover \(2=\prod_{j\ {\rm odd},\,1\le j<2m}(1-x^j)\).
Every factor has norm two and belongs to \((1-x)\), so each generates
that same prime ideal. For odd \(a\), \(\theta_a=x^{-a}(1+x^{2a})\).
The exponent \(m+2a\) is twice an odd integer, so
\(1+x^{2a}=1-x^{m+2a}\) generates the same ideal as \(1-x^2\).
Indeed these are conjugates in the half field, where each generates
the unique prime over two by the preceding product argument.
Now \(1-x^2=(1-x)(1+x)\) has valuation two upstairs.
This explains exactly the dyadic factor removed from the integral
numerator when \(A\) is even. The real subring is also explicit.
Comparing coefficients under conjugation expresses any real integer
as an integer combination of \(1\) and \(x^j+x^{-j}\).
These sums are polynomials in \(x+x^{-1}\) by the recurrence
\(t_{j+1}=t_1t_j-t_{j-1}\). An odd winding is a field automorphism,
so the same description holds with \(x^a+x^{-a}\).

In the real field $T=\mathbb Q(\theta_a)$, $P$ is extended from $P_+=(f)(\mathfrak p\cap O_T)^{-\delta/2}$. The quotient $O_T/P_+$ is generated by ordinary integers as a ring. Indeed $B$ is invertible modulo its cardinality, since a prime dividing $B$ cannot divide $f$. In the quotient $\theta_a=-A/B$, and $O_T=\mathbb Z[\theta_a]$. Therefore its cardinality is exactly the positive generator $D$ of $P\cap\mathbb Z$. In particular
\[
 D=N_T(f)/2^{\delta/2}\ \ge\ (\sqrt5 A/3)^{m/2}/2
                                      >(A/2)^{m/2}/2.
\]
Indeed $\tau$ pairs $\theta_a$ with $-\theta_a$, so the paired product divided by $A^2$ is at least $1-4B^2/A^2\ge5/9$. This geometric-mean bound replaces the stronger pointwise bound used at $A\ge4|B|$. On a false input the algorithm can test that $P_+R=P$ and the quotient has order $D$ before using the reconstruction. On all inputs it verifies the final ideal equality.

## Reconstructing and distinguishing the filters

For every odd $a$ modulo sign, compute the residue of $-\theta_a$ as an integer $r\bmod D$ by integer linear algebra. If it has no such representation, reject. Set $H=\lfloor2(2D)^{2/m}\rfloor$, computed by integer powers. A genuine pair satisfies $A,|B|\le H$ and $A\equiv rB\bmod D$. Since $A\ge3$ and $m\ge16$, the preceding bound gives $D\ge625/2$, hence $D\ge313$. Thus $2H^2\le8(2D)^{1/4}<D$. Enforce these inequalities or reject. Ordinary continued fractions find the sole reduced fraction in this box: $(rB-A)/(DB)$ differs from $r/D$ by $|A|/(D|B|)<1/(2B^2)$, so its reduced form is a convergent. Its denominator is $|B|$ because $\gcd(A,B)=1$. Test signs against the normalization, the dominance inequality, and the exact equality \((f^{\prime})/(\tau f^{\prime})=V/(\tau V)\) for the proposed filter \(f^{\prime}\). The search is polynomial in $\log D$, including failed exponents.

Even different exponents and coefficient pairs cannot produce two distinct passing field elements. For two passing filters their principal ideals differ only by $\mathfrak p^{\delta'-\delta}$. Orient the quotient $\gamma=f'/f$ to be integral, so $N_K\gamma$ is 1 or 4. All its embeddings are positive. Choose real $s$ with
\[
 \frac BA=\frac{s}{1+s^2},\qquad
 q=|s|\le q_0=\frac{3-\sqrt5}{2},\qquad
 f=\frac{A}{1+q^2}|1+s\zeta_{2m}^{\,a}|^2.
\]
For the $m$ roots $z^m=-1$, the convergent geometric series gives the finite Poisson identity
\[
 \operatorname{av}_{z^m=-1}\frac{z^j}{|1+sz|^2}
   =\frac{(-s)^j-(-s)^{m-j}}{(1-q^2)(1+q^m)}
                  \qquad(0\le j<m).
\]
The constant coefficient is at most $1/(1-q^2)$. Every other numerator has absolute value at most $q$. Also
\[
             \operatorname{GM}(f)
                =\frac{A}{1+q^2}(1+q^m)^{2/m}.
\]
An odd winding permutes these roots. Reindex so the first filter has winding one, and write $q'$ for the analogous parameter of the second filter. The constant and odd Fourier coefficients, followed by the norm comparison, give
\[
 \begin{aligned}
 \operatorname{av}(\gamma)
 &\le (N_K\gamma)^{1/m}
       \left(\frac{1+q^m}{1+(q')^m}\right)^{2/m}
       \frac{1+(q')^2+2qq'}{1-q^2}\\
 &\le 4^{1/m}(1+q_0^m)^{2/m}
       \frac{1+3q_0^2}{1-q_0^2}
       \le1.835631619<2 \qquad(m\ge16).
 \end{aligned}
\]
The strict bound does not depend on numerical quadrature: use $q_0^2<73/500$, $4^{1/m}<11/10$, and $(1+q_0^m)^{2/m}<1000001/1000000$. Their product with $719/427$ is less than two. The normalized trace of an algebraic integer in this dyadic power basis is its integer constant coefficient. Thus $\operatorname{av}(\gamma)=1$; AM–GM and $N_K\gamma\ge1$ force $\gamma=1$. Merge identical field elements returned by different parameter conventions.

Divide $V$ by the recovered principal ideal, contract to the half-field and verify extension back. There are $O(n)$ odd-winding comparisons in total. For the bit bound start with integral $V$ after clearing the Gram denominator. If $W=V/(f)$ passes the extension check, then $W=\tau W$ and $W=\mathfrak p^{-\delta}(V+\tau V)$. At odd primes its valuations stay nonnegative. Its dyadic valuation in the next field is $(v_{\mathfrak p}V-\delta)/2$ and stays at least $-2$. Each contracted ideal still contains the original rational integer ideal $V_{\rm initial}\cap\mathbb Z$: division by an integral principal ideal only enlarges an ideal. These inclusions give polynomial-bit HNF bases throughout, including failed terminal trials. The accumulated product has polynomial bit length since each coefficient bound comes from such an ideal and field heights add under multiplication. The stopping degree can be enlarged to eight if necessary.

## From the recovered factors to all minimizers

At a proposed outer level, the candidate \(f'\) must satisfy the
exact test \((f')/(\tau f')=V/(\tau V)\). Retain the current degree
as a possible base before trying to remove the next filter. After a
successful test save the factor and pass to
\((V/(f'))\cap K_{m/2}\), checking that its extension equals \(V/(f')\).
Stop this scan at the first failure or at degree eight. For \(n\leq8\)
use the input lattice directly. The uniqueness argument above permits
only one path. A useful bound on the arithmetic is obtained by taking
\(N\) to be the positive generator of \(V_{\rm initial}\cap\mathbb Z\).
At every saved level the valuation bounds give
\(NR_m\subseteq V_m\subseteq \tfrac12 R_m\). Hence
\(2N\tau V_m\subseteq NR_m\subseteq V_m\), so the reconstruction
modulus \(D\) divides \(2N\).

Try the saved degrees in increasing order. At degree \(s=n\) the base is the whole input. At a trial degree \(s<n\)
put \(E=K_s\), let \(\alpha_0\) be \(\alpha\) divided by the product of
the recovered factors above \(E\), and use \(\sigma(X_n)=X_n^{1+2s}\).
This generates the group fixing \(E\). For \(s\ge2\), repeated squaring of \(1+2s\) increases the
power of two dividing its difference from one by exactly one each
time, giving order \(n/s\) modulo \(2n\).
Set \(J'=I/(\sigma I)\) and \(w=\sigma(\alpha_0)/\alpha_0\).
Check \(J'\overline{J'}=wR_n\) first. For this totally positive \(w\),
[Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2) decide in deterministic polynomial time whether
\(J'=uR_n,\ u\bar u=w\), and return such a \(u\) if it exists.
Failure rules out this trial degree. For each root-of-unity multiple \(u\) of the returned generator, solve \(x=u\sigma x\) by rational linear algebra. Discard the trial multiplier if the solution space is zero. Otherwise choose one nonzero solution \(l\). The ratio of any two nonzero solutions is fixed by \(\sigma\), so the space is precisely \(lE\). Since \(l/\sigma l=u\), the quantity \(\alpha_0l\bar l\) is fixed by \(\sigma\). Intersect this space with
\(I\) by integer linear algebra. Check that the intersection and its
first \(n/s-1\) rotations are pairwise orthogonal in the new metric
and together span \(I\) over the integers.

For a promised trial, write \(I=cJR_n\) in the true base field. Then \(c/\sigma c\) generates \(J'\) with the required absolute square. All other such generators differ by an algebraic unit of absolute value one at every embedding. Such a unit is a root of unity: its powers have monic integer minimal polynomials of bounded degree and bounded coefficients, so only finitely many powers are distinct. Try all \(2n\) roots of unity as multipliers of the returned generator. The true choice fixes \(cE\); the coefficient blocks \(X_n^j cJ\) then span \(I\) and are orthogonal, since the relative trace of \(X_n^{i-j}\) vanishes for \(0<|i-j|<[K_n:E]\). Any trial passing those same two checks gives an actual decomposition on which the ascent below is valid.

Only after these checks does the algorithm enumerate vectors in the base. The true base passes, with the levels through eight absorbed
when necessary. Thus the first successful degree is at most
\(\max(8,e)\). [Micciancio and Voulgaris, Theorem 3.1 and Corollary 3.2](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf#page=8)
compute the vectors defining the Voronoi cell in time \(2^{O(s)}\)
up to polynomial bit cost. Every shortest vector \(v\) defines a
facet: at \(v/2\) the origin and \(v\) are the only nearest points,
by the triangle inequality and its equality case. Keeping all
least-length entries therefore gives the full base shell.
Throughout the ascent retain vectors in the input coordinates.
In these coordinates multiplication by \(X_m\) is the known matrix
\(S^{n/m}\), so each retained \(u+X_m v\) can be returned directly.

Reinsert the filters one level at a time. Put $X=\zeta_{2m}$, $Y=X^2$, $a=2h+1$, $\epsilon=\operatorname{sign}(B)$, and let $q_-$ be the preceding child metric, with minimum $\mu_-$. Write a word as $x=u+Xv$. The two child rotations $U=Y^{h+1}$ and $W=Y^{-h}$ are distinct isometries, and completing squares gives
\[
 \begin{aligned}
 q_f(u+Xv)={}&(A-2|B|)\bigl(q_-(u)+q_-(v)\bigr)\\
 &+|B|\bigl(q_-(u+\epsilon Uv)+q_-(u+\epsilon Wv)\bigr).
 \end{aligned}
\]
If both blocks are nonzero, their first two energies sum to at least $2\mu_-$. At least one of the last two words is nonzero because $(U-W)v\ne0$. Hence
\[
                 q_f(u+Xv)\ge(2A-3|B|)\mu_-\ge A\mu_-.
\]
Pure child minima have energy $A\mu_-$. If $A>3|B|$, only those two pure positions minimize. At $A=3|B|$, equality requires $q_-(u)=q_-(v)=\mu_-$ and either $u=-\epsilon Uv$ or $u=-\epsilon Wv$. For every listed child minimum $v$, test these two partners at the exact physical energy. Together with the two pure positions there are at most four candidates per child minimum. Through the tower the shell grows by at most $[K_n:E]^2$, so listing all mixed ties fits the claimed complexity.

The boundary is sharp for the pure-block conclusion. In the degree-eight child take $(1-Y)O_{K_8}$ with coefficient metric, whose minimum is two. At degree sixteen take winding $a=1$. The mixed word $(X-1)(1+X^2)$ then has energy $4A-6B$ for $B>0$, while the pure minimum is $2A$. It ties when $A=3B$ and is shorter when $2B<A<3B$. This is not a lower bound against other algorithms below the stated dominance condition.

## Scope, prior work and checks

Write $g=(\det G)^{1/n}$ for the squared determinant scale, $\mu$ for the squared minimum, and $d_E=[E:\mathbb Q]$ for the actual base degree. The choice $(A,B)=(4,1)$ at every level already gives a family whose normalized minimum grows as $(n/d_E)^{0.10003\ldots}$ times the normalized base minimum. The older quantum algorithm and this growth calculation are in the repository. Its per-level hypotheses also cover arbitrary-height factors with $A\ge4|B|$. The fixed-coefficient classical theorem already supplies the hidden-base recovery, and earlier hidden-band recognition handles a single narrow free profile of arbitrary height. Here the ideal quotient isolates each filter, rational reconstruction reads its unknown coefficients, and uniqueness across windings prevents branches from accumulating. The additional $A\ge3|B|$ argument prices the mixed boundary ties. [Earlier quantum theorem](RECURSIVE_NEAR_ISOMETRY.md) · [Fixed-coefficient classical theorem](HIDDEN_TRINOMIAL_TOWER_SVP.md) · [Hidden-band recognition](HIDDEN_BAND_METRIC_RECOVERY.md)

For the constant $(3,1)$ tower, the minimum multiplier is three and the determinant-scale multiplier at degree $m$ is
\[
 \frac{3+\sqrt5}{2}(1+q_0^m)^{2/m}.
\]
The product of the correction factors is bounded independently of the tower length. Consequently
\[
 \frac\mu g\asymp
 \left(\frac n{d_E}\right)^{\log_2(6/(3+\sqrt5))}
 \frac{\mu_{\rm base}}{g_{\rm base}},\qquad
 \log_2\frac6{3+\sqrt5}=0.19647867346\ldots .
\]
This is an unbounded normalized-minimum family under the stated structural promise, not a universal determinant-ratio guarantee.

The original four marked-input checks in degrees 16 and 32 recovered primitive coefficients of up to 259 bits. Of 48 winding trials, eight reached a bounded rational lift and four passed all checks. A separate full-Gram replay checked the complete signed shells on two fixed-coefficient towers. The arbitrary-height checks exercise coefficient recognition; the general prescribed-generator step and arbitrary nonprincipal-base guarantee rest on the proof. [Original recognition replay](../code/experiments/dyadic_winding_reconstruction.gp) · [Fixed-coefficient shell replay](../code/experiments/dyadic_metric_cascade.gp)

Four further cases were frozen for the $A\ge3|B|$ extension before their outcomes: two boundary filters, including negative $B$, and two with 128-bit $B$ and $A=3B+1$. All four recovered the correct field element, using 48 winding trials, eight bounded rational lifts and four acceptances. Only the dominance gate of the original recognizer was changed. An independent replication of the degree-sixteen boundary above found squared minimum six and exactly 256 signed minimizers: 112 pure even, 112 pure odd and 32 mixed. Direct physical enumeration and PARI agreed on the entire signed set. Of 112 even child roots, 16 had two mixed partners and 96 had none. The frozen archive retains the original source, protocol, failed trials and results; these are classical checks, not a run of a quantum algorithm. [Frozen extension archive and replay](research-audits/hidden-trinomial-tower/three-boundary/README.md)
