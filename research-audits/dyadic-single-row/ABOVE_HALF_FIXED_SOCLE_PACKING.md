# Fixed-socle hardness above half of the modulus precision

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) at dyadic degree \(n\), let \(\pi=1-X\), and put \(Q=2^k\). On a single row \(v-Hu=Q/\pi\bmod QR\), deciding whether the squared coefficient energy \(\|u\|^2+\|v\|^2\) is at most a supplied integer is strongly NP-complete even at exact identity-prefix precision
\[
 H=1\bmod 2^bR,\qquad H\ne1\bmod 2^{b+1}R,\qquad
 b=\frac{k}{2}+\frac{1-\epsilon}{4}\log_2 n+O(1)
\]
for every fixed rational \(0<\epsilon<1/2\). The output can have square \(Q\), with modulus and threshold polynomial in \(n\). In the main construction a public word attains the optimum of the leading binary objective. The exact Euclidean correction among its ties encodes the clique number of the source graph. The entire homogeneous first shell is explicit and cheaper than the affine class. The polynomial-time upper bounds start at \(b\ge k/2+(\log_2 n)/4\) for arbitrary affine minima and at \(b\ge\lfloor k/2\rfloor\) for the true-first comparison. [Upper bounds and earlier two-track transfer](FIXED_SOCLE_TWO_TRACK_CVP.md#how-many-initial-binary-digits-can-have-the-identity-slope)

## A prescribed clique number among translates

Start with a simple graph \(G\) on \(m\ge1\) vertices and a clique threshold \(1\le s\le m\). Set \(L=4(m+1)^3\) and take addresses \(a_i=i+Li^2+L^2i^3\) for \(0\le i<m\). The ambient dyadic \(n>12(1+\max a_i)\) will be enlarged below. Sums of three addresses agree modulo \(n\) only for equal multisets of indices. There is no modular wrap or base-\(L\) carry. The first three power sums determine the three elementary symmetric functions, hence the multiset of roots of the associated monic cubic. Padding by a common index gives uniqueness of two-sums as well.

Let \(D=\{a_i-a_j:\{i,j\}\in E(G)\}\) include both orientations. The Cayley graph on \(\mathbb Z/n\) with allowed differences \(D\) has clique number \(\omega(G)\). To see the converse to the address embedding, translate a Cayley clique to contain zero. Each other point has a unique ordered edge label \((i,j)\) and formal vector \(e_i-e_j\). Membership of the difference of two such points in \(D\) gives equality of two three-sums. The difference of their formal vectors must itself be \(e_h-e_l\) for an edge of \(G\). Two distinct such vectors have a vector of this form as their difference only if they share a head or share a tail. Any pairwise such family has a common head or a common tail. For instance, after two different tails occur at one head, every further vector must have that head. Restoring the common vertex recovers a source clique of the same size, including sizes one and two. This uses the circulant clique construction of Codenotti, Gerace and Vigna with addresses chosen in a dyadic group. [Codenotti, Gerace and Vigna, Theorem 1](https://www.sciencedirect.com/science/article/pii/S002437959810126X)

Write \(D_0=D\cup\{0\}\) and \(\ell=|D|\). We next construct a set \(P\) of any assigned size \(d\) satisfying
\[
       P\cap D_0=\varnothing,\qquad P-P=(\mathbb Z/n)\setminus D.       \tag{1}
\]
It suffices that \((d+1)(\ell+1)<n\), \(n\ge4(\ell+1)\), and \(d^2\ge12288n(\ell+1)^2\lceil\log_2 n\rceil\). Sample each site outside \(D_0\) independently with probability \(\theta=d/(16n)\) and leave all sites of \(D_0\) empty. Retain the sampled sites with no sampled \(D\)-neighbor. For each fixed \(v\notin D_0\), at least \(n-2(\ell+1)\) choices of \(a\) put both \(a,a+v\) outside \(D_0\). Their joint retention event depends only on \(a+(\{0,v\}+D_0)\). The two endpoints are distinct and nonadjacent, so the success probability is at least \(\theta^2(1-2\ell\theta)\ge\theta^2/2\). Each event support meets at most \(3(\ell+1)^2\) starts including its own, by taking differences in \(\{0,v\}+D_0\). Greedily choose at least \(n/[6(\ell+1)^2]\) starts with disjoint supports for each \(v\). This includes \(v=-v\).



Take as potential the number of displacements for which no selected test succeeds, plus the total number of sampled sites divided by \(d\). Its expectation is at most
\[
          n\exp\!\left(-\frac{d^2}{3072n(\ell+1)^2}\right)+\frac1{16}<1 .
\]
Fix sampling bits successively without increasing their conditional expectation. For each displacement, the conditional probability of all failures is the product of the conditional failure probabilities on its disjoint supports. A single test has conditional success probability zero if its required bits conflict with earlier choices, and otherwise the product of the Bernoulli probabilities of its required unset bits. The lists have polynomial size, and the product for each displacement refers to at most \(n\) independent bits of denominator \(16n\), giving deterministic polynomial bit time. The final sample has fewer than \(d\) points and a successful pair at every required displacement. Its retained points avoid \(D_0\) and all differences in \(D\). Enlarge the retained set to exactly \(d\), always avoiding \(D_0\) and the \(D\)-neighbors of previous points. At most \((d+1)(\ell+1)<n\) sites are forbidden. Existing differences persist and the nonempty final set supplies difference zero. This proves (1).

The maximum number of pairwise disjoint translates of \(P\) on the whole cyclic group is therefore \(\omega(G)\), since translates at different centers \(x,y\) are disjoint exactly when \(x-y\in D\). Earlier quasi-cyclic syndrome decoding reductions use an input-dependent board for allowed translations and two separate block-weight bounds. The present syndrome fills the whole group. [Wang, Wang and Wang, §§3–4](https://opencryptology.org/2026/3059.pdf#page=4)

## Physical energy at one fixed syndrome

Let \(c\) be the largest nonnegative even integer with \(4^c\le n^{1-\epsilon}\). Put \(\lambda=4^c\) and \(d=\lambda\). Double \(n\) until it also satisfies \(c\ge2\), \(n\ge m+8\), and the three size conditions of (1). This terminates at polynomial \(n\) for fixed \(\epsilon\) because \(\ell\le m^2\), \(n^{1-\epsilon}/16<\lambda\le n^{1-\epsilon}\), and \(1-2\epsilon>0\). Rationality of \(\epsilon\) permits exact integer comparisons. All the preceding construction is thus polynomial in the source size.

Write \(P\) also for its coefficient indicator. Let \(q\) be the least power of two greater than \(16n\), and take
\[
       M=q2^c,\quad Q=Mq,\quad
       C^{-1}=1+(q/2)P\bmod qR,\quad H=1+MC\bmod QR .
\]
Here \(C=1-(q/2)P\bmod qR\) is an explicit inverse and is the constant one modulo \(2R\). Hence \(b=\log_2 M\) is exact and \(2b-k=c\). Even \(c\) gives square \(Q\). The bounds on \(\lambda\) give the asserted formula for \(b\).

Every feasible pair is \(v=u+Mz\), \(z\in R\), with \(u=C^{-1}z+q/\pi\bmod qR\). Indeed division of the original congruence by \(M\) gives \(z=Cu+q/\pi\bmod qR\), and the unit \(C^{-1}\) fixes this socle element. Conversely all such lifts are feasible. Completing the square shows that the least energy for fixed \(z\), multiplied by \(2/q^2\), equals
\[
      \lambda\|z\|^2+
      4\sum_i\operatorname{dist}\big(z_i/q+e_i/2,\mathbb Z\big)^2,
      \qquad e={\bf1}+P(z\bmod2)\quad\text{over }\mathbb F_2.          \tag{2}
\]
The shift \(M/(2q)=2^{c-1}\) is integral. Negacyclic and cyclic multiplication agree modulo two.

Put \(x=z\bmod2\). At fixed \(x\), each even coefficient of \(z\) is optimally zero and each odd one is optimally \(1\) or \(-1\). Any larger representative saves at least \(4\lambda\) in the first term when replaced, while its sole circle term changes by at most one. The two signs tie since each \(e_i/2\) is zero or a half-integer. Thus (2) is equivalent **exactly** to
\[
       \lambda |x|+|e|+\frac{4}{q^2}|x|-\frac4q\,|\operatorname{supp}x\cap\operatorname{supp}e| .       \tag{3}
\]
Its first two terms have the public optimum \(n\), attained by \(x=0\). In fact, if \(w=|x|\) and site \(i\) is covered \(t_i\) times by the chosen translates, then \(\sum_i t_i=dw=\lambda w\) and
\[
             \lambda |x|+|e|=n+2\sum_i\lfloor t_i/2\rfloor.
\]
Every nonpacking costs more than \(n\) in (3), since the last term has absolute value at most \(4n/q<1\). For a packing, no center \(a\) of a translate is covered. For any other center \(a'\) the difference \(a-a'\) belongs to \(D\), and \(0\) handles its own translate. Both are excluded from \(P\) in (1). Therefore \(e_a=1\) at all centers. The exact value on a packing is \(n-(4/q-4/q^2)w\). The physical affine minimum before normalization is
\[
                         \boxed{\ \frac{q^2n}{2}-2(q-1)\omega(G)\ } .
\]
The integer cutoff \(q^2n/2-2(q-1)s\) answers the clique decision. A minimum gives a maximum packing by reading \((v-u)/M\bmod2\), and the address table recovers its source clique. All coefficients, the modulus, and the cutoff have polynomial numerical size. A bounded integral word gives an NP certificate.


For the homogeneous graph, \(z\ne0\) costs at least \(M^2/2>2q^2\). For \(z=0\), the condition is \(Cu=0\bmod qR\), so \(u\in qR\). The full homogeneous first shell consists of \((qa,qa)\) with \(a\) a signed monomial, at grade \(2q^2\). The displayed affine minimum is larger since \(n\ge m+8\) and \(q>16n\). Thus the fixed affine target lies on the more expensive side of the first-syndrome comparison throughout the reduction. The balanced case \(M=q\) with a unit normalized slope has different parameters. [Homogeneous discrepancy algorithm](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md)

The change by one pattern point has a distinct effect. If \(|P|\le\lambda-1\), the union bound \(|e|\ge n-|P|w\) in (3) gives cost at least \(n+(\lambda-|P|-4/q)w\). Hence \(x=0\) is the unique minimizing mask. If the construction of (1) is run instead at \(d=\lambda+1\), the leading weighted binary objective alone has minimum \(n-\omega(G)\). Indeed its value on any \(w\) translates is \(n-w+2\sum_i\lfloor t_i/2\rfloor\). Marking all but one covering translate at each occupied site deletes at most \(\sum_i(t_i-1)_+\le2\sum_i\lfloor t_i/2\rfloor\) distinct translates and leaves a packing. A maximum packing attains the lower bound. In this version the correction in (3) has magnitude at most \(4n/q+4n/q^2<1/2\), so rounding the scaled Euclidean optimum recovers that binary optimum.


For a finite arithmetic check of the tie formula, use \(n=16\), \(P=\{1,2,3,15\}\), \(q=512\), \(M=1024\) and \(\lambda=4\). Here \(P-P\) consists of zero and the signed differences one through four, and a maximum cyclic packing has three centers. Directly rounding the two physical coordinates at each site for all \(65{,}536\) binary masks gave first affine energy \(2{,}094{,}086\) on sixteen masks, in agreement with \(q^2 n/2-6(q-1)\).


## Quasipolynomial padding

For a fixed integer \(A>1\), choose \(\log_2 n=\Theta((\log_2(m+2))^A)\), rounded up to an integer, and take the largest even \(c\) satisfying \(4^c\le n/[8(m+1)^2]\). A sufficiently large constant in the padding handles all small inputs. Then \(n/[128(m+1)^2]<\lambda\le n/[8(m+1)^2]\). Both the fill condition and the disjoint-pair condition hold, since \(n/(m+1)^8\) eventually exceeds every constant times \(\log n\). The output and all construction work have size \(\exp(O((\log(m+2))^A))\). Its exact depth is
\[
 b=\frac{k}{2}+\frac{\log_2 n}{4}
            -\frac{\log_2(m+1)}{2}+O(1).
\]
Thus for every constant \(\delta>0\), a quasipolynomial-time solver for all unpromised inputs within \(O((\log n)^\delta)\) bits below the affine upper threshold would put NP in QuasiP. Take \(A\ge 1/\delta\) and compose the two quasipolynomial bounds. A bounded-error quantum solver instead puts NP in bounded-error quantum quasipolynomial time. The packing representation itself requires \(d\,\omega(G)\le n\). On a complete source graph this forces a loss of at least \((\log_2 m)/4\) bits relative to the upper threshold when \(d=\lambda\). Accordingly this padding does not give an \(O(\log\log n)\)-bit loss on all source graphs at quasipolynomial output size.
