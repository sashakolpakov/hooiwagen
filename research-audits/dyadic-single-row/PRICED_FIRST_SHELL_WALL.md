# Finding the first change of a shortest-vector shell

Alexander Kolpakov

Let \(G_0,G_1\) be positive rational Grams in the same written integral basis of dimension \(D\). Supply the complete signed first shell \(S_0\) of \(G_0\). Along \(H_t=(1-t)G_0+tG_1\), the question is when the first vector **outside** \(S_0\) becomes shortest, including an isolated tie at \(t=1\). The procedure returns the exact first parameter and the whole shell there, or certifies that no new vector enters. It also identifies any initial vectors that cease to be shortest immediately after \(t=0\). A common dyadic mark is preserved, and the algorithm applies to ordinary Grams as well.

For a written positive Gram \(G\), put
\[
 A(G)=G+\operatorname{diag}_i\left(\sum_{j\ne i}|G_{ij}|-G_{ii}\right)_+,
 \qquad \kappa(G)=\min\{c:A(G)\preceq cG\}.
\]
Thus \(G\preceq A(G)\) and \(A(G)\) is signed diagonally dominant. The deterministic bit cost is \(D^{O(K)}\operatorname{poly}(\beta)\), with \(\beta\) the written input length including \(S_0\). At a finite first wall \(t_*<1\), take \(K=\max\{\kappa(G_0),\kappa(H_{t_*})\}\). For an endpoint-only wall or an empty answer use \(K=\max\{\kappa(G_0),\kappa(G_1)\}\). In particular \(K=O(\log D)\) gives strict quasipolynomial time. The algorithm computes and checks its comparators from the supplied Grams without knowing \(K\). It uses the exact complete-shell method of [signed-row basis packing](SIGNED_ROW_BASIS_SEARCH.md). The [existing Ryshkov-wall reduction](../../MARKED_RYSHKOV_WALL.md) studies first contact with a fixed numerical level. Here the reference energy moves with the original vectors.

## The predicate and the cost of the first overshoot

Write \(q_i(x)=x^tG_ix\), \(\mu_0=\min q_0\) on nonzero vectors, \(b=\min_{w\in S_0}q_1(w)\), and \(S_+=\{w\in S_0:q_1(w)=b\}\). Use \(s=t/(1-t)\) and \(G_s'=G_0+sG_1\), which has the same shortest vectors as \(H_t\). At every positive finite \(s\), the cheapest old energy is \(\mu_0+sb\), achieved by \(S_+\). A new word starts with \(q_0(x)>\mu_0\). It can meet this old level at finite positive \(s\) only when \(q_1(x)<b\), at the ratio
\[
 s_x=\frac{q_0(x)-\mu_0}{b-q_1(x)}.
\]
If \(q_1(x)=b\), it can enter at the endpoint alone. If \(q_1(x)>b\), it never meets the old level on the positive segment. The complete-shell test “some minimum lies outside \(S_0\)” is therefore monotone. At a finite first contact there are both old and new minima, and at every later finite parameter an outside word strictly beats all old ones. The old words in \(S_0\setminus S_+\) leave at \(0^+\), which is reported separately.

Clear both denominators by one positive common integer. Take \(C\ge1\) an integer upper bound on both maximum absolute row sums, \(M=\max(\mu_0,b)\), and \(N=2+4MC^D\). Since the positive integral endpoint determinants are at least one, each \(H_t\) has smallest eigenvalue at least \(C^{1-D}\). At a first contact \(H_t[x]\le M\), so both \(q_i(x)\le MC^D\). The finite ratio \(s_*\) has reduced numerator and denominator at most \(N\) and lies in \([1/N,N]\). These bounds have polynomial written bit length.

Starting at \(s=1/(2N)\), double until the first positive test or until a negative test at \(s\ge N\). In the latter case an endpoint lookup distinguishes a final tie from no change. A positive test with an old minimum still present gives \(s_*\) immediately. Otherwise bisect the bracket using the same predicate, until its width is strictly below \(1/(2N^2)\). Continued fractions of its midpoint recover the unique rational in the bracket with denominator at most \(N\). Recompute the full shell there and check both the old and entering vectors. This takes polynomially many queries. If the original question counts the loss of any old vector as a change, \(S_+\ne S_0\) already gives the immediate change at zero.

Padding is positively homogeneous, and its added diagonal is coordinatewise convex. Consequently \(A((1-u)P+uQ)\preceq(1-u)A(P)+uA(Q)\). Every point up to the first wall has padding factor at most \(K\), since it lies on the segment between its defining endpoints, up to positive scaling. At a probe \(s\in[a,2a]\) following a negative test at \(a>0\), one has
\[
 G_a'\preceq G_s'\preceq 2G_a'\preceq2A(G_a')\preceq 2K G_s'.
\]
Use the better of \(A(G_s')\) and the inherited upper comparator \(2A(G_a')\), checking the chosen sandwich by rational PSD tests and power-of-two doubling. In particular, price the first positive probe using the preceding **negative** probe. Keep that comparator for all bisections inside the original bracket. This avoids a potentially large padding factor past the wall. Before the first positive probe the automatic comparator always suffices. This proof places no restriction on the condition number of a remote endpoint beyond a finite first wall.

## An indecomposable unary endpoint with one dense first move

Let \(J\) be the signed negacyclic shift on the power basis of \(R=\mathbb Z[X]/(X^n+1)\), with \(n\ge8\) dyadic. Put \(k=n/4\), \(\epsilon=1/(100n^2)\), \(D_0=(I-J)^t(I-J)\), and choose
\[
 G_0=I,\qquad G_1=D_0+\epsilon(I-J^k-J^{-k}).
\]
The old shell consists of the signed coordinate axes. The smallest eigenvalue of \(D_0\) is \(4\sin^2(\pi/(2n))\ge4/n^2\), so \(G_1\succeq D_0-\epsilon I\succeq(399/400)D_0\). Words of \(D_0\)-grade at least four cost more than the old axis energy \(2+\epsilon\) at this endpoint and also exceed the old energy at every interior point by linearity. The image of \(1-X\) is the even coefficient-sum lattice, so its minimum has grade two. All grade-two preimages are the signed rotations of \(z_r=1+X+\cdots+X^{r-1}\), \(1\le r<n\). Indeed their images are the signed rotations of \(1-X^r\), accounting for all vectors \(\pm e_i\pm e_j\) with \(i<j\).

Write \(C_k(r)=\langle z_r,J^k z_r\rangle=(r-k)_+-(r-n+k)_+\), counting ordinary overlaps and subtracting wrapped ones. The endpoint energy is \(2+\epsilon(r-2C_k(r))\). It is uniquely minimized in \(r\) at \(r=n-k=3n/4\). Among the improving lengths \(r>1\), the first crossing maximizes \(C_k(r)/(r-1)\). This ratio vanishes until \(k\), increases strictly to \(n-k\), and decreases strictly afterwards. Thus
\[
 s_*=\frac{3k-1}{\epsilon(k+1)},\qquad t_*=\frac{s_*}{1+s_*},
 \qquad \mu(G_1)=2-\epsilon k.
\]
Exactly one new signed orbit enters, and that same orbit gives the entire endpoint shell. No other interior change follows, since its energies win at both ends of the remaining segment. The endpoint is ordinarily indecomposable. Its shortest rotations span rationally by irreducibility, and consecutive ones have inner product \(-\epsilon k\ne0\) at \(G_1\). Each minimum lies in a single summand of any ordinary orthogonal decomposition, so this connected spanning family lies in one summand. The wall itself has the connected spanning old axes.

The first challenger has \(G_0\)-energy \(3n/4\). The initial ball through this radius already contains every binary vector of weight \(n/2\). Along the segment, however, the old row slack is one and the endpoint row deficit is \(\epsilon\). Since \(G_1\succeq(4/n^2-\epsilon)I\), its padding satisfies \(A(G_1)\preceq2G_1\). Convexity gives padding factor at most two throughout. The first wall is therefore found in deterministic polynomial time without visiting the initial ball. The dense word also has the short fraction \((1-X^{3n/4})/(1-X)\).

## Exact finite checks

The finite checks enumerated the \(2n(n-1)\) signed grade-two images \(\pm e_i\pm e_j\), without selecting an interval or its length. For an image \(v\), the exact preimage satisfies \(x_0=(v_0-\sum_{j>0}v_j)/2\) and \(x_i=x_{i-1}+v_i\) for \(i>0\). Direct integer dot products and rational comparison of the first ratios and endpoint energies gave the following results. The spectral estimate above excludes all higher grades.

| \(n\) | First \(s_*\) | Endpoint minimum | Signed new words, all retained at endpoint | Initial energy of each |
|---:|---:|---:|---:|---:|
| 8 | \(32000/3\) | \(6399/3200\) | 16 | 6 |
| 16 | \(56320\) | \(12799/6400\) | 32 | 12 |
| 32 | \(2355200/9\) | \(25599/12800\) | 64 | 24 |
| 64 | \(19251200/17\) | \(51199/25600\) | 128 | 48 |

These are exact finite shell checks on the displayed path. General first-wall detection uses the conditional running time above. The endpoint descriptions in this example do not supply a universal bound on \(K\).
