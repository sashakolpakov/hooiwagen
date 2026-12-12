# A paired native quotient with one canonical carry

Let $R=\mathbb Z[X]/(X^n+1)$ and let $P$ be evaluation at an odd split prime $p$ and its specified primitive root $\omega$. The paired chart below prices original physical words directly on some inputs where both independent principal cofactors are large. It uses a rational root relation and a second row acquired in the actual Gaussian quotient. A canonical end carry removes the entire redundancy before the transfer starts.

## Input acquisition and the paired index

Try an odd power $\hat\omega_p$ of $\omega$ and coprime integers $a>b\ge1$ with $a/b=\hat\omega_p\pmod p$. A numerical budget $D$ on $a$ can be scanned in $O(n+D^2)$ modular trials after storing the root orbit. A successful reordering preserves the coefficient metric and can be undone on every word. Put $g=a-bX$, $Q=a^n+b^n$, and $\hat\omega=a/b\pmod Q$. The denominator is invertible and $p\mid Q$. Evaluation at $\hat\omega$ identifies $R/gR$ with $\mathbb Z/Q$: evaluation is onto and the norm of $g$ is exactly $Q$.

For $n$ even let $i=X^{n/2}$, and compute the two-dimensional integer lattice of $H=h_0+h_1 i$ satisfying $h_0+h_1\hat\omega_p^{n/2}=0\pmod p$. Reduce that actual Gaussian lattice. Use an acquired row if $h_0^2+h_1^2=p$ and $\gcd(Q,H(\hat\omega))=p$. The latter test can also be used to reject the chart or to determine the residual quotient before adding another narrow row. Under the test, the two ideals $gR$ and $HR$ generate $P$. The separate indices in $P$ are $Q/p$ and $p^{n/2-1}$. No small bound on either is needed.

The same gcd test works before canonicalization for any list of written narrow remainder rows. If $\gcd(Q,H_1(\hat\omega),\ldots,H_k(\hat\omega))=p$, imposing $f-\sum H_j T_j\in gR$ over complete quotient digit representatives gives exactly $pQ^{k-1}$ witnesses for each genuine $f$ and none for a foreign word. This follows from the kernel size of the additive map $(\mathbb Z/Q)^k\to\mathbb Z/Q$. Divide any exact marked total by that uniform multiplicity. The rest of this note exploits the stronger canonicalization available for the one norm-$p$ Gaussian row.

## Two product boxes cover the rational quotient exactly

Use the coefficient box $[0,a-1]^n$ and the second product box $[-b,-1]\times[0,b-1]^{n-1}$. Within either box the difference $z$ of two labels has $|z_i|<a$. If $z=(a-bX)h$, any nonzero $h_i$ forces its signed predecessor to be nonzero and of the same sign. Continuing around the negacyclic boundary reverses the sign, which is impossible. Thus each box maps injectively to the quotient.

For a difference between a label of the first box and a label of the second box, $z_0$ lies in $[1,a+b-1]$ and $z_j$ lies in $[-b+1,a-1]$ for $j>0$. If $z=(a-bX)h$, all later nonzero carry entries have the sign of $h_0$ by the same local rule at $j>0$. If $h_0$ is zero or negative then $z_0=a h_0+b h_{n-1}$ cannot be positive. Starting from $h_0>0$, the carry cannot first drop to zero either, since then $z_j=-b h_{j-1}\le-b$. Thus all carries are positive and $z_0\ge a+b$, another contradiction. The two boxes are disjoint in the quotient. Their sizes sum to $Q$. When $b=1$ the second box is the single label $-1$.

## Normalize the carry while preserving the genuine words

For a physical word $f$, take a quotient label $T$ in those two boxes and compare the exact ring equation
\[
                  f=HT+(a-bX)h .
\]
By the paired gcd condition, a genuine word has $p$ choices of $T$ and a unique integral $h$ for each. A foreign word has none. Group physical sites into pairs with indices $j,j+n/2$ and view each pair as a Gaussian number, in packet order $j=0,\ldots,n/2-1$. The signed wrap multiplies the last pair by $i$. Modulo $H$, the equation becomes the first-order recurrence $f_j=a h_j-b h_{j-1}$ on Gaussian pairs. Suppose two witnesses have the same class of the last carry modulo $H$. Since both $a$ and $b$ are units at the native prime, applying the recurrence backwards shows that their carry difference is everywhere divisible by $H$. Dividing the difference of the exact equations then gives $\Delta T\in gR$. The quotient digit representatives imply the two witnesses coincide.

The norm-$p$ Gaussian factor has exactly $p$ residue classes. Therefore the last carry classes of the $p$ witnesses exhaust this quotient bijectively. Require the last carry to lie in $H\mathbb Z[i]$. This one condition retains precisely one path for each genuine physical word, even if both individual indices are huge. Its implementation is local. Compute a real carry box and enumerate multiples of $H$ within it by applying $H^{-1}$ to the corners and scanning the resulting small quotient rectangle. In particular, multiplication by $H$ is a similarity of scale $\sqrt p$. The number of possible terminal labels has no numerical dependence on $p$ when $a,b$ are fixed and $B/p$ is bounded.

There is a related canonicalization when a learned row has foreign cofactors. Split into $L$ packets over $S=\mathbb Z[U]/(U^s+1)$ with $U=X^L$, and take one written $H\in S$. Suppose the paired gcd is still $p$, and $a,b$ are units in $G=S/HS$. Compute
\[
 K=\ker(a^L-b^L U:G\longrightarrow G).
\]
The cokernel is $S/(H,a^L-b^L U)\simeq R/(H,a-bX)$, using the inverse of $b$ modulo $H$. It has order $p$, so $K$ has order $p$. The differences among last carries of the $p$ witnesses lie in $K$, by iterating the homogeneous difference recurrence and applying its wrap. The same injectivity argument shows that those last carries form a full affine coset of $K$. Use integer normal form to find a Smith coordinate of modulus $m$ on which $K$ is nonzero. Its image is the order-$p$ cyclic subgroup with step $m/p$. Requiring the least nonnegative representative of that coordinate to lie below $m/p$ selects one witness, without factoring or scanning $p$ possible terminal labels. For a row with foreign cofactors, the cost of reaching this endpoint window still depends on its actual lattice intersections and carry widths. The Gaussian replay uses the case in which the whole Gaussian quotient is $K$.

## Price the transitions and the physical marks

Given incoming pair $v$, bound the emitted pair $f_j$ by the original energy cap. Compute the required $T_j\equiv H^{-1}(f_j+bv)\pmod a$ in Gaussian coordinates. The norm of $H$ is a unit modulo $a$. In each digit box there is at most one compatible payload pair at this site, because each coordinate interval has width at most $a$. If it exists, the outgoing carry is the exact integer pair $(f_j+bv-HT_j)/a$. No $T$ alphabet needs to be enumerated. Track the closing condition, cumulative exact energy and any prescribed additive local grades. Counts and signed marks therefore price original words with multiplicity one.

A bound on every carry digit follows from
\[
 (a-bX)^{-1}=Q^{-1}\sum_{k=0}^{n-1}a^{n-1-k}b^kX^k,
 \qquad \|(a-bX)^{-1}\|_\infty\le (a-b)^{-1} .
\]
Use the extreme payload digits and the physical cap to get a conservative carry bound. The replay uses exact coordinate intervals from the signed inverse coefficients. The transfer can store only reachable states. Its cost depends on the number of attained carry pairs, the size of the literal local energy alphabet, and the number of canonical endpoints. This gives polynomial work at polynomial numerical carry and grade budgets, or a quasipolynomial bound under the corresponding measured width promise. Canonical endpoints eliminate the outer kernel factor by a constant-dimensional cut. They do not prove a uniform bound on the intermediate carry alphabet when the Gaussian row has height comparable to $\sqrt p$.

In each retained state the three additive field readings $u=f$, $v=\bar f$, $w=\sigma_3(f)$ can be tracked by first moments and their cross moments $uv,u^2,wv$. Apply the fixed physical pivot weight $f_0^2$ at packet zero. For example a packet with readings $u',v'$ updates the cross moment by the terms $uv+u'v+v'u+u'v'$ with exact sums over the state. This is the same exact field price used in the [fixed-pivot decoder](NATIVE_PAIR_ORBIT_ALIAS.md). The arithmetic transfer is built before any physical word or marked value is known.

## Verified controls

* At $(n,p,\omega)=(16,641,160)$ the input root orbit contains $a=4$ via stride 15. The two-dimensional lattice supplies $H=-4+25i$. The separate cofactors are 6,700,417 and 44,463,762,187,231,646,081. The exact grade transfer counts zero and 96 words of energy four in 24,113 states with four canonical endpoints. For the balanced four-lane profile, the genuine pivot mass is eight. The marked transfer uses 10,536 states and 58 productive edges. Inversion at $97^{50}$ gives all 32 original native words in that profile. Independent physical enumeration runs after decoding and confirms the complete first-shell count and the profile word set. An earlier comparison retaining all witness endpoints used 6,724,185 count states and returned the same normalized grade counts.
* At $(8,1777,446)$ the search acquires $a/b=7/4$. The least positive integral primitive root in its orbit is 189, so the rational chart uses a substantially smaller written root relation. The acquired Gaussian row is $-16-39i$ and the first cofactor is 3,281. The count pass visits 42,171 states with ten canonical endpoints and finds 16 nonzero words, all at grade nine. The resulting pivot mass is 18. The marked decoder at $17^{27}$ restores the entire signed orbit and an independent search in the original lattice excludes lower grades in 37 nodes. A separate small quotient check verifies coverage and injectivity of both product boxes on 54 coprime examples.

The first example demonstrates a p-dependent alternative to pricing a large quotient from one principal generator. The rational example also removes the requirement for a small integral primitive root. The approach is still conditional on a recognized rational relation and an affordable intermediate carry transfer. [Exact replay](../code/experiments/paired_native_quotient_transfer.py)
