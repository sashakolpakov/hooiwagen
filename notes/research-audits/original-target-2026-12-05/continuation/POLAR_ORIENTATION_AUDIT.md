# Independent audit of scalar-orbit parity at the dyadic prime

**The mark and the polar recurrence compute the parity of the number of nonzero scalar orbits at every grade of a supplied, rotation-invariant coefficient problem.** The mark may select several words in the same orbit. It always selects an odd number. The replay compared the recurrence with complete direct orbit enumeration on seven two-track balls and their seven native images in degrees 2, 4 and 8. All 160 pivot, integer-valuation and ramified-valuation branches agreed grade by grade. [Symbolic construction](PERIODIC_SYMBOLIC_ROUTE.md) · [Finite protocol](../../../../code/research-audits/original-target-2026-12-05/continuation/polar-orientation-replay/protocol.json) · [Exact branch comparisons](../../../../code/research-audits/original-target-2026-12-05/continuation/polar-orientation-replay/replay.py) · [Results](../../../../code/research-audits/original-target-2026-12-05/continuation/polar-orientation-replay/result.json)

## Mathematical check

Set $R=\mathbb Z[X]/(X^n+1)$ for dyadic $n$, and $\pi=1-X$. The factorization of the norm of $1-X$ gives $2R=\pi^nR$, as $1-X^a$ for odd $a$ is a unit times $1-X$. For a nonzero tuple, take the **first nonzero track** $z$ in the written order. Its identity does not change under simultaneous rotation. Let $k$ be the minimum ordinary 2-adic valuation of its nonzero coefficients, $y=2^{-k}z$, and $s=v_\pi(y)$. Then $0\le s<n$ and $u=y/\pi^s$ is integral. Since $R/(\pi)=\mathbb F_2$ with $X=1$, $u$ has an odd number of odd coefficients.

As the orbit runs through the $2n$ signed rotations, the constant coefficient of $u$ runs once through each coefficient with each sign. Exactly one sign of each odd coefficient is $1\bmod4$. Thus the test $[u]_0=1\bmod4$ selects precisely the number of odd coefficients of $u$. For usable local labels set $g_s=2/\pi^s$ and $\ell_i=[g_sX^i]_0$. Then $\sum_i\ell_i y_i=2[u]_0$. A single congruence modulo 8 tests the mark after the branch has imposed the exact $k$ and $s$. These constants have polynomial bit size. Dividing successively by $1-X$ is explicit integer arithmetic, and its inverse has operator norm $1/(2\sin(\pi/(2n)))=O(n)$, bounding the coefficient bits by $O(n\log(2n))$. Earlier tracks are pinned to zero, later tracks carry their ordinary unconstrained local factors. This avoids extra multiplicity when the first track vanishes.

For the polar recursion, reduce $y$ modulo 2 and split its polynomial into $A+X^m B$, $n=2m$. In characteristic two,
$$
 A+X^m B=(A+B)+(1+X)^m B .
$$
If $s<m$, the low-degree polynomial $A+B$ must have valuation exactly $s$. Local bit $c_i$ therefore sums the two pairs with $a_i\mathbin{\oplus}b_i=c_i$. If $s\ge m$, $A+B$ is divisible by $(1+X)^m$, hence zero since its degree is less than $m$. Enforce $a_i=b_i$, multiply the two corresponding factors, and recurse at $s-m$ on $B$. At degree one the last bit must be 1. Each recursion multiplication retains the original syndrome, orientation residue and total grade. Taking syndrome zero and orientation two modulo eight extracts the marked parity. Multiplication by $\prod_{2^j\le T}(1+Z^{2^j})$ and extraction of $Z^T$ gives the inclusive prefix parity by uniqueness of binary expansion.

The derivation provides an arithmetic expression over a truncated group ring. Explicit tables in the replay have up to $8p(T+1)$ labels per factor and enumerate admissible integer coefficient values. Thus a bit-polynomial or quasipolynomial general method still requires efficient evaluation of the indicated coefficient with binary prime and cap. Testing a single word or forming the formal recurrence does not supply this coefficient.

## Replay

The manifest SHA-256 is `cd1907f491d2c6e5f202e919b9ded6f1f9d16195e3743a8b626ff200b52bae97`. The direct arm lists every accepted integer word at its actual grade, partitions by signed rotations, and repeatedly divides the first nonzero track by $1-X$ in the integer ring. Expansion of $y(1+V)$ over $\mathbb F_2$ independently checks its valuation. The recurrence arm uses the parity leaves and the separate residue $\sum_i\ell_i y_i\bmod8$. All amplitudes here are integer counts reduced modulo two. The example in the first row was known before the replay. [Frozen source and specification hashes](../../../../code/research-audits/original-target-2026-12-05/continuation/polar-orientation-replay/manifest.json)

| $n,p,\omega,h,T$ | Physical words incl. zero | Native words incl. zero | Physical / native nonzero orbits | Marked physical / native words | Physical / native prefix bits |
|---|---:|---:|---:|---:|---:|
| 2, 5, 2, 2, 3 | 13 | 9 | 3 / 2 | 3 / 2 | 1 / 0 |
| 2, 5, 2, 4, 3 | 13 | 13 | 3 / 3 | 3 / 3 | 1 / 1 |
| 2, 5, 2, 8, 10 | 121 | 121 | 30 / 30 | 30 / 30 | 0 / 0 |
| 4, 17, 2, 3, 3 | 33 | 33 | 4 / 4 | 8 / 8 | 0 / 0 |
| 4, 17, 2, 7, 5 | 225 | 225 | 28 / 28 | 58 / 56 | 0 / 0 |
| 8, 17, 3, 2, 3 | 305 | 289 | 19 / 18 | 51 / 46 | 1 / 0 |
| 8, 17, 3, 4, 3 | 305 | 305 | 19 / 19 | 51 / 51 | 1 / 1 |

In degree eight the direct arm found orbits with 1, 3, 5 and 7 marked words, and two whose first nonzero physical track was the second. The complete degree-two $h=8$ native ball contained both $k=3,s=0$ and $k=3,s=1$ orbits. Separate prescribed native words with all coefficients 60 in degree two and 136 in degrees four and eight have total $\pi$-valuation $nk+s$ equal to 5, 15 and 31, with $s=n-1$ throughout. We checked every rotation of these three individual words. Only the seven tabulated inputs purport to exhaust a ball.

## When the projection preserves the bit

Let $M=1+h^2$. For $p=5,\omega=2,h=2,T=3$, we have $M>T$ and the shortest nonzero zero-fiber word lies outside the cap. Nevertheless physical pairs $((0,-1),(-1,1))$ and $((0,1),(-1,0))$ project to the same native word $(-2,1)$ with costs 3 and 2. The prefix bits differ. In degree eight an independent case gives the same discrepancy. When $M>4T$, the difference of two distinct lifts in the cap would be a nonzero zero-fiber word of Euclidean norm at most $2\sqrt T$, which is impossible. Projection therefore bijects the two low balls, preserves grades and commutes with $X$. Their orbit and prefix parities agree. Even under this bijection the actual *number of marked words* can change, as the fifth row demonstrates. [Previous audit of value and witness transfer](PERIODIC_WEIGHT_AUDIT.md)

A sharper universal threshold is available for two tracks. On the unrestricted integral coefficient ball, the first common cap for two distinct lifts of the same integer is exactly
$$
 C(h)=\lceil |h|/2\rceil^2+\mathbf 1_{h\ {\rm even}} .
$$
A sign change reduces to $h\ge0$. For $h=2a+1$, the first coordinates in competing lifts differ by at least $2a+1$, so one has magnitude at least $a+1$. The lifts $(a+1,0)$ and $(-a,1)$ attain the bound. For $h=2a>0$, if both energies were at most $a^2$, a nonzero difference would force the two first coordinates to be $a,-a$ and both second coordinates to vanish. The lifts $(a,0),(-a,1)$ attain $a^2+1$. At $h=0$ the first collision is at cost 1. Applying a colliding pair at one site proves sharpness on the unrestricted multi-site ball. Consequently $T<C(h)$ suffices for every parity kernel. A particular kernel can avoid the first unrestricted collisions. This explains the fourth row, where $C(3)=4>T=3$ despite $M=10\le4T$. This refinement applies to two tracks with coefficient row $(1,h)$.

Run the stand-alone replay from the repository root with `python3 -B research-audits/original-target-2026-12-05/continuation/polar-orientation-replay/replay.py`.
