# Two-branch dyadic square readout

Let $n$ be dyadic, $R=\mathbb Z[X]/(X^n+1)$, $\zeta=X\bmod(X^n+1)$ and $\pi=1-\zeta$. Normalize $v_\pi(\pi)=1$, so $v_\pi(2)=n$ and the residue field is $\mathbb F_2$. Given $h\bmod2^kR$, $k\ge4$, there is a deterministic polynomial-bit algorithm which either rejects or returns exactly the two classes $\{f,-f\}\bmod2^{k-2}R$ of roots with $f\notin2R$. Here $f$ may be divisible by $\pi$: the excluded condition is divisibility by the rational integer two.

The readout is an actual local algorithm. It does not acquire $h$ from the original native lattice. The coefficient-bound obstruction below shows why even all dyadic tags can remain feasible for two weaker necessary conditions.

## Why only two classes remain

Suppose $f^2\equiv g^2\pmod{2^kR}$ and $t=v_\pi(f)<n$. Then
$$
 v_\pi(f-g)+v_\pi(f+g)\ge nk,
 \qquad
 \min\bigl(v_\pi(f-g),v_\pi(f+g)\bigr)
       \le v_\pi(2f)=n+t.
$$
Consequently one of the two factors has valuation at least
$$
                  nk-n-t>n(k-2).
$$
Thus $g\equiv f$ or $-f\pmod{2^{k-2}R}$. These classes are distinct because $v_\pi(2f)=n+t<2n\le n(k-2)$. This proves uniqueness of the two coarse classes without enumerating all roots modulo $2^k$.

## The forced-bit recursion

All arithmetic takes place in the finite $\pi$-adic quotient. Its one-bit digits are $0,1$. If $h$ has a root outside $2R$, its valuation is $2t<2n$. Reject a different valuation, divide by $\pi^{2t}$, and put
$$
        H=h/\pi^{2t},\qquad K=nk-2t\ge2n+2.
$$
It remains to find unit roots $u^2\equiv H\pmod{\pi^K}$.

For a partial unit root $u$, adjoining a bit at position $j$ changes its square by
$$
              (u+\pi^j)^2-u^2=\pi^{2j}+2u\pi^j.
 \tag{1}
$$

1. For $0\le j<n$, the first changed digit is $2j$, so the next root bit is forced by that digit of the residual $H-u^2$. After adding it, require the residual to vanish also at digit $2j+1$. Start with $u=0$; the first bit is one because $H$ is a unit. These checks determine the first $n$ bits uniquely.
2. At $j=n$, both terms in (1) have valuation $2n$, and their leading residues cancel: $2/\pi^n$ and $u$ are units with residue one. Thus the residual must already be divisible by $\pi^{2n+1}$. Reject if it is not. Otherwise try the two values of the root bit at $n$. This is the **only** binary branch.
3. For $j>n$, the first changed digit is $n+j$ and its coefficient is a unit. Every subsequent bit is therefore forced. Continue through $j=K-n-1$, and verify the final square modulo $\pi^K$.

Every true root follows one of these branches: future digits cannot change any checked earlier digit. Conversely, after the critical test each branch lifts by the forced linear steps. The resulting roots are known modulo $\pi^{K-n}$. Multiplication by $\pi^t$ gives precision
$$
                K-n+t=nk-n-t>n(k-2),
$$
which is sufficient for the requested output. The two branches differ at unit-root digit $n$, so their output classes are distinct; the preceding valuation argument identifies them as opposites.

There is no exponential initial-root search. In power-basis coordinates, division of $a$ by $\pi$ is particularly simple:
$$
 b_0=\frac{a_0-\sum_{i=1}^{n-1}a_i}{2},\qquad
 b_i=b_{i-1}+a_i\quad(1\le i<n).
$$
The quotient is integral exactly when the displayed numerator is even. Repeated divisions implement digit tests. Powers through $O(nk)$, products and divisions all have polynomial coefficient bit length; repeated division increases written height by at most a polynomial in $n,k$. The elementary implementation therefore has deterministic polynomial bit cost in the written input, $n$ and $k$.

For the native search this gives a physical decoder once a tag is supplied. Put $M_0=2^{k-2}$. For each of the two residue words, center every coordinate modulo $M_0$ with a fixed tie convention. If a lift of energy at most $B$ differs from this choice in a coordinate, its absolute value there is at least $M_0/2$. Thus at most $\lfloor4B/M_0^2\rfloor$ coordinates require exceptions. Enumerating their positions and all their congruent digits of magnitude at most $\sqrt B$ costs $(n(B+1))^{O(1+B/M_0^2)}$ times polynomial bit cost, and one can check the original prime for every completed word. In particular a ternary word is recovered up to sign from its square modulo $16R$. A shortest native word at odd $p$ cannot lie in $2R$, since division by two would preserve membership and lower its energy.

The number of accepted tags $h\bmod2^kR$ is exactly
$$
             2^{n(k-3)}\frac{4^n-1}{3}.
 \tag{2}
$$
For each root valuation $t<n$, put $K=nk-2t$. There are $2^{n-1}$ possible first $n$ unit-root digits, with distinct squares modulo $\pi^{2n+1}$. Higher square digits are free, giving $2^{K-n-2}$ unit square targets. Sum over $t=0,\ldots,n-1$ to obtain (2).

## Why ideal membership and the coefficient cap do not acquire the tag

Take a native split prime $P$ of norm $p$, with $p^2<2^n$, and write $M=2^k$. Pigeonhole the $2^n$ binary coefficient words modulo $P^2$, whose quotient has order $p^2$. A difference supplies a **nonzero** $u\in P^2$ with
$$
                         \|u\|_\infty\le1.
 \tag{3}
$$
More generally suppose such a word is supplied with bound $\|u\|_\infty\le A$. It need not be a dyadic unit.

For an arbitrary tag $r\in R/MR$, first compute any CRT representative $z_0\in P^2$ with $z_0\equiv r\pmod{MR}$. This is possible because $P^2+MR=R$, and is polynomial-time integer linear algebra. The entire coset
$$
                          z_0+MuR
$$
lies in $P^2$ with the requested tag. Multiplication by the nonzero $u$ has an invertible rational coefficient matrix $U$. Solve $Ua=-z_0/M$ and round the entries of $a$ independently to their adjacent integers, with the probabilities making the rounding unbiased. If $e$ is the resulting coefficient error, the coset representative is $z=MUe$.

Each $e_j$ has mean zero and range of length one. Every row of $U$ is a signed permutation of the coefficients of $u$. Hoeffding's inequality and a union bound give
$$
 \Pr\!\left[
 \|z\|_\infty\ge MA\sqrt{\frac{n\log(4n)}2}
 \right]\le\frac12.
 \tag{4}
$$
Thus **every** dyadic tag has a representative in $P^2$ below that coefficient threshold. Given $u$ and a rational cutoff strictly larger than that threshold, exact rational rounding and verification give an expected-polynomial-time construction, with at most two trials in expectation. One can use the supplied cutoff in the exact integer test, avoiding an equality decision involving a logarithm. The CRT representative can initially be large; the rounding estimate does not depend on its size. Its bit length, the rational solve and the rounding probabilities remain polynomial in the supplied data.

The pigeonhole existence of a constant-height $u$ is a separate statement. The direct proof may inspect $p^2+1$ binary words, which is exponential in $\log p$ in the native range. It supplies no quasipolynomial acquisition algorithm for $u$. Existence is sufficient for the following limitation of necessary conditions, while the expected construction is conditional on having $u$.

On the [dense native family](RAMIFIED_BLOCK_TRANSFER.md), $\mu(P)>n/64$ and $p\asymp2^{n/4}$, so (3) applies. Whenever
$$
              M\sqrt{\frac{n\log(4n)}2}<\frac n{64},
 \tag{5}
$$
every dyadic tag passes **both** $h\in P^2$ and the coefficient bound $\|h\|_\infty<n/64<\mu(P)$. These are necessary conditions for the square of a word below the cutoff, but they are not sufficient. Even tags passing the exact local square readout all survive these two conditions; there are exponentially many by (2). In particular this phenomenon persists at every fixed $k\ge4$ for sufficiently large degree. It does not obstruct nonlinear global square tests or another nonenumerative selection operation.

## Complete finite checks

The standard-library [replay](../code/experiments/dyadic_square_readout.py) enumerates every target of the following finite rings, independently builds its root-class answer from all coefficient words, and compares with the two-branch algorithm:

| $n$ | $k$ | Targets checked | Accepted targets | Classes per accepted target |
|---:|---:|---:|---:|---:|
| 1 | 4 | 16 | 2 | 2 |
| 2 | 4 | 256 | 20 | 2 |
| 2 | 5 | 1024 | 80 | 2 |
| 4 | 4 | 65536 | 1360 | 2 |

Non-squares and squares with no root outside $2R$ are rejected. The counts also verify (2). Run `python3 experiments/dyadic_square_readout.py`; the complete checks take about 3.3 seconds. This is a mathematical proof and finite replay, not a Lean formalization or a full native-SVP algorithm.

## Pricing an entire affine square window modulo sixteen

There is a positive family operation that does not enumerate its individual tags. Put $A=R/2R$, let $V\subseteq A$ have binary dimension $a$, and supply $h_0\in R$. Use coefficientwise binary lifts $\widetilde V$ to define
$$
       \mathcal H=h_0+4\widetilde V+8R\pmod{16R}.
 \tag{6}
$$
This is a coset of an additive subgroup and has exactly $2^{n+a}$ tags. The carry from adding two binary lifts is absorbed by $8R$.

First test whether $h_0\bmod4R$ is a square. If it is, it determines the parity $d=f\bmod2R$ uniquely. Indeed, if $f^2\equiv g^2\pmod{4R}$ but $j=v_\pi(f-g)<n$, then in
$$
 f^2-g^2=(f-g)^2+2g(f-g)
$$
the first term has valuation $2j$, strictly below the second term's valuation, which is at least $n+j$. This contradicts divisibility by $\pi^{2n}$. The parity is computed by the forced early bits of the preceding recursion; no branch or parity enumeration is needed. A zero parity has no nonzero word at its minimum parity energy and is discarded in the following operation.

Take the canonical $0,1$ coefficient lift of the nonzero $d$ and put
$$
       s=|\operatorname{supp}d|,\qquad
       b=\frac{h_0-d^2}{4}\pmod{2R}.
$$
Every word of parity $d$ has energy at least $s$. At cap $s$, its entries must be $\pm1$ on that support and zero elsewhere. Write $f=d+2u$ and reduce $u$ modulo two. Membership of the square in (6) is exactly
$$
 T_d(u):=u^2+du\ \in\ b+V,
 \qquad u_i=0\text{ whenever }d_i=0.
 \tag{7}
$$
The map $T_d:A\to A$ is binary linear because Frobenius is additive in characteristic two. Solve (7) by binary elimination, projecting away the auxiliary coefficients used to express membership in $V$. The solution is an explicitly computed affine space of physical $u$ values. Global negation replaces $u$ by $u+d$, so one may pin the first nonzero physical sign positive. Let $e$ be the remaining dimension. Enumerate its $2^e$ points, reconstruct their unique ternary words, and verify the original ideal or lattice membership. This returns every eligible word up to sign at energy at most $s$, with exact cost
$$
                  \operatorname{poly}(n,a,S)+2^e\operatorname{poly}(S).
 \tag{8}
$$
The input-dependent rank $e$ is computed before enumeration. Formula (8) counts physical candidates, rather than $2^{n+a}$ square tags. It is a minimal-parity-energy theorem; larger energy caps, with additional even digits or odd magnitudes above one, require a separately charged lifting search.

When $d$ has **odd coefficient sum**, it is a unit of the local ring $A\simeq\mathbb F_2[t]/t^n$. The equation $T_d(u)=0$ becomes $(u/d)^2+(u/d)=0$. A local ring has only the idempotents zero and one, so
$$
                     \ker T_d=\{0,d\},\qquad e\le a.
 \tag{9}
$$
Thus a polylogarithmic-dimensional $V$ gives quasipolynomial family pricing in this case, independently of the raw tag count. For **nonunit** parity $d$, (7)--(8) remain exact, but (9) is not asserted: compute the projected kernel dimension $e$ and charge it. In particular, even support size alone supplies no dimension-$a$ guarantee. The finite example below has even parity and passes by its actual computed dimension.

## Why a family can succeed when each native anchor tag fails

Let $f\in P$ be a coefficient-metric minimum of energy $\mu$, where $P$ is an odd native prime. Then $f\notin2R$, since division by two preserves native membership and would reduce its energy. Suppose another native anchor $g\in P$ satisfies
$$
                       g^2\equiv f^2\pmod{2^kR},\qquad k\ge4.
$$
The two-class theorem gives $g-\varepsilon f\in2^{k-2}R$ for some $\varepsilon\in\{1,-1\}$. Because $2$ is a unit modulo $P$,
$$
                  v=\frac{g-\varepsilon f}{2^{k-2}}\in P.
$$
If $g\ne\varepsilon f$, then $v\ne0$, so the triangle inequality yields
$$
 \sqrt{q(g)}\ge2^{k-2}\sqrt\mu-\sqrt\mu,
 \qquad q(g)\ge(2^{k-2}-1)^2\mu.
 \tag{10}
$$
The Gaussian divisor gives a stronger bound for dyadic $n\ge2$. Put $\lambda=1+i$. A minimum $f$ lies outside $\lambda R$, since division by $\lambda$ would preserve native membership and halve its energy. Hence $v_\pi(f)<n/2$. The first valuation argument in this note gives $v_\pi(g-\varepsilon f)\ge nk-n-v_\pi(f)>n(k-2)+n/2$, so $g=\varepsilon f+c\lambda u$ with $c=2^{k-2}$ and $u\in P$. If $u\ne0$, both $\varepsilon f\pm\lambda u$ are nonzero native vectors. Comparing their energies to $\mu$ gives $2|\langle\varepsilon f,\lambda u\rangle_{\mathbb R}|\le q(\lambda u)=2q(u)$. Therefore

$$
             q(g)\ \ge\ \mu+2c(c-1)q(u)
                    \ \ge\ (1+2c(c-1))\mu .                     \tag{11}
$$

At modulus sixteen every individual native square tag matching a minimum comes from that minimum up to sign or from energy at least $25\mu$. The same valuation proof works at modulus eight and gives $5\mu$. These bounds concern a fixed square tag. The affine family in the replay has jointly variable tags.

The [affine-family replay](../code/experiments/affine_square_windows.py) acquires all source data from the input $(n,p,\omega)=(16,47809,21588)$. Its plain exact-Gram $0.99$-LLL basis has least row energy nine. In a declared row/pair menu it uses $g=\text{row}_2-\text{row}_9$ of energy 28, together with rows $0,1,2,4$, all of energy nine. Indices are zero-based. For their parities $v_j$, take $h_0=g^2$ and
$$
                  V=\operatorname{span}_{\mathbb F_2}
                         \{v_j^2+(g\bmod2)v_j\}.
$$
The computed dimension is $a=4$, so the raw family has $2^{20}$ tags. Solving (7) with the even-site conditions leaves dimension **zero after sign pinning**, hence one physical candidate. It is
$$
             1-X+X^2-X^5-X^8-X^{10}-X^{12}-X^{15},
$$
of energy eight. Independent exact native search certifies $\mu=8$, using 5058 build records and 5093 query records. Consequently all five displayed source anchors are nonminimal and below $25\mu=200$; (11) excludes their individual tags, while the affine family contains a minimum.

The complete acquisition order prices 297 families and checks 17 physical candidates before success. The replay also checks every target of $R/4R$ in degree two for parity inversion, and compares twelve small joint-family prices against complete physical sign enumeration. Run `python3 experiments/affine_square_windows.py`; the observed total time, including independent minimum verification, is about 0.8 seconds. It requires python-flint for input LLL; the family solve itself uses only integer and binary arithmetic.

The fixture was selected during a 154-input exploration. Raw pair sums and a simple rounded-reference control **also attain eight** on this input; the replay reports both baselines. Hence this is a verified strict extension over reading individual source tags, and a concrete whole-family operation, but no gain over those controls and no uniform input-only coverage theorem.
