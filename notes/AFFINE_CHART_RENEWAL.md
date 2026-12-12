# Reusing a vector from an affine lower-field search

Let $K=\mathbb Q(\zeta_{2n})$ have dyadic degree $n$, write $X=\zeta_{2n}$, and let $E\subset K$ have degree $d$ over $\mathbb Q$. Supply $N$ seeds in an input $O_K$-lattice $L$ of fixed rank $r$. A gate takes two previously available vectors $u,v$ and forms
$$
                       X^j u+X^k c v,\qquad c\in E .
$$
The shifts lie in $\mathbb Z/(2n)$. The same vector may feed several gates. Count the total number $t$ of gates used to produce the endpoint, including the gates used to produce its inputs. The coefficients $c$ may have arbitrary heights and denominators. Only the endpoint needs to lie in $L$.

Both searches below include every represented bounded endpoint in their search space. For SVP, if a global minimum is represented, the least verified lattice vector returned is globally shortest. They allow intermediate vectors of unbounded energy.

## One rational subspace per gate schedule

Fix the ordered inputs and shifts at every gate, leaving its scalar free. Assign to each seed its singleton set of pairs (seed, shift zero). At a gate shift its parents' sets by $j$ and $k$ respectively and take their union, reducing shifts modulo $2n$. On expanding the output as an $E$-linear combination, every term is one of these shifted seeds. The final set has at most $2^t$ pairs even with sharing, since its binary expansion has at most $2^t$ leaves. Its known $E$-span $V$ thus has rational dimension at most $d2^t$. Products along a shared path obey algebraic constraints, but search of the whole span is valid for SVP.

Construct $V$ by multiplying each listed shifted seed by a rational basis of $E$, and intersect with the original integer lattice by exact rational linear algebra and HNF. Skip a zero intersection. Price the entire intersection in the original rational Gram metric. In dimension $a$, a size-reduced $3/4$-LLL basis has all Gram–Schmidt lengths at least $2^{-(a-1)/2}$ times the length of its first vector. Exact sphere enumeration through that first-vector length visits $2^{O(a^2)}$ nodes, with polynomial bit cost per node. This uses the supplied lattice itself, including nonfree module presentations. The subspace basis and Gram entries have polynomial encoding length in the input and the explicitly expanded schedule. The calculation never constructs the unknown gate scalars.

For $t\ge1$, allowing at most $t$ gates costs
$$
        \big(2n(N+t)\big)^{O(t)}\,2^{O(d^2 4^t)}\operatorname{poly}(S)
$$
for input length $S$, including the single-seed checks. For fixed $d$, $N=\operatorname{poly}(n)$, and $t=O(\log^*n)$, this is $n^{O(\log^*n)}\operatorname{poly}(S)$. A polynomial number in $S$ of seeds alone does not give this last separation between $n$ and $S$. If different gates use different dyadic subfields of degrees at most $d$, one may replace $E$ by their common containing field of degree at most $2d$. Indeed the $D$-th powers in the dyadic Galois group fix each field, where $D$ is the largest power of two at most $d$; the quotient of $C_2\times C_{n/2}$ by these powers has order at most $2D$. The smaller rational endpoint cases follow directly.

## Newton pricing through a coefficient-energy cap

For an integral submodule of the physical coefficient lattice $O_K^r$ and the coefficient norm $q(x)=\sum_i x_i^2$, a second bound permits longer schedules. Normalize one rational basis of $E$; all gates together use at most $dt$ fresh rational parameters. Each output coefficient $F_i$ is a polynomial of total degree at most $t$: a gate multiplies an earlier vector by a fresh linear form and adds another earlier vector. Sharing does not multiply two earlier vectors.

Order the bounded integer digits as $0,1,-1,2,-2,\ldots$. The index of a digit $v$, starting at zero, is at most $2v^2$. For a prefix $x$ with energy through $B$, form the product of $F_i-a$ over its positions and the digits $a$ preceding $x_i$ in the ordered alphabet. Its degree is at most $2tB$, so the coefficient space has dimension at most
$$
                        M=\binom{dt+2tB}{dt}.
$$
At each position extend the retained prefixes through every energy-feasible digit. In descending lexicographic order retain a basis of their polynomial coefficient rows, keeping the original products for subsequent extension. At parameters producing a genuine prefix, its product is nonzero. Every earlier candidate has a larger index at the first disagreement and its product vanishes there. The true prefix survives each elimination. Check the completed integer words directly for lattice membership, energy and nonzero value. A retained word need not be represented by the schedule. [Newton-prefix argument](TORUS_PREFIX_READOUT.md)

There are at most $M$ retained prefixes at each position. The arithmetic cost is polynomial in $M,nr,B,t$ and the written bit length. For example, clear a common denominator for all written seeds and field basis elements, with $O(S)$ bits. At depth $t$ its $(t+1)$-st power suffices. The coefficient absolute sums grow by at most the written multiplication and addition bounds at each gate, giving $O((t+1)(S+\log(2d)))$ bits per slot polynomial coefficient in the native basis. A Newton row multiplies at most $2B$ shifted slot polynomials, giving polynomial bit size in $B,t,S$; exact elimination can use fraction-free minors. Since $M\le[e(1+2B/d)]^{dt}$, at $B=n^{O(1)}$, $t\le\operatorname{poly}(nN)$, the cost over all schedules is $(2nN)^{O(dt)}\operatorname{poly}(S)$ for fixed rank. For still larger $t$, direct bounded-word listing in $rn$ coordinates costs $n^{O(rn)}\operatorname{poly}(S)$. The signed-digit charge uses the physical coefficient norm. An arbitrary Gram matrix is handled by the preceding subspace algorithm.

For a minimum in an arbitrary invariant metric, one may first obtain calibrated integral field coordinates $\chi_1,\ldots,\chi_r$ by the released dual-frame procedure. Each of the $D=nr$ integer coefficients of $\chi(f)$ has absolute value at most $16D^{3/2}$, giving an observable squared-coefficient budget $256D^4$. Apply the Newton search to the transformed seeds, invert the field coordinates on completed words, and verify in the original lattice and metric. This adds the quasipolynomial frame cost. The general-metric subspace algorithm above needs no frame for its $n^{O(\log^*n)}$ conditional bound. [Integral dual coordinates](PROJECTIVE_RESIDUE_DESCENT.md)

## Why sparse native HNF seeds miss typical primes

Take $p\in[2^{n/4},2^{n/4+1})$ split, any primitive $2n$-th root $\omega\bmod p$, and $L=\{f:f(\omega)=0\bmod p\}$. Its standard sparse HNF has rows $e_i-u_i e_j$ and $p e_j$ for a pivot $j$. For a fixed connected output DAG with $t$ gates, at most $t+1$ distinct seed leaves occur: among its $2t$ input edges at least $t-1$ connect gates. Promote each accessed seed scalar, including $p$ if used, to its own independent rational variable. This single schedule now covers those endpoints for every prime and root. Its slot polynomials have degree at most $t+1$ in at most $dt+t+1$ variables. The same Newton proof gives a **prime-independent** list. Allowing all schedules, seed supports, pivots and rotations gives $n^{O((d+1)t)}$ bounded words for $1\le t\le n$ and $B=n$. Standard bases of the common degree-$\le2d$ field may be fixed independently of $p$.

For each nonzero listed $f$, Parseval and AM–GM give $0<|N(f)|\le n^{n/2}$. Thus only $O(\log n)$ primes in the interval can divide that norm, a necessary condition for native membership at any root. There are $\gg2^{n/4}/n^2$ split primes in the interval. Each admits a nonzero native word of energy at most $n$, by a collision of two binary subset sums. Consequently for all but an exponentially small fraction of these primes, every affordable nonzero word requires $\Omega(n/((d+1)\log n))$ gates for an **exact representation** from these HNF seeds. [Split-prime count and norm bound](RAMIFIED_BLOCK_TRANSFER.md)

The larger $E$-span may contain extra lattice points. A separate bound applies there. Elements of the common field of degree at most $2d$ above are supported on at most $2d$ physical sites: that field lies in the standard cyclotomic subfield of degree $\min(n,2D)$, since every automorphism trivial on this subfield is a $D$-th power. This last statement also follows from the cyclic $5$-factor of the dyadic Galois group. Each shifted two-site HNF row times that field therefore occupies at most $4d$ possible sites. The entire span occupies at most $4d2^t$. At support size $h$ and energy through $n$, the coefficient $\ell_1$ norm is at most $\sqrt{nh}$. The number of such words is at most
$$
 \binom nh2^h\binom{\lfloor\sqrt{nh}\rfloor}{h}
 \le [2e^2(n/h)^{3/2}]^h .
$$
Summed through $h\le n/128$, this is at most $\operatorname{poly}(n)2^{0.113n}$. The same prime count shows that, typically, even the larger-span method needs $t>\log_2(n/d)-9$. These bounds concern the sparse HNF presentation. Dense input-dependent LLL seeds can have a different support at the first gate.

## A strict comparison at degree 32

The replay starts from the 32 distinct signed-rotation orbits of the $\delta=.99$ native LLL basis for $p=79228162514264337593544297601$, $\omega=10036722331269305444635444603$. It prices $u+X^j v\,\mathbb Q(\zeta_8)$ using the full intersection of the direction space with the native lattice, admits every verified word through the current ceiling, and adds each new signed-rotation orbit to the pool. Closure means that all ordered pairs in the resulting pool were priced at that ceiling. All interval bounds use exact arithmetic and each direction is saturated in the original lattice. [Reproducible implementation](../code/experiments/affine_chart_renewal.py)

The best LLL row and the best one-round signed edit both have squared energy 199. Strictly decreasing affine renewal closes at 193. With ceiling 220, affine renewal closes at 193 after 15,488 charts. With ceiling 221, it closes at **190** after 20,000 charts. Signed-edit closure at the same 221 ceiling stays at 199 (107,584 edits). It still gives 199 at 223 and first reaches 190 at ceiling 224. The default ceiling is $\lceil1.15\cdot199\rceil=229$; its affine search also gives 190. Here the degree is 32 and the prime is about $2^{96}$. The fixture and default multiplier were selected after exploratory runs. The 220/221 transition was located subsequently by varying the ceiling.

With zero-based input rows $a_i$, one winning path is
$$
 b=a_1+X^2(1-X^{16}-X^{24})a_5,\qquad f=b+X^{28}a_2.
$$
The three input energies $q(a_1),q(a_5),q(a_2)$ are $252,267,263$; the intermediate has $q(b)=221$ and the endpoint $q(f)=190$. At ceiling 221 the complete affine search tested 13,184 integer coefficient tuples and closed on 50 initial or discovered orbits. The independent original-lattice search through 189 visited 1,982,797 exact enumeration nodes and found no nonzero vector, certifying 190 as the minimum. Run `python experiments/affine_chart_renewal.py --ceiling 221 --signed-closure --audit` to reproduce the path and lower bound. The unrestricted complexity question remains the existence or acquisition of a short schedule from dense input-derived seeds on every instance.
