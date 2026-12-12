# Selecting a mixed target from the lower prime

On a split prime of degree 16, a single element selected by reducing the **degree-eight** prime gives a strict improvement in the original lattice. Multiplying it by circular units, reading the coefficients modulo eight and decoding relative norms recovers 32 native words of squared length eight. The original reduced basis gives ten. An independent exhaustive check excludes all energies below eight.

## Acquiring the norm readings

Use $R=\mathbb Z[X]/(X^n+1)$, $S=\mathbb Z[Y]/(Y^m+1)$, $n=2m$ dyadic, $Y=X^2$. An odd prime $p$ and an element $\omega$ of order $2n$ determine the evaluation ideal $P$ at $\omega$ and its lower prime $\mathfrak q$ at $\omega^2$. Squared length is squared coefficient length. Write $N(f)=a^2-Yb^2$ for the relative norm of $f=a+Xb$. For $f\in P$ we have $N(f)\in\mathfrak q$.

Choose $0\ne h\in\mathfrak q$ and a group $G$ of units of $S/8S$ by written generators. The replay takes the shortest of all signed rotations of the lower-prime LLL rows, breaking ties lexicographically. Its generators are $-1,Y$ and
$$
        1+Y^j+\cdots+Y^{(k-1)j},\qquad 1\le j,k<2m,\quad j,k\text{ odd}.
$$
The sums are global units because numerator and denominator in $(1-Y^{jk})/(1-Y^j)$ generate the same dyadic prime ideal. At a threshold $B$ this algorithm covers every original minimum with $q(f)\le B$ and $N(f)\bmod8S\in hG$. No bound on the exponents of the specified units is needed.

Put $\lambda=1-Y$. The filtration by $1+\lambda^j S$ modulo $8S=\lambda^{3m}S$ has binary successive quotients. Choose a generator $g_j$ of smallest nontrivial depth $j=v_\lambda(g_j-1)$. Multiply the other generators at that depth by $g_j$, retain the deeper ones and adjoin $g_j^2$. These generate the kernel at this digit: each original generator differs from its replacement by at most one pivot factor, and any kernel element has even total pivot exponent. The group is abelian. Depth strictly increases and the generator count never increases. This costs polynomially many operations on polynomial-bit data. Products of the recorded pivots with binary exponents parametrize the finite group bijectively.

Let $v=v_\lambda(h)$, truncated at $3m$. Any native minimum satisfies $v_\lambda(Nf)=v_{1-X}(f)<m$. Otherwise $1+i$ divides $f$ in $R$, where $i=X^m$. This factor is a unit at $P$, so division gives a nonzero native word of half the squared length.

For $v<m$, a pivot changes the reading first at digit $v+j$. Those with $j<2m-v$ distinguish the low readings modulo four. For a representative $r$ of such a reading, the pivots at $2m-v\le j<3m-v$ give one affine binary space of high digits, with directions $r(g_j-1)/4\bmod 2S$. The cross term $r(g-1)(g'-1)$ has valuation at least $4m-v\ge3m$. Distinct pivot depths give independent directions. Later pivots fix the entire reading. This accounts for the stabilizer of nonunit $h$. With $t$ effective high pivots, a base and $t$ directions cover all $2^t$ readings.

## Cutting the low orbit by physical energy

Write $\pi=1-X$. At depths $j<n$ the relative norm gives a bijection $R/\pi^j R\to S/\lambda^j S$. At $j=n$ a reading modulo four determines at most two physical parity words. Lift one digit at a time by testing the two children. [Dyadic norm proof and sign equations](RELATIVE_NORM_DIGITS.md)

Traverse the unit pivots in order of their first effective digit while lifting the physical prefix. Given its parity representative $c$ modulo $\pi^j$, compute the minimum Hamming weight of **any** completion. In the binary power basis the condition is $x+c\in(1+X)^j$. Start with costs $(0,1)$ per site. At length $2l$ split $x$ into its length-$l$ halves $a,b$ and use $a+X^l b=(a+b)+(1+X)^l b$.

* For $j<l$, minimize each pair's cost at fixed xor and recurse on the xor, using the xor of the halves of $c$ as its representative.
* For $j\ge l$, the xor is fixed pointwise. Substitute it in each pair, retain the right half and recurse with cutoff $j-l$ and the right half of $c$.

At length one take the cheaper allowed bit. The total processed length is less than twice the original length. A lower bound exceeding $B$ excludes the subtree. This prices the two halves together for the dyadic restriction. The original prime congruence is verified on every returned word.

Let $W$ be the maximum surviving width at any depth, counting the possible final parity fork. There are $O(n(1+W))$ prefix trials, including rejected children. At the leaves the parity cost is its weight. Let $D$ be the largest remaining excess $B-\mathrm{wt}(c)$, or zero for an empty list. At most $\lfloor D/4\rfloor$ exceptional positions need magnitudes beyond the least ones. For each magnitude branch the third norm digit gives one binary linear sign system, reduced modulo the high-digit space above. If $k_0$ is the largest nullity of a consistent system (zero for an empty list), the total work is bounded by
$$
 \operatorname{poly}(S_{\rm in},n,\log(2+B))\,(1+W)
 [n(1+\sqrt B)]^{O(1+D/4)}2^{k_0}.
$$
Here the written input includes the generators. The cap in the replay returns an inconclusive result if exceeded. A uniform bound still requires both a source orbit covering a true minimum and bounds on widths, excesses and nullities. Failing to find a word in one orbit cannot certify emptiness outside that orbit.

## Input-only replay

Run `python3 experiments/relative_norm_unit_orbit.py` with python-flint. For $n=16$, $p=99713$, $\omega=43978$, the lower basis gives $h=(-3,1,-2,1,0,-1,2,2)$ of squared length 24. The native basis supplies the incumbent ten and strict search cap nine. Writing $u_k=(1-Y^k)/(1-Y)$ gives each ratio as $u_{jk}/u_j$. The resulting eight generators give a group of order 8,192. Of 1,024 low readings, 704 survive the physical-prefix test. Eight high readings per surviving key are represented by a base and three directions. The search tests 9,344 sign candidates and returns 32 improving words. Exhaustion of the native sphere through seven certifies minimum eight. This previously studied input was selected after trials.

The simple multiplier $1+Y^3+Y^6$ already gives the **exact** relative norm of one recovered vector. The dyadic decoder replay separately checks a source with a different exact relative norm. The new step here is obtaining the reading in a lower field before choosing either physical half of the winner. [Unit orbit and exact replay](../code/experiments/relative_norm_unit_orbit.py)

## Testing an orbit and constraining the parity before listing it

For a proposed reading $z$, membership in $hG$ costs polynomial time even when the orbit is exponentially large. Start at $r=h$ and let $d=v_\lambda(z-r)$ truncated at $3m$. At $d=3m$ return success. Otherwise the only pivot that can fix the first difference has depth $d-v$. If absent, exclude the reading. If present, multiply by it and continue. Distinct pivot depths make these choices forced. This checks a supplied reading; it does not produce an unknown winning one.

The real phase of circular units also restricts physical parity without a group enumeration. Every circular unit here satisfies $u/\bar u=Y^{2j}$ for some $j$, by conjugating the geometric sums. Put $h_0=h/\lambda^v$ and $f_0=f/\pi^v$, both dyadic units for a matching word. From $N(f)\equiv hu\pmod{8S}$ one obtains $N(f_0)\equiv h_0u\pmod{4S}$ since $3m-v\ge2m$. Hence
$$
       N(f_0/\bar f_0)\equiv (h_0/\bar h_0)Y^{2j}\pmod{4S}.
$$
Compute the at most two unit preimages $c$ of $h_0/\bar h_0$ modulo $2R$. They determine the preimages of the right-hand side by multiplication by $Y^j$. Since $\pi/\bar\pi=-X$, the parity $b=f\bmod2R$ satisfies $b=X^{v+2j}c\bar b$. Rotating $f$ by $X^{-j}$ absorbs $2j$ and preserves native membership and energy. Thus up to rotation every covered word satisfies one of at most two explicit **binary linear systems** $b=X^v c\bar b$. The unit orbit includes $-Y$, so rotating preserves its norm readings. For a parity obtained this way one can sift its norm modulo four, construct the high affine fiber on success, then use the sign solver. Finding all low-weight words of these binary systems can still be expensive.

On the degree-128 mixed control, the norm of the previously certified minimum is a dyadic unit. The circular group has order $2^{100}$. Sifting the reading against all 64 lower-prime LLL rows gives zero matches. The entire signed minimum orbit has the same outcome since relative norm of $X$ is $-Y\in G$. Positive dyadic powers on the rows cannot match a unit reading, and the rows' signed rotations are already absorbed by $G$. This guard applies to these written source rows. It shows exactly where that source menu fails on this instance. Run `python3 experiments/relative_norm_unit_orbit.py --mixed-control`. [Independent proof of the full native shell](UNIMODULAR_NEIGHBOR_FOLD.md)

The full low orbit up to rotation also has a single exact binary affine description. This reduces the degree-16 replay to 1,168 sign checks. [Compiling circular-unit parities](CIRCULAR_NORM_PARITY.md)
