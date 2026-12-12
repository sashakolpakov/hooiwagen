# Finding prime divisors from two generators

Two algebraic integers can reveal a prime at which both are units. This gives an input-derived list of candidate primes for a tower cut. A primitive combination means $xa+yb$ with $x,y\in\mathbb Z$ and $\gcd(x,y)=1$.

## The prime list for a whole pencil

Let $K=\mathbb Q(\zeta_{2n})$ for dyadic $n$, let $a,b\in O_K$ be nonzero, and set $r=a/b$ and $F=\mathbb Q(r)$. For every $\sigma\in\mathrm{Gal}(K/\mathbb Q)$ form
$$
                 D_\sigma=a\sigma(b)-b\sigma(a).
$$
Collect the rational prime divisors of $2|N(ab)|$ and of each nonzero $|N(D_\sigma)|$, using the norm from $K$. This uses at most $n$ Galois substitutions, polynomial-bit resultants and quantum polynomial-time integer factorization. For a pencil in a fractional ideal, first clear rational denominators and include their prime factors.

**Theorem.** If a rational prime $\ell$ outside this list divides the norm of a nonzero primitive combination $g=xa+yb$, then $\ell$ splits completely in $F$. Exactly one prime of $F$ above $\ell$ contributes to the divisor of $g$ in $K$. Every place of $K$ over that prime occurs, with the same valuation. This holds simultaneously for all primitive combinations, independently of the heights of $x,y$.

Indeed $a,b$ and all their conjugates are units at every place over $\ell$. At a place dividing $g$, primitivity implies $x\not\equiv0\bmod\ell$, so $r\equiv-y/x\in\mathbb F_\ell$. Distinct conjugates of $r$ stay distinct in the residue field. Equality would make a conjugate of a nonzero $D_\sigma$ divisible by the place. The Frobenius therefore fixes $r$ as an algebraic number. Its restriction to $F$ is the identity and $F/\mathbb Q$ is Galois because $K/\mathbb Q$ is abelian. With complete splitting, two distinct places of $F$ where $r$ takes $-y/x$ would likewise identify distinct conjugates in the same residue field. Thus there is one such place. Finally $g=b(xr+y)$ with $xr+y\in F$ and $b$ a unit above $\ell$. The extension to $K$ is unramified at $\ell$, which proves the valuation statement.

In particular, when $F=K$ the list acquires every rational prime dividing such a word at two distinct upper places, or at any place of residue degree greater than one. This includes arbitrarily large primes. A prime occurring at a single degree-one place with arbitrarily large valuation is consistent with the conclusion outside the list.

More generally let $a_1,\ldots,a_k$ be integral input words. Choose $k$ automorphisms $\sigma_i$ and form the determinant of $(\sigma_i(a_j))_{ij}$. If a primitive combination $g=\sum_j x_ja_j$ vanishes at all the places $\sigma_i^{-1}\mathfrak p$, the reduction of the matrix kills the nonzero vector of coefficient residues at $\mathfrak p$. Thus a nonzero determinant acquires the underlying rational prime through its norm. The $\sigma_i$ may come from powers of Frobenius at a single higher-degree place. Exhausting at most $n^k$ determinants has quasipolynomial cost for polylogarithmic $k$. A single vanishing equation on a split fiber supplies one row of this system.

## An exact degree-64 search

Use the coefficient lattice $P=\{f:f(51892)=0\bmod78977\}$ in $\mathbb Z[X]/(X^{64}+1)$. The replay takes the next energy level after the best row in the native LLL basis. At that level it orders the rows by absolute field norm and chooses the first pair for which the gcd of norms is 78977. This gives the squared-length-five rows 27 and 59. In ordinary row-index order this is the third admissible pair. Neither row norm is divisible by 257.

For the substitution $X\mapsto X^3$ the absolute norm is
$$
          |N(D_3)|=2^8\cdot257\cdot78977^2\cdot161181478273\cdot365628361196697857.
$$
The smallest odd split prime in this factorization distinct from the native prime is 257. At the roots $31$ and $31^3=236$ the ratio $a/b$ is 205 modulo 257. This discovers the rational prime before choosing any root orientations or consulting the minimum.

The replay now tries the $128$ differences $a\pm X^s b$ and uses the discovered prime to retain those vanishing at two distinct roots. Three pass. At $s=14$, $a-X^{14}b$ has squared length 6 and vanishes at 9 and 25. Division by $1-X$ in the negacyclic ring gives the original integral word
$$
                    -X-X^{19}-X^{20}-X^{23}.
$$
Its squared length is 4 and its norm is $2\cdot78977\cdot257^2$. Direct enumeration after pinning a signed rotation excludes all smaller nonzero energies. The original LLL basis also contains a shortest vector. This example verifies acquisition of a prime missed by both source norms and the subsequent change of pencil. The winning plane spanned by $a$ and $X^{14}b$ contains a binomial multiple of a shortest vector. The replay also verifies that its slope is nonreal, which makes this plane eligible for the height-independent subspace search. [Exact replay](../code/experiments/orbit_minor_panel.py) · [Pricing an entire anchor subspace](ANCHOR_SUBSPACE_RECOVERY.md) · [Using the prime list in a tower cut](TOWER_PANEL_TRANSFER.md#selecting-the-exceptional-prime-ideals-from-rational-data)

A height bound now prices all qualifying combinations from a nonreal two-row span. A separate degree-128 replay acquires an isolated 90-bit prime from two longer original-basis rows. [Pencil acquisition and replay](PENCIL_GUIDE_ACQUISITION.md) · [Selecting the auxiliary metric across the tower](TOWER_SPECTRAL_CORRECTIONS.md)
