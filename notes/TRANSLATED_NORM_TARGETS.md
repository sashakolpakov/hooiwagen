# Selecting a native word from two translated norm readings

At degree 16 the three distinct circular-unit orbits obtained from all lower-prime LLL rows miss every original word through squared length 14. Two of these same lower sources detect a shortest word after two different translations. The word has squared length 14. Neither the original LLL basis nor any difference of its signed rotations improves on 15.

## The two searches share the original word

Let $P$ be the evaluation ideal at a split odd prime $p$ with root $\omega$ of order $2n$, where $n=2m\ge4$ is dyadic. Use the coefficient norm $q$, the upper root $X$, $Y=X^2$ and the norm $N(a+Xb)=a^2-Yb^2$ to the lower field. Let $G$ be the lower circular-unit group modulo eight. Choose two lower-prime elements $h_1,h_2$ and two known native shifts $s_1,s_2$. Search for a nonzero $f\in P$ at the original threshold $B$ for which
$$
                   N(f+s_i)\bmod8\in h_iG\qquad(i=1,2).
$$
Both translated words are native because the shifts are in $P$. Their squared lengths may exceed $B$. Each norm constraint is imposed on its translated word while the energy and final evaluation are imposed on $f$. The search requires neither $N(f)\in h_iG$ nor a given parity, sign or coefficient of the winner.

In the physical binary ring $T=\mathbb F_2[X]/(X^n+1)$ put $A=X+X^{-1}$ and $D=\mathbb F_2[A]/A^m$. For each $h_i$ compute a base parity $b_i$ from its reading modulo four. An empty preimage excludes that source. The complete physical parity set up to root rotation is the affine space $b_i+b_iAD$. [Circular-unit parity theorem](CIRCULAR_NORM_PARITY.md)

For the two oriented charts solve the simultaneous binary equations
$$
 b+(s_1\bmod2)\in b_1+b_1AD,\qquad
 b+(s_2\bmod2)\in b_2+b_2AD.
$$
Here $b$ is the parity of $f$ and rotations have been absorbed into $b_1,b_2$. Guesses of orientations cost at most $n^2$ for a fixed shift pair. For shift menus closed under signed root rotations, rotate $f$ and both shifts simultaneously to fix the first orientation. There are then $n$ choices of relative orientation per ordered pair of written shifts.

The replay chooses $v_{1-Y}(h_1)=1$ and $v_{1-Y}(h_2)=0$. Every orientation pair has at most **one** common original parity. To see this, write $\pi=1+X$. The ring $T$ is free over $D$ on $1,\pi$, since $A^j$ and $\pi A^j$ have distinct $\pi$-valuations $2j,2j+1$ for $0\le j<m$. The valuations of $b_1,b_2$ are respectively one and zero by the local norm theorem. Modulo $A$, the two $D$-coordinate columns are $\pi$ and one of $1,1+\pi$ in $\mathbb F_2[\pi]/\pi^2$. They remain independent after any orientations. Their determinant is a unit of $D$, hence their $D$-lines meet only in zero. This proves the singleton assertion for every affine translate. Binary row reduction finds the parity or certifies an empty intersection. [Valuations and norm inversion](RELATIVE_NORM_DIGITS.md)

## Pricing one parity at both readings

Discard a parity whose Hamming weight exceeds $B$. On an exact integer shell $q(f)=B$, also require $\mathrm{wt}(b)\equiv B\pmod4$. Enumerate exceptional magnitudes of $f$ and signs of its nonzero even coordinates by the existing norm decoder. For a resulting base $f^0$, the signs on its odd sites remain unknown. For each $i$, sift the low norm of the parity of $f^0+s_i$ in the orbit of $h_i$. This produces a representative modulo eight and the binary direction space of the high bits above that low reading.

For any physical integer word $w$, the high change on adding $2z$ is
$$
       [N(w+2z)-N(w)]/4
           =\operatorname{even}(w\tau z)+N(z)\pmod2,
$$
where $\tau X=-X$ and $\operatorname{even}(a+Xb)=a$. This is binary linear in $z$ because $N(z)\bmod2$ is additive. Flipping the sign at an odd site of $f^0$ uses the same binary increment $z$ in both translated words. Reduce the two sets of columns modulo their respective high direction spaces, stack them, and solve a single binary system. The replay caches columns by the shifted parity and adjusts the right-hand side for the actual integer base. Enumerate its joint sign solutions, check $f(\omega)=0\bmod p$ at the original energy, and directly sift both complete norm readings on success. [Affine high fibers and sign equations](RELATIVE_NORM_DIGITS.md)

The following cost bound applies to the transverse source valuations $v_1=1$ and $v_2=0$, both strictly below $m$, with a nonempty low preimage for each. For $L$ ordered shift pairs in the rotation-closed menu with the orientations normalized as above there are at most $nL$ binary intersection tests. The additional work is polynomial in the written input and the number of tested orientation pairs times
$$
    [n(1+\sqrt B)]^{O(1+E/4)}2^\nu,
$$
where $E$ is the maximum surviving $B-\mathrm{wt}(b)$ and $\nu$ is the largest nullity of a consistent joint sign system. This includes building the circular filtration, inspecting rejected orientations and pricing the exceptional magnitudes once for $f$. Multiple pairs of lower sources cost the sum of their trial budgets. For fixed written sources and shifts the guarantee is exact on the covered words. Exhaustion of a shift menu establishes emptiness within its accepted norm orbits. Selecting a covering menu with quasipolynomial total cost on all native inputs remains open.

## Input-only replay and independent controls

Run `python3 experiments/translated_norm_targets.py` with python-flint. Use $p=4166689$, $\omega=3129791$, $n=16$. The replay constructs both evaluation kernels, reduces their bases at $\delta=.99$ with exact Gram arithmetic, and derives the tested shell as the native basis incumbent minus one. The eight lower rows give four distinct signed rotation classes. Exact group membership modulo eight partitions these into three circular-unit orbits, with the anchors of energies 71 and 77 in the same orbit. The control runs all four signed rotation representatives, including the duplicate circular orbit. Exhausting their direct selectors through 14 uses 187,152 signed native tests and produces no word. The 256 distinct signed rotations of native reduced rows have least energy 15. The least energy among their 32,640 unordered pair differences is also 15.

For each of the two chosen valuations use the least-energy lower anchor, breaking ties lexicographically after normalizing by signed rotations. The anchors have squared lengths 74 and 71. Sort native signed rotations by energy and coefficient tuple. The exact shell parity and the two anchor valuations select the eligible shifts in each position. The search tries ordered shift pairs and all relative orientations until a verified word is found. It supplies no winning shifts or original word to the selector.

The winning shifts cost 16 and 17. Their translated words cost 26 and 19. The original word is
$$
    (1,0,0,0,-1,0,0,0,2,-1,1,-1,1,2,0,0).
$$
The search made 3,695 orientation tests. Of these, 924 gave a parity of affordable weight and correct residue modulo four, comprising 96 distinct original parities. Magnitude enumeration visited 101,620 bases through the bound. Of these, 91,456 had the exact energy. The combined systems left 21,712 sign assignments to test against the native prime. The winning sign system had nullity zero. The selector uses binary intersections, high-bit equations and direct evaluations. Independent exact sphere enumeration needed 2,275 nodes to exclude all smaller energies and certify minimum 14. [Replay](../code/experiments/translated_norm_targets.py) · [Exact sphere verification](../code/experiments/native_support_sphere.py)

The fixture was selected after trials. Its exploratory scan tested 18,203 split primes from 16,385 through 4,166,689, choosing one primitive root per prime. Exact native searches were used during fixture selection to check where the reduced basis missed a minimum and to diagnose candidate source overlaps. This was the second prime in that scan where the first independently recovered minimum missed every tested direct lower orbit. The fixed replay reconstructs the outputs from the stated prime and root using the deterministic choices above.
