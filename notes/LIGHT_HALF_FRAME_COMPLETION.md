# Exact completion from the lighter conductor component

For the native input `n=8, p=3217, ω=279`, the identity frame finds a physical vector of squared length 11 on its fifth four-dimensional nearest-plane query. Eighteen queries in total certify the minimum and recover all 16 shortest vectors. The same calculation applied to a signed rational frame with 94,979,777 raw walks recovers the minimum on its eighth query. Both searches start with the trial cap $3n/2=12$. The native vector $(-2,1,-1,-2,-1,1,0,0)$ independently verifies that this cap is attained.

## When one opposite-component computation suffices

Let $P$ be a native lattice in even dimension $n=2m$, with squared coefficient norm $q$ and signed rotation $J$. Let $A$ be an invertible rational matrix commuting with $J$, with $AP\subseteq\mathbb Z^n$. Suppose an input certificate gives $C_B\ge\lfloor\|A\|_{\rm op}^2B\rfloor$. Write $y=Ax$ and interleave its even and odd components $a,b\in\mathbb Z^m$. Let
$$
\Lambda=\{a:(a,0)_{\rm interleaved}\in AP\}.
$$
Given $b$, the possible $a$'s are an empty set or an integral coset of $\Lambda$, computable by Hermite normal form. If a basis of $\Lambda$ has every squared Gram–Schmidt length strictly greater than $4C_B$, one nearest-plane pass at the origin gives the only possible completion of norm at most $\sqrt{C_B}$. Indeed, at the last basis index, an incumbent within this radius has projected coefficient strictly less than half a basis step from the requested center. Its integer coefficient must be the nearest one. Subtracting that step and projecting orthogonally preserves the bound. Induction proves the claim, including for a coset that ultimately has no affordable completion.

At least one component of an affordable $y$ has squared length at most $\lfloor C_B/2\rfloor$. Applying $J$ if necessary puts this component in the odd positions. Powers of $J^2$ then allow one representative for each signed negacyclic orbit of $b$. Enumerate these representatives, complete $a$, recover $x=A^{-1}y$, and price $q(x)$ in the original lattice. This covers every physical solution up to rotation. The number of light representatives and the separation of the opposite kernel are input-dependent. In particular, the lemma gives a local test and a work bound in terms of that catalog size.

## Two independent frame checks on the same input

The physical lattice consists of the $x\in\mathbb Z^8$ satisfying $\sum_i x_i279^i=0\bmod3217$. In the identity frame the opposite kernel is the kernel of $(1,\omega^2,\omega^4,\omega^6)\bmod p$. Exact LLL gives consecutive squared Gram–Schmidt lengths
$$
57,\quad 3233/57,\quad 183369/3233,\quad 3217/57.
$$
Every value exceeds $4\cdot12$, so a single pass suffices at the initial cap. The first successful odd component is $(-1,0,0,-1)$.

A second frame checks the method on a larger raw graph. Specify $A=S/p$ by the rows $J^jv$ of $S$, where
$$
v=(3348,1162,2498,2070,1687,-2226,-3390,3205).
$$
This row is obtained by centering $131\omega^i\bmod p$ and adding $p(1,0,1,1,1,-1,-1,1)$. The written multiplier and lifts specify this diagnostic frame. Since its rows modulo $p$ are scalar multiples of the native check, $AP$ is integral. The replay verifies positive definiteness of $382235p^2 I-65536S^\mathsf TS$ by its eight leading minors, so it may take $C_B=\lfloor382235 B/65536\rfloor$. Each row has squared norm $16366/3217$ after scaling. Cauchy's inequality bounds every integral raw digit by 7 in absolute value at cap 12. The 94,979,777 count includes every tuple of these digits with $q(y)\le69$, including zero.

For either frame, applying $A$ to a native basis and computing Hermite normal form gives the exact raw congruence $h\cdot y=0\bmod D$. In the second frame $D=1946114$ and
$$
h=(1518935,1319511,768851,1072119,1876339,267299,172799,1).
$$
The check is primitive, annihilates the basis images, and has index equal to their determinant. The first coefficient is invertible modulo $D$, so each proposed $b$ directly specifies an opposite coset. In this frame the squared Gram–Schmidt lengths of its homogeneous lattice are
$$
1426,\quad1989795/1426,\quad2775158564/1989795,\quad973057/713,
$$
all exceeding $4\cdot69$. The first winning odd component is $(-1,-1,1,0)$, with raw completion $(-5,-1,-3,-1,-5,1,0,0)$. Both frames return the same physical vector
$$
(-1,-1,-2,0,-2,0,0,-1).
$$

## Work and certification

The replay orders odd components by squared energy, then lexicographically by signed orbit representative. Its single catalog through physical cap 11 also contains every class needed for cap 10.

| Exact count | Identity frame | Signed frame |
| --- | ---: | ---: |
| Raw words in the cap-12 input graph | 101,041 | 94,979,777 |
| Digit prefixes visited while generating the cap-11 half catalog, including the empty prefix | 221 | 5,929 |
| Literal light halves reached | 137 | 5,065 |
| Four-dimensional queries through the first strict improvement | 5 | 8 |
| Classes covering every physical word through 10 | 18 | 527 |
| Four-dimensional queries in the entire cap-11 catalog | 18 | 634 |
| Nonzero complete raw candidates surviving the cap-11 raw bound | 1 | 4 |
| Winning half classes | 1 | 1 |
| Distinct physical minima after rotation | 16 | 16 |

The expensive operations per frame are one eight-dimensional integral image/Hermite calculation, one four-dimensional reduction, and four exact rounding steps per light representative. The raw population uses a separate univariate energy-count recurrence. All four survivors in the signed frame receive an exact physical price. None costs 10 or less. The combination of an occupied cap 11 and the exhausted lower cap certifies $\mu=11$. The identity frame uses no frame search. For growing inputs, neither the Gram–Schmidt inequality nor a quasipolynomial count of light components has been established uniformly.

The standalone replay requires `python-flint` and uses exact integer or rational arithmetic throughout. Run `python3 experiments/light_half_frame_completion.py`. [Replay](../code/experiments/light_half_frame_completion.py)

A Boolean lower-grade query can veto an entire set of supports in the other child. On a degree-128 prime these exclusions certify all ten shortest rotation orbits. [Support deletion and original verification](DELETED_HALF_SUPPORTS.md)
