# Classical replay of hidden quaternary frame descent

The blind search recovered a shortest vector from the supplied integer Gram and scalar-action matrices in two ordinarily indecomposable Type II code lattices. Their integer dimensions were 16 and 32, and their squared minima were 2 and 4. The dimension-32 example tests the substantive rootless case: a chain of two recovered involutions retained a vector of squared length four through a dimension-eight leaf. The degree-32 examples in the same program have integer dimension 64 and test structural identities with known graph coordinates. [Hidden-frame theorem](HIDDEN_QUATERNARY_DECODING.md) · [Acquisition replay](../code/experiments/hidden_quaternary_acquisition.py)

## What the blind search did

Each graph has two negacyclic tracks and integer dimension \(D=2n\). The program scrambles the basis by integral elementary transformations and calls its solver with only \(G,J\). A true sign flip must exchange two positive marked forms computed from these matrices. PARI/GP supplies an isometry between the forms and generators of the target form's ordinary automorphism group. The program traverses the resulting coset, testing \(TJ=-JT\), \(T^2=I\) and \(T^TGT=G\) exactly. It uses the integral kernel of \(T-I\), restricts the Gram and \(J^2\), and stops after its first successful leaf. The separate parent search checks for squared norm two. A graph-aware integer test independently verifies the parent minimum.

| Field degree | Integer dimensions along the successful path | Marked group orders | Coset elements tested at successive nodes | Accepted involutions / leaves visited | Leaf / parent squared minimum |
| ---: | --- | --- | --- | --- | --- |
| 8 | 16 → 8 | 1,024 | 40 | 1 / 1 | 2 / 2 |
| 16 | 32 → 16 → 8 | 64, 256 | 10, 42 | 2 / 1 | 4 / 4 |

The two eigenspaces at each split have equal dimensions: 8 and 8 on the first input, and 16 and 16 then 8 and 8 on the second. The successful branches took the positive part. The group orders count available transformations; the fourth column counts transformations actually popped and tested, including unsuccessful ones. These traversal counts depend on PARI's generator ordering. In the known graph coordinates, the pure numerator indices are \(2{,}048\) at subfield degree four for the first input and \(8{,}388{,}608\), \(4{,}096\) at subfield degrees eight and four for the second.

Ordinary indecomposability can also be checked on the actual fixtures. In dimension 16 the graph has **480** norm-two roots. Their nonorthogonality graph has one connected component spanning rank 16; its integral root lattice has Gram determinant four. In an orthogonal direct sum of integral even lattices a norm-two vector lies in one summand. Nonorthogonal roots must lie in the same summand, and these roots span the entire real space. In dimension 32 the exact graph test excludes roots, so every frame axis of squared length four is shortest and must lie in a single summand. The nonzero modulo-four entries of the slope connect all 32 input and output coordinates. Projecting each systematic graph generator to a different summand would leave a second-track-only word, whose numerator must vanish modulo four. Thus every edge lies in one summand and connectedness forces a single summand. [Indecomposability argument](HIDDEN_QUATERNARY_DECODING.md#a-family-of-growing-ordinarily-indecomposable-lattices)

## Known-coordinate checks and low-index controls

In degree 32, the acquisition program checked two pure-subfield intersections on each of twelve quaternary lifts, compared their integer lattices in Hermite form, verified the expected indices and tested twelve intermediate sign flips. Each lift had binary slope weight seven supported on exponent class 1 modulo 4. As an additional audit, all twelve graphs had minimum four and connected full quaternary support. The independent root test checked 308,576 signed-pattern representatives per slope. This proves ordinary indecomposability for all twelve by the same frame-axis argument. The program also exhibits a mixed-parity graph where both prescribed coordinate sign flips fail membership.

The separate low-index program receives a slope in its graph coordinates. It computes a binary image by enumerating the span of the shifted multiplier and checks all \(4^8=65{,}536\) possible first words over the degree-eight coefficient ring for each input. Each original graph has field degree 16 and integer dimension 32. The additional root and quaternary-support checks give squared minimum four and ordinary indecomposability for all three.

| Slope | Binary weight / support stride | First parent intersection index | Fixed first residues | Even fixed first residues |
| --- | --- | ---: | ---: | ---: |
| Even block | 3 / 4 | 1 | 512 | 256 |
| Connected | 11 / 1 | 4 | 128 | 128 |
| Sparse | 7 / 1 | 64 | 32 | 32 |

For the even-block input the relevant additional restriction is of index two after taking the fixed part, as the last two columns show. The sparse input has lower binary slope weight than the connected example and a sixteenfold larger first parent intersection index. [Low-index theorem](HIDDEN_QUATERNARY_LOW_INDEX.md) · [Low-index replay](../code/experiments/hidden_quaternary_low_index.py)

The general algorithms enumerate complete scalar-intertwiner lists with a bounded-error quantum module-isometry subroutine. Their other steps include branches for commuting involutions, recovery of all norm-two roots through reflections, and blind enumeration of eligible small-index kernels in the low-index theorem. The classical blind replay exercises the anticommuting positive-eigenspace chain on two inputs, with ordinary marked-form isometry and PARI's finite low-norm enumeration substituting for the theoretical subroutines. The known-coordinate examples check identities and intersection sizes. These measurements give finite witnesses and leave the runtime of the general hidden search unmeasured. [Root-recovery theorem](REFLECTIVE_VECTORS.md) · [Exact graph-aware root test](FOUR_FRAME_GRAPH_CLASSES.md#uniformly-few-graphs-have-roots)

## Reproduction

From the repository root, the two defaults require Python 3, python-flint and PARI/GP on PATH. Local elapsed times were 16.98 seconds for the complete acquisition program, including its known-coordinate controls, and 0.39 seconds for the low-index program. The machine used Darwin arm64, Python 3.14.6, python-flint 0.9.0 and PARI/GP 2.17.4.

```sh
/usr/bin/time -p python3 -B experiments/hidden_quaternary_acquisition.py
/usr/bin/time -p python3 -B experiments/hidden_quaternary_low_index.py
```

The following reproduces the independent shell and connectivity checks. An output pair \((4,1)\) means no norm-two root and a connected quaternary support graph. The support graph is a bipartite circulant, so its number of components is the greatest common divisor of \(n\) and all differences of supported coefficient indices.

```sh
PYTHONPATH=experiments python3 -B - <<'PY'
from ast import literal_eval
from math import gcd
from random import Random
import hidden_quaternary_acquisition as h
from hidden_quaternary_low_index import generators

def check(f, tests):
    support = [i for i, x in enumerate(f) if x % 4]
    components = gcd(len(f), *(i - support[0] for i in support))
    return (2 if h.first_root(f, tests) else 4, components)

tests16 = list(h.patterns(16))
print("blind rootless", check(h.make_slope(16, (0,)*7 + (1,)), tests16))
print("low index", [(name, check(f, tests16)) for name, f in generators(16)])

base = (0, 1, 1, 1, 1, 3, 1, 3)
g = [base[j//4] if j % 4 == 0 else 0 for j in range(32)]
g = list(h.cyclic(g))[1]
rng = Random(304)
tests32 = list(h.patterns(32))
for _ in range(12):
    bits = [rng.randrange(2) for _ in range(16)]
    v = [2*x for x in bits + [0] + list(reversed(bits[1:]))]
    v[0] += 1
    assert check(h.convolution(g, v), tests32) == (4, 1)
print("12 rootless connected graphs;", len(tests32), "patterns each")

g, j = h.scrambled(*h.graph(8, h.make_slope(8, (0, 1, 0, 0))), 8)
output = h.pari({"G": g}, """
p=qflllgram(G);r=qfminim(p~*G*p,2,,2);v=p*r[3];print(r[1]);
print(vector(matsize(v)[2],i,Vec(v[,i])));
""")
v = h.Mat(literal_eval(output[1]))
pair = v * g * v.transpose()
remaining = set(range(v.nrows()))
parts = []
while remaining:
    pending = [remaining.pop()]
    block = []
    while pending:
        i = pending.pop()
        block.append(i)
        neighbors = {k for k in remaining if pair[i,k]}
        pending.extend(neighbors)
        remaining.difference_update(neighbors)
    basis = h.Mat([h.rows(v)[k] for k in block]).hnf()
    basis = h.Mat([row for row in h.rows(basis) if any(row)])
    parts.append((2*len(block), basis.nrows(), (basis*g*basis.transpose()).det()))
print("signed roots, component count/rank/determinant", output[0], parts)
PY
```

To reproduce the traversal counts, use the same coset generator with a counter at its exact pop operation. The published replay's solver and graph generators remain untouched on disk.

```sh
PYTHONPATH=experiments python3 -B - <<'PY'
import hidden_quaternary_acquisition as h

def counted(g, j, stats):
    order, base, gens = h.marked_isometries(g, j)
    d = g.nrows()
    ident = h.identity(d)
    seen, pending = {tuple(base.entries())}, [base]
    tested = 0
    while pending:
        t = pending.pop()
        tested += 1
        if t*j == -j*t and t*t == ident and t.transpose()*g*t == g:
            print(d, order, tested, d-(t-ident).rank(), d-(t+ident).rank())
            yield t
        for p in gens:
            c = p*t
            key = tuple(c.entries())
            if key not in seen:
                seen.add(key)
                pending.append(c)
    assert len(seen) == order

h.candidates = counted
for n, bits in [(8, (0,1,0,0)), (16, (0,)*7 + (1,))]:
    g, j = h.scrambled(*h.graph(n, h.make_slope(n, bits)), n)
    witness = h.acquire(g, j, n, {"leaves": 0})
    print("original squared norm", (witness.transpose()*g*witness)[0,0])
PY
```

The SHA-256 digests of the audited scripts were `313c6f210520958904cc1236bfaca2d695583db4de3403f4d408932761764320` (acquisition), `8a1b3df6b1cfaca841497aa6f37bf442c5631a85e211f4066797a9bdfeb89530` (low index) and `7149bbbe47a653e4ffa3f7bfa5af2a1f0ab8e11ca99b1c376417c36c87a6253a` (graph root oracle).
