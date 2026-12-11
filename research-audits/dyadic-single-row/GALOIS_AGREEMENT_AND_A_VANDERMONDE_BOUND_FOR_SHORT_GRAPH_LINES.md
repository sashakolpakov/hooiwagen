# Recovering a shortest graph word from Galois agreement and exterior products

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(\pi=1-\zeta_{2n}\). The input is the coefficient graph
\[
 L_{k,u}=\{(x,y)\in R^2:y-ux\in kR\}
\]
with its sum of squared coefficient norms \(q\), a binary-written power of two \(k\ge2\), and a representative of its multiplier \(u\bmod kR\). An already verified marked isometry to this presentation also suffices. The algorithm returns a physical shortest word under an input-computable inequality. It uses one lower-dimensional exact shortest-vector computation. No first word or slope is supplied. Acquiring the two cubic coordinate tracks from an arbitrary marked Gram carries a separate cost.

## Counting lines by a symmetric-power Vandermonde determinant

Write \(q_0(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\). Let \(J\) be any nonzero integral ideal of \(R\), \(D=(NJ)^{1/n}\), and consider the graph \(y\equiv ux\bmod J\). For \(s\ge2\) put
\[
 P_s=\prod_{r=0}^{s-1}\binom{s-1}{r},\qquad C_s=P_s^{1/[s(s-1)]}.
\]
If \(s\) distinct \(K\)-lines each contain a nonzero graph word of squared cost at most \(B\), then \(B\ge C_sD\).

Choose one such word on each line. Their pairwise determinants are nonzero elements of \(J\), each of absolute field norm at least \(NJ\). At a complex embedding normalize the two entries of each word to a unit vector \((a_i,b_i)\). The \(i\)-th row with entries \(\binom{s-1}{r}^{1/2}a_i^{s-1-r}b_i^r\) has norm one by the binomial theorem. The matrix determinant is, up to sign, \(P_s^{1/2}\prod_{i<j}(a_i b_j-a_j b_i)\), by the homogeneous Vandermonde identity. This identity also holds when a first coordinate vanishes. Hadamard bounds the squared product of the normalized wedges by \(P_s^{-1}\). For each pair, the geometric mean of its squared normalized wedge over the embeddings is at least \(D^2/B^2\). The numerator uses the ideal norm, and each denominator is a geometric mean of squared embedding lengths bounded by its physical mean. Multiplying over all pairs gives the assertion.

One has \(\log P_s=s^2/2+O(s\log(2s))\), using natural logarithms. In fact \(\log\binom jr=jH(r/j)+O(\log(2j))\) uniformly for \(j\ge1\), where \(H(v)=-v\log v-(1-v)\log(1-v)\) with continuous endpoint values. Its integral over the unit interval is \(1/2\), and its bounded variation gives an \(O(1)\) error in the unnormalized Riemann sum. Thus \(C_s\to\sqrt{\exp(1)}\). At every fixed ratio \(B/D<\sqrt{\exp(1)}\) the number of occupied lines is bounded by a constant depending on that ratio. The earlier pairwise spherical bound remains available for small \(s\), and the two inequalities can be tested separately. [Earlier pairwise bound and near-determinant algorithm](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md)

## Finding a physical word

Choose \(\sigma:\zeta\mapsto\zeta^{5^{2^a}}\) in the cyclic factor of the Galois group, and compute
\[
     J=(k,u-\sigma u)R,\qquad D=(NJ)^{1/n}.
\]
This calculation is independent of the representative of \(u\). The ideal \(J\) is supported at the unique dyadic place and is therefore invariant under \(\sigma\). All \(\sigma^j u\) have the same residue modulo \(J\). Consequently all \(\sigma^j w\) of a word \(w\in L_{k,u}\) belong to the single graph modulo \(J\) and have the same original squared norm.

Choose an integer \(s\ge2\) and let \(m\) be the largest power of two strictly below \(s\), capped at the order of \(\sigma\). If \(B<C_sD\), the projective orbit of every nonzero word through \(B\) contains fewer than \(s\) lines. Its size is a power of two, so \(\sigma^m\) fixes the line. For \(F=K^{\langle\sigma^m\rangle}\), its slope belongs to \(\mathbb P^1(F)\), including the vertical line. This is a standard dyadic CM subfield containing \(i\), and \([F:\mathbb Q]=[K:K^{\langle\sigma\rangle}]m\).

For the orbit of one original word the test permits an additional input refinement. Compute \(D_d=(N(k,u-\sigma^du))^{1/n}\) for \(1\le d<s\) and replace \(D\) by
\[
       D_{\rm av}=\left(\prod_{d=1}^{s-1}D_d^{s-d}\right)^{2/[s(s-1)]}.
\]
If the projective orbit has at least \(s\) elements, its first \(s\) conjugates are pairwise distinct as lines. Their \((i,j)\) wedge belongs to \((k,\sigma^iu-\sigma^ju)\), of norm \(D_{j-i}^n\). Multiplying those individual estimates in the same Vandermonde inequality gives \(B\ge C_sD_{\rm av}\). All \(D_d\ge D\) because \(\sigma^d u\equiv u\bmod J\). The stronger measured inequality uses only polynomially many additional ideal and integer operations. A separate search using the first two determinant values treats larger ratios by computing a short field-linear recurrence. [Two-determinant search](TWO_GALOIS_DETERMINANTS_RECOVER_A_SHORTEST_GRAPH_WORD.md)

The descent from slopes to physical words requires an additional integral step. Write a slope as \((A,D_0)\in O_F^2\setminus\{0\}\), with \(\mathfrak c=(A,D_0)O_F\), and parameterize its words by \(z(A,D_0)\). The two-coordinate integrality condition is \(z\in\mathfrak c^{-1}R\). The graph cuts out an ideal between \(k\mathfrak c^{-1}R\) and \(\mathfrak c^{-1}R\). Since \(k\) is dyadic, that ideal has the form \(\pi^j\mathfrak bR\) for a fractional \(O_F\)-ideal \(\mathfrak b\) and \(0\le j<e=[K:F]\). This follows by dividing its relative dyadic exponent by \(e\). Expand \(z=\sum_{i<e}\zeta^i z_i\) in \(\mathfrak bR\). All \(z_i\) belong to \(\mathfrak b\), and their physical costs add with the same lower-field metric of weight \(A\bar A+D_0\bar D_0\), by relative trace orthogonality.

Let \(z_*\) minimize this lower metric on \(\mathfrak b\setminus\{0\}\). For \(j=0\) its fixed packet is feasible. For \(j>0\), \((1+i)z_*\) is feasible in the fixed packet since \(1+i\) belongs to the prime over two in \(F\), and its cost is exactly twice that of \(z_*\). Every word with two or more occupied packets costs at least this much. A minimizing word with one occupied packet rotates into \(F^2\), preserving the graph, the line and the grade. Every eligible line therefore attains its own minimum in the lower physical section. The argument includes fractional nonprincipal parameter ideals. [Original single-packet argument](SHARED_SUBFIELD_METRICS_FOR_SHORT_LINES.md)

Construct \(L_{k,u}\cap F^2\) by integer normal forms and compute its minimum \(B_F\) and a witness in its inherited coefficient metric. Whenever \(B_F<C_sD\), this witness is an original shortest word. Indeed every shorter word would have an eligible slope and hence a lower physical representative through the same cap. For a supplied decision cap \(B<C_sD\), the answer is equivalently \(B_F\le B\). The general result guarantees a winner and its value. Additional ties outside the lower section can exist.

With \(f=[F:\mathbb Q]\) the time is deterministic \(2^{O(f)}\operatorname{poly}(n,\beta)\), where \(\beta\) is the original bit length. It consists of one exact shortest-vector computation in ordinary rank \(2f\), normal forms on the written graph and integer comparisons. For the threshold one compares \(B^{ns(s-1)}\) with \((NJ)^{s(s-1)}P_s^n\), clearing denominators. Taking \(2\le s\le2n\) suffices and gives polynomial bit lengths outside the lower-dimensional call. One may try the powers of two \(s\) and the cyclic subgroups whose output degree fits a chosen budget. A failed inequality still leaves the measured incumbent. For \(f=O(\log^2 n)\) this gives strict quasipolynomial time at the original input height. Graphs of growing \(\mu(L_{k,u})/k\) exceed the constant-ratio coverage of this argument. [Native large-minimum graphs](NATIVE_GRAPH_HALF_PROJECTIONS.md)

## An exact family at three halves of the modulus

Let \(t\ge128\) be dyadic, \(n=t^2\), \(k=8t^2\), and \(E=\mathbb Q(\xi)\) with \(\xi=\zeta^{n/4}\) of order eight. Put \(V=\xi+\xi^2-3\xi^3\), \(l=63n/64+1\), and choose any \(h\in R\) that is a unit at the dyadic prime. Define
\[
 u=V+8t+(k/2)\pi^l h\pmod{kR}.
\]
The \(2^{\,n/64-2}\) unit choices modulo \(\pi^{n-l}\) give distinct graph multipliers. Both projected lattices are cubic since \(u\) is a unit modulo \(k\). After subtracting \(V+8t\) and dividing by \(k/2\), the residual has odd valuation \(l<n\), so it has no representative in the degree-64 subfield modulo two.

The physical word \(t(1,V)\) belongs to the graph and has grade \(B=12t^2=3k/2\). Take \(\sigma:\zeta\mapsto\zeta^{25}\), which fixes \(E\). Here \(D\ge k2^{-1/64}\) because \(\sigma\) preserves every power of the dyadic prime. For \(s=32\) one has \((3/2)2^{1/64}<C_{32}\). An exact integer check is \(2^{63\cdot992}P_{32}^{64}>3^{64\cdot992}\). Every affordable slope therefore lies in \(F=\mathbb Q(\zeta^{n/64})\). The pairwise threshold \(\sqrt2D\) lies below this cap even at \(D=k\).

If \((x,y)\in L_{k,u}\cap F^2\), the graph equation gives \(\pi^l h x\in O_F+2R\) upon subtracting \((V+8t)x\) and dividing by \(k/2\). Every nonzero residue from \(O_F\) has \(\pi\)-valuation divisible by \(n/64\). If \(\pi^l h x\) survives modulo \(2\), its valuation is \(1\bmod n/64\). Thus it vanishes, \(v_\pi(x)\ge n-l\) for \(x\ne0\), and the lower-section graph lies in the graph with multiplier \(V+8t\).

The latter graph over \(O_F\) splits into orthogonal quartic packets because its multiplier belongs to \(O_E\). In \(E^2\), consider the coefficient graph \(w=(a,b)\), \(b=Va+8z\). The map
\[
       w\longmapsto (x,y)=tw+(z,Vz)
\]
is a bijection onto the graph of \(V+8t\) modulo \(8t^2\). Its matrix on parameters \((a,z)\) has columns \(t(1,V)\) and \((1,V+8t)\), which have determinant \(8t^2\) and first row \((t,1)\). In coefficient length the norm of \(w\mapsto(z,Vz)\) is at most \(26/8=13/4\). Multiplication by \(V\) has operator norm at most \(\|V\|_1=5\), and \(z=(b-Va)/8\). Each nonzero transformed packet has cost at least \(12(t-13/4)^2\), using the quartic count below. Thus only one packet can occur through \(B\). Its preimage cost is at most \(12/(1-13/(4t))^2<13\), and so belongs to the original grade-12 shell.

For that packet \(x=ta+z\), up to a rotation by a packet position. Its required valuation is at least \(n-l=n/64-1>0\). This is equivalent to even binary augmentation of the quartic \(z\). Indeed all quartic valuations are multiples of \(n/4\), and a root rotation preserves valuation. In the following exact histogram the second column is the ordinary coefficient pairing and the third is squared cost.

| Augmentation of \(z\) modulo two | \(\langle w,(z,Vz)\rangle\) | \(q(z,Vz)\) | Number of words |
|---:|---:|---:|---:|
| 1 | \(-6\) | 12 | 16 |
| 1 | 6 | 12 | 16 |
| 0 | 0 | 24 | 8 |
| 0 | 0 | 0 | 8 |

The transformed cost is \(12t^2+2t\langle w,(z,Vz)\rangle+q(z,Vz)\). Hence the only lower words through \(B\) are root rotations of \(t(1,V)\). By the single-packet argument, each original winning line has a lower winner. Its slope must therefore be \(V\). On that line \(y=Vx\), membership requires \((8t+(k/2)\pi^l h)x\in kR\). The first term in the parenthesis has strictly smaller dyadic valuation, and \(k\) has no odd prime factor. The parameter lattice is exactly \(tR\). For \(x=ta\) the cost is \(t^2q(a,Va)\). The quartic count with \(z=0\), applied packetwise, gives exactly the root multiples of \(t(1,V)\) at the winning grade. Thus the full first shell has \(2n\) words and the exact grade is \(3k/2\). Its normalized minimum is \(3/2\), since \(g(L)=k\) for squared covolume to the reciprocal rank. Both ordinary projected balls already contain all \(2^n\) sign vectors. The 128-dimensional lower solve and its rigorous global test take polynomial time in these written inputs.

The following exhaustive replay uses integer operations. Any word through 12 has each entry at most three in magnitude. For each first coordinate there is consequently at most one second coordinate with the prescribed residue modulo eight. A word with zero first coordinate through this cap must be zero.

~~~python
from collections import Counter
from itertools import product
from math import comb, prod

def multiply(a, b):
    c = [0] * 4
    for i in range(4):
        for j in range(4):
            sign = 1 if i + j < 4 else -1
            c[(i + j) % 4] += sign * a[i] * b[j]
    return tuple(c)

def norm(a):
    return sum(x*x for x in a)

V = (0, 1, 1, -3)
histogram = Counter()
for a in product(range(-3, 4), repeat=4):
    if not any(a):
        continue
    va = multiply(V, a)
    b = tuple((x + 4) % 8 - 4 for x in va)
    grade = norm(a) + norm(b)
    if grade > 12:
        continue
    assert grade == 12
    z = tuple((v - x) // 8 for v, x in zip(b, va))
    vz = multiply(V, z)
    pairing = sum(v*x for v, x in zip(a+b, z+vz))
    histogram[(sum(z) % 2, pairing, norm(z) + norm(vz))] += 1
assert histogram == {(1, -6, 12): 16, (1, 6, 12): 16,
                     (0, 0, 24): 8, (0, 0, 0): 8}
P = prod(comb(31, j) for j in range(32))
assert 2**(63*992) * P**64 > 3**(64*992)
~~~
