# A binary-cutoff obstruction for parametric cycle envelopes

Even on an actual degree-two output of the homogeneous-cycle reduction, the sets of affordable values of the boundary carry and shared gadget residue each have exponentially many intervals in the written input size. One rounding operation prices the boundary exactly through the cutoff on this family. This distinguishes short arithmetic response formulas from short lists of ordinary polynomial path pieces. [Homogeneous cycle reduction](../../../HOMOGENEOUS_INTEGER_CYCLE.md)

## What the path theorems assume

Chakraborty, Fischer, Lachish and Yuster's Theorem 1.2 preprocesses an explicitly given finite graph with each edge a univariate polynomial in the same real parameter. For fixed degree the preprocessing is quasipolynomial in the number of vertices, with polynomial-intersection work charged, followed by $O(\log^2 N)$ instantiation for a vertex pair. Theorem 1.1's faster preprocessing applies to linear edge functions. Chillara, Gajjar and Raja's Theorem 5 bounds the size of a shortest-path cover for univariate degree-$d$ edge weights on $N$ vertices by $N^{O(\log N+\log d)}$. Their Theorem 7 gives a point-query data structure after preprocessing. Theorem 2 allows several common real parameters for affine edge functions on a DAG. Each theorem starts with the weighted graph and parameterization. It does not construct a bounded graph from a binary-sized integer transition relation. [STACS 2010, Theorems 1.1–1.2](https://drops.dagstuhl.de/storage/00lipics/lipics-vol005-stacs2010/LIPIcs.STACS.2010.2452/LIPIcs.STACS.2010.2452.pdf#page=3) · [Chillara, Gajjar and Raja, Theorems 2, 5 and 7](https://arxiv.org/html/2607.21055v1)

## An exact envelope on reduction outputs

Work in $R=\mathbb Z[i]$, $n=2$, with the rank-one source $U=0$, or the free square lattice. Take a binary squared-length cap $B=L^2+1$ for growing positive $L$. It is a permitted basis-vector cap because $(L,1)$ is primitive. Use the source compiler's $a=32(B+2)$, $K=1+a^2$, $T=K(B+1/2)$. Choose an even admissible $t>V$ with $t>\sqrt{KT}+2\sqrt B+4$. Such a choice of polynomial size in $B$ is allowed. Put $Q=t^2+1$ and $h=Q-a$, an admissible positive separated representative. These data use $O(\log B)$ bits. The physical congruence is $(e-ax)(t)=0\bmod Q$. Each feasible physical word through $T$ has $e=ax$. Indeed $e-ax\in(t-i)R$ and
$$
 \|e-ax\|^2\le K(\|e\|^2+\|x\|^2)\le KT<Q .
$$
Every nonzero member of $(t-i)R$ has squared length at least $Q$. Conversely $(e,x)=(ax,x)$ is affordable exactly when $\|x\|^2\le B$. [Compiler constants and separation proof](../../../SINGLE_SPLIT_SYNDROME_REDUCTION.md)

The packed word is $e+hx=Qx$, and its cycle variable is $u=Qx/(t-i)=(t+i)x$. Thus its boundary carry $s=u_0$ satisfies $s=t x_0-x_1$. Keeping zero initially, the exact set of affordable integer seams is
$$
 \bigcup_{|k|\le\lfloor\sqrt B\rfloor}
  \left([tk-\lfloor\sqrt{B-k^2}\rfloor,\,
         tk+\lfloor\sqrt{B-k^2}\rfloor]\cap\mathbb Z\right).
$$
There are $2\lfloor\sqrt B\rfloor+1$ components, separated by nonempty gaps. Removing the zero word only deletes $s=0$. Each positive center $tk$ still has a genuine nonzero solution. For any boundary query, take $k$ to be the nearest integer to $s/t$ and set $j=tk-s$. If $0<k^2+j^2\le B$ the true conditioned minimum is $K(k^2+j^2)$, with source word $(k,j)$. Otherwise there is no nonzero completion through $T$. The geometry proves uniqueness through the cutoff. This is a polynomial-bit-time answer to every boundary query for this family despite the number of components. At $B=2,17,101,1025,6562$ direct enumeration of all source pairs gave respectively 3, 9, 21, 65 and 163 integer components. The independent centered-residue formula below agreed at every interval center, both endpoints, both adjacent exterior integers, and one midpoint in each intervening gap.

The same obstruction applies to shared-residue elimination. Define
$$
 D(r)=\min_{v_0+t v_1\equiv r\bmod Q}(v_0^2+v_1^2).
$$
Conditioning the two tracks on the residue $r$ of $x$ gives $D(r)+D(-hr)$, with the separate zero-word branch at $r=0$. A low pair again has $e=ax$. In centered coordinates its residue is exactly $x_0+t x_1$, since $\sqrt{QB}<Q/2$. Its affordable residues consequently form the very same union of intervals. In this degree even the unrestricted single-residue price has a short formula,
$$
 D(r)=\frac{\operatorname{center}_Q(r)^2+\operatorname{center}_Q(tr)^2}{Q}.
$$
Indeed $(v_0+t v_1,t v_0-v_1)$ has residues $(r,tr)$ modulo $Q$, and any two independent lifts of these residues give integral $v_0,v_1$ by the inverse linear transformation. Centering minimizes their squared sum. In all degrees, the scalar gadget theorem is already affordable at each fixed residue when $Q=t^n+1$. In its equality-layer count, $(t+1)\sqrt{\sum_{j<n}t^{2j}}/Q\le\sqrt3$, so the six-carry method takes $O(n(1+\sqrt n))$ arithmetic operations. Separately pricing the two tracks still leaves the shared-residue minimization. [Scalar theorem and per-layer bound](../../../manuscript/src/power-gadget/scalar.tex) · [Joint digit-pair decoder with an acquired short slope relation](../../../manuscript/src/dyadic-decoding/digit-pair-decoder.tex)

## Consequence for an ordinary real parameter

Suppose a finite DAG with degree-$d$ polynomial edge weights in the raw real variable $s$ prices the conditioned distance at integers, or merely decides whether that distance is at most $T$ there via its shortest distance. For any one path the sublevel set of its cost has at most $d+1$ real interval components. One interval cannot serve two surviving centers across a rejected integer, since the presence of that path would accept the intervening integer. A shortest-path cover of size $P$ therefore needs $(d+1)P\ge\lfloor\sqrt B\rfloor$ already on positive centers. This handles ties and assumes no particular smooth extension of the physical response. It uses only the graph's own polynomial path weights and its answers at integer samples.

The 2026 upper bound now precludes an encoding of this entire raw profile with both vertex count and degree quasipolynomial in $\log B$. The same proof applies with real parameter $r$ for the full shared-residue profile. Binary feature maps, floors and a computation seeking only one global optimum have different hypotheses. The displayed family uses a deliberately large permitted cutoff. Its unrestricted minimum is $K$, and no exponential interval claim is made at that first energy. The example establishes an obstruction to constructing the ordinary one-parameter envelope, including on the compiler's input image. A new representation would have to acquire an arithmetic coordinate change or extract one minimizing consistent residue without first constructing that envelope.
