# Learning parity masks from paired foreign records

Consider a finite physical chart. Each record has a literal bit encoding
\(u(x)\in\mathbb F_2^b\), an integer key \(d(x)\in[-H,H]\), and a scalar
weight. Native records have \(d(x)\equiv0\pmod p\). Keep the complete list
\(J=\{pj:|pj|\le H\}\) of possible native raw keys. It suffices to keep a smaller
list of multiples of the prime known to contain every attained native key. Write \(v=|J|\). The computational bounds
include the physical transfer, \(v\), and \(\log(2+H)\).

A parity mask can be read through the original weighted transfer on the
two sides \(a\cdot u(x)=0,1\) if all foreign coefficients cancel on both
sides. One binary linear system learns these masks together. It applies even if
their proportion among uniform masks is exponentially small.

## Support transfer in characteristic two

Suppose the active records can be priced **once each**, with a binary
digit-bit mark and a raw evaluation in characteristic two. For instance,
the chart may have a nonzero sign on every eligible physical record.
If the original weights can vanish, the cost of recognizing their active
support in this second characteristic must be included.

Assume every occupied foreign raw bin has exactly two active records
with opposite nonzero weights in the original field. Denote their
encodings by \(u_y,w_y\). Their individual values, weights and matching
are unknown. A mask preserves cancellation precisely when
\(a\cdot(u_y+w_y)=0\) for all such \(y\). In particular the exact group is

\[
 H_{\rm mask}=\operatorname{span}_{\mathbb F_2}
          \{u_y+w_y:y\notin J\}^{\perp}.
\]

Use the \(b\) support polynomials
\(F_i(Y)=\sum_{x\;\mathrm{active}}u_i(x)Y^{d(x)}\) over
\(\mathbb F_2\). Choose a uniform nonzero point in
\(\mathbb F_{2^m}\). Over \(\mathbb F_2\) solve

\[
  \sum_i a_iF_i(\xi)+\sum_{j\in J} c_j\xi^j=0,
\]

then project to the \(a\)-coordinates. The polynomial coefficient at each
foreign key is \(a\cdot(u_y+w_y)\). The template coefficients allow
arbitrary values at **all** native carries. Every true mask appears in
the projected kernel for every sample. Multiplying each discrepancy by \(Y^H\) gives degree at most \(2H\). The probability of even one spurious coefficient pair
\((a,c)\) is bounded by \(2^{b+v}(2H)/(2^m-1)\), where spurious means
a nonzero polynomial vanishes at the sample.
Thus \(m=O(b+v+\log(2+H)+\log(1/\epsilon))\) suffices for the entire
group at confidence \(1-\epsilon\). This is the native-template
evaluation used in the [reciprocal feature calculation](RECIPROCAL_FEATURE_SELECTION.md)
applied to the active support. The pair hypothesis is what makes its
binary kernel exactly the preservation group for the original weights
in a possibly different characteristic.

On a chart with one active native word \(f\) the augmentation
\(A=\sum_{x\;\mathrm{active}}u(x)\bmod2\) gives
\(a\cdot u(f)=a\cdot A\) for every learned mask. More generally, if the
priced native component has a singleton at a specified or scanned carry,
use the original weighted transfer on one parity side. Its foreign
coefficients vanish. The native carry polynomial can be interpolated
within its priced range, and a nonzero unmarked weight of the singleton
determines its parity. Several charts or residuals can concern the same
unknown word. If the union of the acquired equations has rank \(r\),
examine at most \(2^{b-r}\) completions and verify physical constraints.
Different candidate chart scores and carries are charged. This combines
low-density mask groups without paying their separate reciprocal densities.

The generic method supplies candidate directions without a proof that
foreign bins come in pairs. In that setting each candidate used for a
weighted readout needs its own cancellation certificate. For example, for
a priced Laurent transfer over \(k=\mathbb F_p\), test the marked
transfer against the span of the same native monomials at a fresh random
point of \(\mathbb F_{p^m}\), solving for template coefficients **over
the base field**. The false-acceptance bound for one test is
\(p^v(2H)/(p^m-1)\). A union bound covers all tested masks and sides.
Clearing written common denominators requires corresponding degree and
template bounds. An unrelated characteristic-two fit alone does not prove
an odd-characteristic cancellation or the pair hypothesis. After separate
verification, use the original weighted carry readout. The binary
augmentation identity above additionally uses the even cardinality of
each foreign pair.

## Distinguishing several pairs in a bin

Suppose each foreign bin is partitioned into at most \(L\) opposite
pairs. There is a priced binary tag of \(k\) bits that agrees within
each pair and differs between different pairs of that bin. For every
squarefree tag monomial of degree at most
\(d=\lfloor\log_2 L\rfloor\), repeat the support calculation with this
additional mark, and intersect the acquired mask spaces.

On any set of at most \(L\) distinct binary tag values these monomials
span all functions on the set. Indeed the coordinate ring of that set
has a divisor-closed basis of standard monomials, all squarefree because
the Boolean equations vanish. A monomial of degree \(j\) has \(2^j\)
divisors, all in that basis. Thus each pair tag can be isolated on that
particular bin by a linear combination of the tested monomials. The
resulting masks annihilate every individual pair difference. Their space
may be smaller than the set of masks preserving the total weighted
cancellation accidentally. It is exactly the space preserving the given
pairing. The learner does not need the local isolating combinations or
the pairs. Charge the transfers for
\(N=\sum_{i=0}^{\min(k,d)}\binom{k}{i}\) marks and their bit products.
The binary-field bound takes an additional \(\log_2 N\) bits for a union
bound. The availability of tags with sufficient local separation is an
extra hypothesis.

## Integer weights when an unweighted support transfer is unavailable

There is another implementation for one opposite pair per foreign raw
bin if the actual signed integer transfer, including one parity
restriction, is priceable over rings modulo powers of two. Allow inactive
zero weights, and suppose \(0<|A_y|<2^K\) for a nonzero member of any
foreign pair with weights \(A_y,-A_y\). The parameter \(K\) is a bit
height. This version does not request an indicator for nonzero weights.

Induct on \(j=0,\ldots,K-1\). The current binary mask space annihilates
all pair differences with \(v_2(A_y)<j\), initially an empty condition.
For a current mask \(a\) price the signed sum restricted to
\(a\cdot u(x)=1\). Every foreign coefficient is divisible by \(2^j\).
After division and reduction modulo two, a pair of valuation exactly
\(j\) contributes the bit \(a\cdot(u_y+w_y)\). Higher valuations give
zero. Thus the innovation map on this current space is **linear**,
even though computing a parity restriction on integer records is not a
linear combination of single-bit restrictions over the integers.

For clarity, projection off native keys must precede division. Lift a
random nonzero evaluation point from \(\mathbb F_{2^m}\) to
\((\mathbb Z/2^K)[Z]/\widetilde f(Z)\) for a monic lift of an
irreducible binary degree-\(m\) polynomial. Negative powers exist at
this unit. Except with probability \(2^v(2H)/(2^m-1)\) the native
columns are binary-linearly independent at the residue point, by the
same polynomial root bound. A unit minor then makes their lifts a
direct summand over \(\mathbb Z/2^K\). Find a linear projection killing
exactly this summand by row operations on the unit minor and use its
reductions at all levels. For each basis mask of the current true space,
apply the projection to the evaluation modulo \(2^{j+1}\). The projected
value is divisible by \(2^j\). Divide its coordinates and take their
binary reductions. Intersect the current mask space with the kernel of
these innovation columns. This equals the space annihilating every pair
of valuation at most \(j\) unless some nonzero innovation polynomial
plus a binary native template vanishes at the residue point. For the
predetermined true spaces, a simultaneous error bound over all levels is
\((K+1)2^{b+v}(2H)/(2^m-1)\). On its complement induction follows those
true spaces even with computed bases. There are at most \(bK\) signed
parity-restricted evaluations and polynomial ring/linear algebra work
in \(b,v,m,K\). This uses an actual integral model of opposite weights. Cancellation given only modulo an odd prime need not lift in this way.

## Native two-score replay

Use \(n=16,p=65537,\omega=2\) and literal integer coefficients \(2^i\).
Take signed energy five words with two nonzero coordinates, positive
first. For a term \(+2\) at slot \(i-1\) and \(-1\) at slot \(j\),
or \(+1\) at slot \(i\) and \(-2\) at slot \(j-1\), use
\(1\le i\le j<n\) and exclude \(j=i+1\). Sign the former route
positively and the latter negatively. These restrictions and the two
scores \(i+j\), \(2i+j\) are constructed from the physical digits.
Their explicit finite cost in the replay is \(O(n^2)\) records.
They are constructed charts, with no claim of covering arbitrary input
minima. The source itself also permits direct search at that cost.

The common raw evaluation is \(2^i-2^j\). Distinct pairs \(i<j\)
have distinct keys by their 2-adic valuation and magnitude, all
nonzero with magnitude less than \(p\). Each such key has its two
opposite records. At \(i=j\) just the first route is physical with
the specified first sign, giving a native word \(2e_{i-1}-e_i\).
In each chart a fixed score has at most one diagonal. The learner gets
no winning score, mask group or table of matched records.

Use four literal bits per slot for digits \(-2,-1,1,2\). The foreign
difference for the \((i,j)\) pair has the form \(a_i+b_j\), with \(a_i\)
using the two positive digit types and \(b_j\) the two negative types.
These \(a_i,b_j\) are independent, as each has a private indicator
coordinate. For fixed scores \(2i_0,3i_0\) the two sets of foreign edges
on the bipartite vertex sets \(i,j\) each form a matching. Their union
is acyclic. Following two alternating edges sends the left index
\(i\) to \((i+i_0)/2\), or iterates its inverse. A nontrivial periodic
orbit cannot exist. The shared diagonal \(i=i_0\) is not foreign.
In a forest the edge incidence vectors are independent over
\(\mathbb F_2\), as seen by removing leaves. Consequently the spans of
the two foreign difference sets meet trivially and the two learned mask
groups together span all literal bits. This explains the successful
combination independent of the sampled binary field element.

The replay prices 197 records in two score families, with 66 support
fingerprints. It scans all 1,053 pairs of attained scores and recovers
15 different native minima. At scores 16 and 24 the individual mask
groups have codimensions seven and three, with joint rank 64.
Every signed word of positive energy at most four either has one
digit \(\pm2\), or uses at most four distinct signed powers of two.
Its integer evaluation is nonzero and has magnitude less than \(p\).
Thus the recovered squared norm five is the unrestricted minimum of
this input. A separate direct bin audit checks the pair promise and the
exact learned group at every score. [Executable replay](../code/experiments/paired_foreign_masks.py)
