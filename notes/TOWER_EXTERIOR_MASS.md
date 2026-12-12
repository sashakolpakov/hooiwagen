# Preparing a physical tower state from a root count and its exterior defect

Let \(p\) be odd and \(\omega\) have order \(2n\), with \(n\) dyadic.
At a node \(v\) of the even/odd coefficient tree, write \(F_v(e,s)\) for
the number of physical words of energy \(e\) and original residue \(s\)
in that node. Use the original coefficient weights \(\omega^i\) at the
leaves. Thus \(F_v=F_l*F_r\), where \(*\) sums over both child energy
splits and child residues adding to the parent arguments. A whole word
determines exactly one decomposition. Supply a numerical cap \(B\), for
example \(na^2\) with the least positive \(a\) such that \((a+1)^n>p\).
The difference of two words in the same residue bucket gives this cap.

The input constructs upper count tables \(h_v\), which can be poor
approximations of individual child histograms. There are two preparation
certificates at a root grade \(e\). The first samples a uniform rank
under \(h=h_{\rm root}(e,0)\). Every genuine word has exactly one
successful rank. The second computes an exterior-weighted deficit \(D\).
If \(h-D>0\), it prepares a pure state supported entirely on genuine
words at this grade, even when \(h-D\) is small relative to \(h\).

## A finite table constructed from input windows

Partition each node's residue circle into \(K\) or fewer cells. A grade
may use its own partition. Use a singleton for the queried root residue.
An exact leaf of grade \(e\) requires at most two singleton digit
residues plus cells for their complement. The leaf counts include all
allowed digits, including both signs where applicable.

For each parent cell \(C\) and child cells \(A,B'\), let
\[
 m_z=|\{(x,y)\in A\times B':x+y=z\}|,\qquad
 V=|\{(x,y)\in A\times B':x+y\in C\}|.
\]
Precompute nonnegative integers \(u_C,u_A,u_{B'}\) bounding, respectively,
the maximum fiber sizes of this relation over a fixed \(z\in C\), a fixed
\(x\in A\) and a fixed \(y\in B'\). These constants depend on the cells
alone. For every grade and node put
\[
 h_v(e,C)=
   \sum_{a+b=e}\sum_{A,B'}u_C\,h_l(a,A)h_r(b,B').
 \tag{1}
\]
At leaves take the exact table. Write \(h_v(e,z)=h_v(e,C)\) for \(z\in C\).
Then \(h_v(e,z)\ge (h_l*h_r)(e,z)\ge F_v(e,z)\). Every leaf digit
restriction uses **the same partitions and coefficients** in (1).
Consequently \(h_v\) is multilinear in the digit indicator vectors of
its leaves. No interpolation of an unobserved true child count is used.

Here are explicit prices. For cyclic intervals in a common affine order,
the three maxima are found by convolving two interval indicators.
On ordinary integer representatives their convolution is piecewise
linear, with breaks at sums of endpoints and their successors. Reduction
modulo \(p\) adds at most two translates. Maximize on the relevant interval
by testing the resulting endpoints, and integrate by sums of arithmetic
progressions to compute \(V\). Translation or reflection handles each
choice of fixed variable. If the three cells have different affine orders,
\(V\) is a fixed-dimensional integer polytope count: write \(x,y,z\)
canonically, add the sum congruence and one wrap variable per modular
interval. A valid computable choice then is \(u_C=\min(|A|,|B'|,V)\),
and analogously for the other orientations. Tighter certified maxima can
be inserted. A cap on one child residue or a binary interval of residues
adds a fixed number of inequalities and wraps. Cells that are unions of
intervals can be split first, charging the number of written pieces.
[Fixed-dimensional progression joins](PAIRED_STRIDE_STATE.md)

The inside pass costs \(O(n(B+1)^2K^3)\) triple operations. If intervals
have polynomial or quasipolynomial descriptions at the stated dimension,
each operation has the corresponding bit cost. Counts have polynomial
bit length in \(n,\log(p+2),\log(B+2),\log(K+2)\): each local factor is
at most \(p^2\) in the choices above, and there are \(O(n)\) factors per
tree term and \(((B+1)K)^{O(n)}\) choices of cell and grade labels.

### Choosing windows separately at each occupied parent cell

Give every node up to \(M\) input-derived candidate partitions. Their
construction and cell prices are part of the input cost. Compute (1)
for every candidate output partition at the node. For each output
\((e,C)\) and each grade split, take the smallest of the \(M^2\) possible
upper sums over pairs of child partitions, with deterministic
tie-breaking. Store the choices. By induction the resulting root upper
count is at most the one obtained from **any fixed assignment of the
candidate partitions to nodes**: every coefficient in (1) is nonnegative,
and the corresponding pair from the fixed assignment was tested. The
input may in fact choose different child gauges in different parent
cells or splits. Computing all these choices costs
\(O(n(B+1)^2M^3K^3)\) triple operations.

At a specified parent target use exactly its stored choices to compute
the actual split blocks and the deficit of its upper count. Each child
chart is still a representation of the same original subtree. Thus every
genuine word still has one rank in the selected parent chart. In the
exterior pass below, index tables by both node and chart. Route each
summand only to the child charts named by its stored pointers, adding
all contributions at a shared node and chart. A full decomposition
visits each physical node once. Upon restricting digits to a prefix,
keep every pointer fixed from the original input. This preserves the
multilinearity used for the signed lower certificate. Selection optimizes
the upper rank count; it need not optimize its exterior deficit, which
is evaluated after selection.

## One normalized root rank

At a node with concrete target \((e,s)\), reserve
\(\delta_v(e,s)=h_v(e,s)-(h_l*h_r)(e,s)\) slots for failure. Give every
split \((a,x),(e-a,s-x)\) a consecutive block of
\(h_l(a,x)h_r(e-a,s-x)\) slots. Locate the block containing an input rank
by the prefix versions of the interval sums above, then divide its offset
by the right count to obtain the two child ranks. A zero-size block is
skipped. Recurse on the original targets. The pointwise deficit is
nonnegative, and all genuine leaves have their full digit counts.

An induction gives a bijection between successful root ranks and true
physical words. Every genuine word determines both child ranks and
the parent block, which also supplies a reversible ranking operation.
Preparing a uniform rank below \(h\), decoding and heralding success
therefore costs the true squared-amplitude factor \(F_{\rm root}(e,0)/h\).
On this branch the original digits erase the rank, target and split
registers; the result is the uniform **pure** state on this grade. Failure
registers can be retained on the other branch so that the map is reversible.
Two independently postselected child distributions would generally give
a different normalization. A rank trial and its inverse cost only
polynomially many fixed-dimensional cell sums per node, including
\(O(\log(p+2))\) for a residue bisection.

## An input lower bound that charges the exterior of each defect

Fix a root grade and \(s=0\). Put \(o_{\rm root}=1\) at that single
argument and zero at other grades and residues. Propagate nonnegative
upper exterior tables downward. For every triple in (1), with parent
exterior value \(o_v(e,C)\), add
\[
    o_v(e,C)\,h_r(b,B')u_A \quad\hbox{to }o_l(a,A),\qquad
    o_v(e,C)\,h_l(a,A)u_{B'} \quad\hbox{to }o_r(b,B').
\]
These bound the pointwise adjoints of the exact bilinear convolution
with sibling counts \(h\). They depend only on *exterior* leaf inputs.
The input computes
\[
 D=\sum_{v\ \mathrm{internal}}\ \sum_{e,a+b=e,C,A,B'}
      o_v(e,C) h_l(a,A)h_r(b,B')\bigl(|C|u_C-V\bigr).        \tag{2}
\]
This is precisely \(\sum_{v,e,s}o_v(e,s)\delta_v(e,s)\). It includes
defects on all grades and costs another finite inside/outside contraction
per root grade. A zero exterior weight removes the entire corresponding
defect, regardless of its size.

For the proof let \(P_v(t)=F_v\) at leaves and
\(P_v(t)=t\delta_v+P_l(t)*P_r(t)\) otherwise. Its coefficients are
nonnegative integers, \(P_v(1)=h_v\) and \(P_v(0)=F_v\).
At the requested root argument this gives
\[
        0\le h-F_{\rm root}(e,0)\le P'_{\rm root}(1)\le D.
\]
The first upper bound counts a record with \(j\ge1\) defects \(j\) times
in the derivative. Differentiating each node gives a sum of inside
defects paired with their exact exterior adjoints. The top-down tables
bound these adjoints, proving the second upper bound. Thus global slack,
different descendant exterior weights and multiple-counted defects are
all accounted for by an input calculation.

## A pure state from a positive signed lower bound

For a physical digit prefix \(P\), recompute (1) and (2) with its fixed
leaf restrictions, and set \(L(P)=h(P)-D(P)\). Then
\(L(P)\le F_{\rm root}(e,0;P)\). Both terms in \(L\) are multilinear
in the leaf indicators: in each summand of (2) the two inside factors
and the exterior factor involve disjoint leaves. Hence
\[
                    L(P)=\sum_x L(Px)
\]
**exactly**, including cases with negative child values. Computing fresh
cellwise extrema from restricted word counts would generally lose this
identity. The precomputed maxima here concern the fixed cell relations.

If \(L(\varnothing)>0\), at each positive prefix use the next-digit
probabilities proportional to \(\max(0,L(Px))\). At least one successor
is positive. At a full positive digit string the original count is one,
so every surviving string is physical and has the required energy and
prime residue. Controlled rotations implement the resulting pure state
in the physical digit register alone; the distribution can differ from
the uniform physical shell. Alternatively follow the first positive
successor deterministically. This costs \(O(n(1+\sqrt B))\) prefix
prices per path, including candidate digit tests, by direct scanning.
In the coherent construction the prefix is a quantum input to the fixed
arithmetic circuit. Gate synthesis to total trace error \(\epsilon\)
uses polynomial precision in the count bit lengths and \(\log(1/\epsilon)\).

## The unknown ground grade

For \(e>0\), each signed rotation orbit has exactly \(2n\) elements.
Consequently the true root count is a nonnegative multiple of \(2n\)
between \(L_e=h_e-D_e\) and \(h_e\). In particular \(h_e<2n\) excludes
that grade. A grade with \(L_e>0\) and all previous upper counts below
\(2n\) certifies the minimum and yields the positive-prefix state above.
More generally, define the candidate grades by \(h_e\ge 2n\) and omit
those above the earliest grade with positive \(L_e\). The known feasible
cap ensures that the true minimum belongs to this list. Set
\[
    m_e=2n\max(1,\lceil L_e/(2n)\rceil),\qquad
    Z=\sum_{\text{candidate }e} h_e/m_e.
\]
Choose a grade with probability \((h_e/m_e)/Z\) and run its uniform-rank
trial. At the true ground grade \(e=\mu\), the true count is at least
\(m_\mu\). Thus the unconditioned probability of a verified ground word
is at least \(1/Z\), before selecting a winning grade, label, rank or
child direction. The grade can be recomputed from a successful word.
This certificate uses the signed-rotation count only for domains closed
under the entire action with one representation per physical word.
For general nonempty grades replace the orbit unit by one.

## Exact original-lattice check

On \(n=4,p=17,\omega=2\) the coefficient-box pigeonhole cap is \(16\).
Use singleton leaf and root cells. At each other node group consecutive
residues in pairs on \(0\le r<\lfloor\sqrt p\rfloor\), leaving the rest
as singletons. This choice uses only the input. The replay enumerates
the tiny prime circle to check every cell tensor and independently
enumerates the physical ball. The fixed-dimensional algorithms above are
the large-modulus pricing statement.

| Energy | Physical count | Root upper \(h\) | Exact first derivative | Exterior bound \(D\) | Product of local floors |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 2 | 2 | 3 | 0 |
| 2 | 0 | 0 | 0 | 0 | 1 |
| 3 | 0 | 2 | 2 | 2 | 0 |
| 4 | 0 | 2 | 2 | 3 | 0 |
| 5 | 8 | 11 | 4 | 9 | 0 |

The local benchmark takes, at each node, the least immediate survival
fraction over positive upper states reached by its exact exterior, then
multiplies these floors. The empty case at grade two has the vacuous
product one. At grade five a reached state fails completely. The product
therefore gives zero, whereas the exterior certificate gives
\(F_5\ge 11-9=2\). Orbit divisibility proves \(F_5=8\), and excludes
all earlier positive energies. The sampling domain has exactly eleven
ranks, of which eight decode bijectively to the eight physical minima.
The signed-prefix construction computes 30 distinct prefix prices and
returns four of these minima with probability \(1/4\) each.

The same partition rule at \(n=8,p=17,\omega=3\) gives \(h=161,D=464\)
at the actual minimum of energy three. All 32 genuine words occur once
in the upper rank domain, but the exterior lower certificate there is
inconclusive. A uniform bound on \(Z\), or a positive lower certificate
at the minimum on every input, remains open. [Executable replay](../code/experiments/tower_exterior_mass.py)
