# Pricing an entire carry parity class

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\). In the canonical coefficient graph \(\Gamma_h(2M)=\{(x,y):y=hx\bmod 2MR\}\) take \(h=1+2K\), \(M\) dyadic. Its integer carry is \(z=(y-x)/2\). Consider the decision query
\[
 \exists (x,y)\ne0\text{ in }\Gamma_h(2M):\quad z=b\bmod 2R,\qquad
                         \|x\|^2+\|y\|^2\le T.
\]
**The query is NP-complete even with \(T\) at most the exact minimum of the zero-carry branch.** The ring degree, graph, radius, and restriction ideal \(2R\) can all be fixed per source variable count; only the coefficient parity \(b\) changes. The graph also has explicit homogeneous words much shorter than \(T\). Thus the proposition concerns an oracle pricing arbitrary subsets up to the diagonal incumbent; it does not establish hardness of a query capped at the actual global minimum.

## The integer isometry up to scale

Use the [fixed-modulus coupled CVP construction](../lee-local-density/FIXED_MODULUS_COUPLED_CVP.md). Its signed NAE formula has \(m\) clauses of three distinct literals. Place its variables at the exponents \(a_j=j+(2s+1)j^2\), with \(s\) the number of variable sites. Put one tap of \(H\), equal to the literal sign, at \(c_i-a_j\) for each incidence. The \(c_i\) are separated by more than twice \(a_s\); take \(n>c_m+a_s\). At every noncentral site \(c_i+a_l-a_j\), \(l\ne j\), the product \(HU\) receives just one contribution for input \(U\) supported on the variable sites. This is because the nonzero directed differences of the \(a_j\) are distinct and the clause intervals disjoint. Take \(m\) even, duplicating a clause if necessary. Then \(1+H\) is a unit modulo every dyadic integer since its coefficient sum is odd.

In \(\Gamma_H(M)\) on coordinates \(U,V\), use \((x,y)=(V+U,V-U)\). The determinant has magnitude 2 and the squared norm doubles. Its image in \(R^2\) is exactly \(\Gamma_h(2M)\), where
\[
 h=1-2(1+H)^{-1}\pmod {2MR}.
\]
The images of \((1,H)\) and \((0,M)\) satisfy this congruence, and the two lattices have equal index \((2M)^n\). In particular \(z=-U\), and \(K=-(1+H)^{-1}\bmod MR\) is a unit. The zero-carry minimum is exactly \(2M^2\): here \(U=0\), \(V\in MR\), and the nonzero shortest choices of \(V\) are \(M\) times a signed monomial.

Specify that \(z\) is odd on a set of \(s_0\) active variables and even elsewhere. This fixes the coefficient parity of \(U\). The relation \(V=HU\bmod MR\) fixes the parity of \(V\) as well. In a clause with \(r_i\) active incidences there are \(3s_0-r_i\) odd private output sites and one odd center exactly when \(r_i\) is odd. Use instances with \(r_i\in\{2,3\}\) throughout, giving \(3s_0-2\) odd output coordinates per clause. The canonical lower bound from parity is
\[
          T=2W,\qquad W=s_0+m(3s_0-2).
\]
Equality forces each even coefficient of \(U,V\) to be zero and each odd coefficient to be a sign. Take \(M\ge8\). At a three-active center the integer sum has magnitude 1 or 3, and the graph permits a signed value at the floor exactly in the NAE case. At a two-active center the value must be zero, requiring the literal signs to be opposite. Every private output is the unique designated spin, with no restriction on the other chosen spins. Outside the layout all floor coefficients vanish. In particular every actual normalized witness satisfies \(V=HU\) over the integers.

## Putting the input only in the carry parity

Use the universal NAE formula from the cited construction, with an enable \(e_C\) for every possible signed source clause and a common Boolean reference \(F\). Relative to \(F\) as false, its existential auxiliary bits enforce \(e_C\Rightarrow{\rm NAE}(C)\). Simultaneous complementation of every bit preserves every NAE clause, so the reference need not be physically pinned to an absolute sign.

Append two clauses \((e_C,F,g_+)\) and \((e_C,-F,g_-)\) per enable, with private guard variables. Activate precisely one of the two guards via the input parity. If \(g_-\) is inactive, its center requires \(e_C=F\); if \(g_+\) is inactive, its center requires \(e_C=-F\). In each case a sign of the active guard satisfies the other clause. This pins the source clause to absent or present using only the parity pattern of \(U\). All other variables are active. The total number of active sites is independent of the mask. Every center has two or three active incidences, so \(T\) too is independent of the source formula of that size. The multiplier and ring degree use the entire universal list, independently of all enables.

Choose the least dyadic \(M\ge\max(8,\sqrt W)\). Then \(T\le2M^2\) as required, and the numerical modulus and written inputs are polynomially bounded. Membership in NP follows by checking the integral word, both congruences and the squared cutoff. Alternatively one may fix \(M=8\): that still gives NP-completeness for unrestricted supplied radii at modulus 16, but the hard radius eventually exceeds the fixed diagonal incumbent.

## What survives homogeneous filters

Without any carry restriction the graph contains \(\Phi(1)\), with \(\Phi(u)=(u+Hu,Hu-u)\). Its cost is \(2(1+3m)\) for every modulus, since the \(3m\) taps are distinct and signed. The ratio of the query radius to this cost is \([s_0+m(3s_0-2)]/(1+3m)\); it grows with \(s_0\). At a fixed modulus every polynomially testable restriction queried through a fixed multiple of the genuine first minimum can be decided by ordinary bounded coefficient enumeration, because the minimum is at most the modulus squared.

More generally, suppose one tries to select the parity-qualified branch by adding finitely many homogeneous \(R\)-linear constraints to finite 2-primary modules, allowing prescribed affine offsets after fixing a tag. The constraints may observe both original tracks. Their common pullback along the integral map \(\Phi:R\to R^2\) has kernel \(J=\pi^eR\), where \(\pi=1-X\). Fixing the tag imposes on the intended representatives a single coset of \(J\), or an empty condition if inconsistent. This remains true for extra auxiliary tracks whose normalized values are known affine \(R\)-linear functions of \(U\), by including their linear parts in the pullback. The following cost comparisons are for the displayed two-track coefficient metric, with positive orthogonal tag costs. If auxiliary tracks are present, their metric contributions must be priced separately.

* If \(e<2n\), \(J\) contains \(4R\). Thus the zero-tag branch retains \(4\Phi(\pm X^j)\) for every \(0\le j<n\). These \(2n\) distinct words cost \(32(1+3m)\), strictly below \(2W\) when \(s_0\ge17\). For \(e\le n\), multiplier 2 already suffices.
* If \(e\ge2n\), the prescribed coset fixes \(U\bmod4R\), which distinguishes all coordinate values \(0,+1,-1\). Thus it permits at most one normalized payload word. From an explicit congruence representative the word can be read coordinatewise and tested, including the clause conditions.

There is a corresponding restriction on odd factors of the pullback. For two distinct normalized inputs \(U,U'\) at the same prescribed offset, \((U-U')/2\) has coefficients \(0,\pm1\) and exponents among the \(a_j\). At any odd prime \(P\) dividing \(J\), reduce this difference modulo \(P\) and shift its lowest changed exponent to zero. One obtains a nonzero polynomial over \(\mathbb F_p\) of degree at most \(a_s-a_1\) annihilating the primitive \(2n\)-th root. The residue degree of \(P\) is therefore at most \(a_s-a_1\), so its underlying rational prime splits into at least \(n/(a_s-a_1)>2m\) places on the displayed layout. This observation uses the fact that all actual normalized representatives lie on \(\Phi(R)\); it is not a criterion for arbitrary higher-rank couplings or arbitrary jointly priced carry oracles. [Related multitrack minor argument](../lee-local-density/MULTITRACK_SIDON_FIBERS.md)
