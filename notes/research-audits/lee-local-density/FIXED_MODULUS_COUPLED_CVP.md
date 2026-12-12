# A coupled dyadic graph with hard affine decoding at a fixed modulus

Let \(R_n=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\) and give \(R_n^2\) ordinary squared coefficient norm. For an integer \(q\ge2\) and a supplied \(H\in R_n\), put
\[
 \Gamma_H(q)=\{(u,v):v=Hu\bmod qR_n\}.
\]
This is a free module with basis \((1,H),(0,q)\). The independent-rounding floor of a target is its squared distance to the whole coefficient lattice \(\mathbb Z^{2n}\).

**Theorem.** For \(q=4\), deciding whether \(\Gamma_H(4)\) attains a half-integral target's independent-rounding floor is NP-complete. A uniformly constructible family can fix \(n,H\) and the radius for every source variable count: only the target changes. For \(q=2\), equality to the independent-rounding floor of an arbitrary rational target has a deterministic polynomial-time test, but ordinary exact CVP decision with a supplied rational radius is NP-complete. In the latter reduction \(n,H\) again depend only on variable count. Numerical input coefficients and denominators in these reductions are polynomially bounded. For either fixed modulus, ordinary homogeneous exact SVP on *every* \(\Gamma_H(q)\) is polynomial-time: the squared minimum is at most \(q^2\), and one can enumerate all coefficient words through that fixed budget.

The source problems used here are NAE-3SAT on triples of distinct variables and simple unweighted Max Cut. The lattice is permitted to vary uniformly with source size. No preprocessing or advice assumption is made. Earlier results give dyadic principal-ideal CVP hardness and two-string target-only hardness for integer evaluation modulo a growing modulus. The present check is an entire polynomial congruence at a fixed numerical modulus. The unary block-option feasibility algorithm does not allow these two tracks to constrain each other. [NAE-3SAT on distinct triples](https://arxiv.org/abs/2412.03395) · [Garey, Johnson and Stockmeyer on Max Cut](https://doi.org/10.1016/0304-3975%2876%2990059-1) · [Dyadic principal-ideal CVP](../../manuscript/src/dyadic-decoding/three-shifts.tex) · [Two-string CVP](../../manuscript/src/power-gadget/two-strings.tex) · [Unary option fibers](DYADIC_BLOCK_OPTION_FIBERS.md)

## Clause sums from a convolution

For \(s\) variables put \(a_j=j+(2s+1)j^2\), \(1\le j\le s\), and \(A=a_s\). The nonzero ordered differences \(a_l-a_j\) are distinct. Their sign orders the pair, reduction modulo \(2s+1\) fixes \(l-j\), and their quotient by \(l-j\) fixes \(l+j\). For \(m\) clauses or edges take \(c_i=(2A+1)i,\ 1\le i\le m\), and choose dyadic \(n>c_m+A\). All source and output exponents stay within \([0,n)\) under the products below. The clause intervals \([c_i-A,c_i+A]\) are disjoint. In particular \(n=O(ms^3)\).

For a signed NAE formula, let \(\eta_{ij}\in\{1,-1\}\) be the literal sign when \(j\) occurs in clause \(i\). Set
\[
 H=\sum_{i,j\in i}\eta_{ij}X^{c_i-a_j},\qquad U=\sum_{j=1}^s \sigma_j X^{a_j},\quad \sigma_j\in\{\pm1\}.
 \]
At the clause center \(c_i\), \(HU\) has coefficient \(\sum_{j\in i}\eta_{ij}\sigma_j\). At each of the \(3(s-1)\) other occupied indices \(c_i+a_l-a_j\) it contains exactly one signed spin. Write \(P\) for this fixed output support, including centers: \(|P|=m(3s-2)\). Every such coefficient is odd, including at the centers. Its magnitude is one at a center precisely when that clause is NAE-satisfied. This construction couples payload and output choices at one fixed dyadic modulus; it allows many normalized representatives without any odd-prime factor. The homogeneous separation required for SVP is a different condition.

Take \(U_0=\sum X^{a_j}\) and \(V_0=HU_0\) in ordinary integer coefficients. In \(\Gamma_H(4)\) prescribe the target \((-U_0/2,-V_0/2)\). Then \(U=U_0+2u\), \(V=V_0+2v\) satisfy \(V=HU\bmod 8R_n\). Four times the squared distance to the target is \(\|U\|^2+\|V\|^2\). Its minimum possible value on the whole ambient lattice is
\[
                             W=s+m(3s-2).
\]
Attainment forces one sign at every prescribed site and zero elsewhere in both tracks. Off center, \(V\) must equal the unique signed spin from the convolution. At a center, \(\pm3\) is different mod 8 from either of \(\pm1\), so a signed \(V\) is possible precisely for a satisfied clause. Each satisfying spin assignment yields exactly one attaining graph word. Every output coordinate has been checked, including those outside \(P\).

With one lattice per source variable count, first construct a universal signed NAE formula. For each of the \(8\binom{s}{3}\) signed clauses, use an activation bit \(e\). The implication from activation to NAE on \(a,b,c\) is the conjunction of the two four-literal disjunctions \((\neg e,a,b,c)\) and \((\neg e,\neg a,\neg b,\neg c)\). Split a four-literal disjunction into two ordinary three-literal clauses using one fresh auxiliary bit with opposite signs. Replace each ordinary disjunction \((x,y,z)\) by \(\operatorname{NAE}(x,y,t)\) and \(\operatorname{NAE}(\neg t,z,F)\) with fresh \(t\) and a shared pinned-false \(F\). If \(x=y=0\) the first clause forces \(t=1\) and the second requires \(z=1\); if either \(x\) or \(y\) is true, one of the two values of \(t\) works. The construction uses distinct sites in every triple and polynomially many variables and clauses. Given the input, pin the activation bits according to the presence of clauses, and pin \(F\). For a prescribed sign \(\sigma\) replace its input target \(-1/2\) by \((\sigma-1)/2\). Equality at the ambient rounding floor now requires that sign. The floor drops by exactly \(1/4\) per pin, independently of its value. Other targets and \(H\) are unchanged. The reduction is in NP since a list of nearest-integer choices certifies equality.

## Modulus two

At an arbitrary rational target each coordinate has one or two nearest integers. If there are two, their residues cover both elements of \(\mathbb F_2\). Thus equality at the rounding floor means a single binary affine system in the freely chosen parity bits, solvable by elimination for every multiplier.

For general CVP let the centers represent all \(m=\binom s2\) possible edges on \(s\) variables and let \(H\) contain the two positive taps at every center. The same difference argument gives a fixed set \(P\) of centers and separate spill coordinates. At the \(s\) variable sites set the input target to \(1/2\); set it to zero elsewhere. At the output sites in \(P\) give target \(1/2\), except that centers of edges actually present in the input graph receive \(1/2+\epsilon\), with \(\epsilon=1/[4(m+1)]\). All remaining output targets are zero.

Write \(L_0\) for the easily computed ambient rounding floor. For any assignment of bits on the variable sites and zeros elsewhere in the first track, use its convolution mod 2 to choose \(0\) or \(1\) in the second track. At an edge center the latter bit is the XOR of the endpoints. Each uncut edge adds exactly \(2\epsilon\) to \(L_0\), and all other coordinates attain their own minimum. Consequently feasible examples cost less than \(L_0+1\). In any minimizer all off-layout input and output coordinates must be zero, since a nonzero one alone adds at least one above its local floor. On a layout coordinate, replacing an integer by the closer representative of its parity cannot harm and preserves the graph equation. Its closest representative is 0 or 1 at the indicated targets. This proves
\[
 \operatorname{dist}(t,\Gamma_H(2))^2 =
 L_0 + 2\epsilon\bigl(|E|-\operatorname{MaxCut}(G)\bigr).
 \]
The threshold for a requested cut follows directly. This is a uniformly constructible target-only lattice family; the decision radius can depend on the requested cut. Certificates for general rational-radius CVP have polynomial bit length by the coordinate distance bounds.

## Parity under a Hadamard change and larger-modulus zero tags

The similarity \(S(u,v)=(u+v,u-v)\) doubles squared distances. Arrange an even number of NAE clauses by duplicating one if needed; the above universal formula already has an even number. Thus \(H(1)=0\bmod2\), so \(1+H\) is a unit modulo \(8R_n\): modulo two the ring is local with maximal ideal \((1+X)\), and units lift across the nilpotent ideal \((2)\). Define \(h=(1-H)/(1+H)\bmod8R_n\). Then
\[
                          S\Gamma_H(4)=\Gamma_h(8).
 \]
Indeed the image generators are \((1+H,1-H),(4,-4)\), which obey the new congruence because \(h=1\bmod2R_n\). The image has index \(8^n\), since \(S\) has ordinary determinant of magnitude \(2^n\), and the new graph has the same index. The inverse is \(S/2\). Doubling the cutoff and applying \(S\) to the target therefore gives an equivalent CVP problem in which the doubled target entries on the two tracks are congruent modulo two at every site. Here the input variable sites lie at most at \(A\), whereas the output support lies above \(A\). At each coefficient at most one of the old targets is half-integral. Its Hadamard image has either two half-integral coordinates or two integral coordinates there, so the new independent-rounding floor is *exactly twice* the old one for this family, including after the activation pins. Thus the hard rounding-floor decision persists with equal fractional parity in each pair and \(h=1\bmod2R_n\).

In the original unpinned construction replace 4 by any larger dyadic \(q\), using the very same \(H,U_0,V_0\). Desired floor words still satisfy \(V=HU\) **over the integers**, while a violated clause is rejected modulo \(2q\). But \((1,H)\) is an untagged homogeneous competitor for every \(q\), with squared cost \(1+3m\). Even with positive scalar prices \(\lambda,\nu\) for the two tracks, the ratio of the affine floor to this competitor is
\[
 \frac{\lambda s+\nu m(3s-2)}{4(\lambda+3m\nu)}
 \ \ge\ (s-2/3)/4 .
 \]
Thus for \(s\ge5\) the homogeneous switch is cheaper than the floor, independently of the modulus. In the usual orthogonal tag embedding with squared tag price \(a>0\), a root tag costs at least \(W/4+a\) in the unweighted residual tracks. The nonroot scalar tag \(2\) can have zero residual because \(2t=(-U_0,-V_0)\in\Gamma_H(q)\); it costs just \(4a\). More generally excluding every nonroot purely by its tag cost would require \(2a>W/4+a\). No choice of \(a>0\) removes the preceding zero-tag competitor. This argument prices homogeneous and tag words in the actual constructed modules; it does not settle general nonorthogonal metrics or adjusted coupling rows.

**Arbitrary residues at the prescribed taps.** Keep exactly the allowable tap positions \(c_i-a_j\) from this layout, and permit an arbitrary residue \(h_{ij}\bmod q'\) at each position, including zero, for any modulus \(q'\) divisible by four. There are no other taps. Allow an arbitrary affine syndrome \(B\) in \(V=H'U+B\bmod q'R_n\). Suppose the covered words still have inputs \(U=\sum_l\sigma_lX^{a_l}\) and signed-unit output coefficients at the designated private positions. Suppose at least two distinct input spins each take both signs somewhere in the covered family. For each tap \(c_i-a_j\), choose one of these changing spins \(l\ne j\). At the private site \(c_i-a_j+a_l\), the only contribution from \(H'U\) is \(h_{ij}\sigma_l\). Comparing two completions with opposite \(\sigma_l\) cancels their common offset. The output difference is in \(\{0,2,-2\}\), so \(2h_{ij}\) has a representative in that set. No agreement of any other spin between the completions is needed.

Choose those small even representatives as the coefficients of \(G=2H'\bmod q'R_n\), with zeros outside the allowed taps. Then \((2,G)\) belongs to the homogeneous graph even after imposing zero parity on both tracks. Its squared cost is at most \(4(1+3m)\), independently of the modulus and all tap heights. With positive scalar track prices it costs at most \(4(\lambda+3m\nu)\). Each normalized tagged word still pays \(\lambda s+\nu m(3s-2)\) in its signed residual tracks, strictly more for \(s\ge5\). This proof does not apply to a multiplier with extra taps: a newly populated lag can contribute at the previously isolated position. It also uses the private output alphabet \(\{\pm1\}\), and prices the ordinary or trackwise scalar residual metric.

## Finite checks

The companion script tests a Fano-plane NAE instance and its puncture, checks all 64 variable-edge masks on four vertices, and independently enumerates ordinary graph CVP over every residue input on small controls. It also checks a complete finite Hadamard image and inverse. [Exact finite replay](../../../code/research-audits/lee-local-density/check_fixed_modulus_coupled_cvp.py)
