# Frozen unitary split-prime neighbor theta computation

Inputs are dyadic n>=2, an odd prime p congruent to 1 modulo 2n, a root r of
order 2n, and an integer coefficient-energy cap B. The lattice is
U=(p,X-r)/(p,X-r^-1), with its canonical coefficient metric. The solver receives
only n,p,r,B, never a basis, minimum, shell, or short-vector hint.

The main case is (n,p,r,B)=(32,193,94,4), with a 30-second whole-process cap.
Independent controls through B=2 are (2,5,2), (2,13,5), (2,17,4), (4,17,2),
and (4,41,3). No full physical enumeration is permitted for n=32.

Before calling the DP, check the scalar membership identity against the direct
p^2 ideal conditions. For every t modulo p, form centered residues
a_j=t*n^-1*r^j modulo p. Check their evaluations at every split root except
r^-1 and the constant and all n linear coefficients of the congruence relating
integer energy to evaluation at the Hensel lift of r modulo p^2. This proves
the equivalence for every integer shift u, not merely sampled shifts. Treat
t=0 separately as the integral ideal P.

For each nonzero t orbit under multiplication by r^-1, take its least member.
Verify that the orbits partition the nonzero residues and each has 2n members.
Set k0=sum a_j^2/p and use coordinate costs p*u_j^2+2*a_j*u_j. Centering makes
every cost nonnegative. An exact one-dimensional counting DP truncates at
pB-k0 and reads coefficients with k0+cost divisible by p. Multiply those counts
by 2n. The integral coset uses a separate energy/syndrome DP enforcing
sum u_j*r^j=0 modulo p, through ordinary energy B.

Store one predecessor per reachable state, return the main theta coefficients
through B=4 and one minimum witness if the cap contains a nonzero word, and
verify that witness by its rational energy and the p^2 ideal conditions.
Count generated coordinate options, states, transitions, cap rejections,
predecessors, orbit processing, and elapsed time. A timeout or exception never
certifies a minimum or a complete theta section.

The independent controls enumerate rational physical words in all p residue
cosets through B=2, using direct squared-coordinate bounds and p^2 membership.
They do not use the integer-energy lemma for selection. Compare every theta
coefficient and the minimum, and verify the returned witness separately.
Save protocol and code hashes before any experiment. Preserve all failures.

Prior work: `experiments/nonfree_full_phase.py` already quotients centered
fractional cosets by scalar rotation; `experiments/cyclic_syndrome_transform.py`
implements exact minimum/tie CVP syndrome updates; and
`COMMENSURABLE_ORTHOGONAL_SVP.md` gives general finite-index decoding. This audit
adds the unitary-neighbor integer-energy filter and a complete truncated theta
DP for this supplied split-prime family. It does not claim unrestricted QP SVP.
