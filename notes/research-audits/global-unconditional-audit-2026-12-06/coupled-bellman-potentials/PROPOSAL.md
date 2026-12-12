# Exact coupled-transfer Bellman potentials

Design only: no new incumbent scan, transfer computation, compilation or timing
run has occurred. This concerns only the unresolved original case3, the degree16
Q8 coupled graph. Preserve all frozen sources and outcomes.

## Input-derived preparation

Copy original G,J,n and the previously verified metric basis U, charging its
original preparation. No row, recurrence, minimum, graph word or saved
potential is supplied. Recompute the least-energy U column and scan every
signed combination with support at most3, first sign positive:32+2*C(32,2)
+4*C(32,3)=20,864 proposals. Price every proposal and verify every improving
word in original G. No adaptive new basis or second proposal dictionary.

Recover Q,H from the written coupled Gram blocks and verify the exact physical
three-square map. Scan all odd geometric sums U_t=1+...+X^(t-1),1<=t<16;
verify each integral unit determinant and V_t=U_t H mod(X^16+1). Select least
memory max(deg U_t,deg V_t), then least t. This repeats only cheap acquisition
arithmetic, not the earlier verifier main. The existing
[structural record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/coupled-graph-structure/result.json) predicts U7,V4 but
is not an algorithm input. Decline unsupported metric/marking/chart, modulus,
or memory instead of importing fixture metadata as a promise.

Compute actual Gram energy content g and strict rounded cap
B=g*floor((incumbent-1)/g). The current input-derived incumbent is at most48;
if B=0, the energy grid alone certifies it. Otherwise use
X=floor(sqrt(2B)), P=2X+1, and the exact
[six-slot transfer](../COUPLED_GRAPH_SIX_SLOT_TRANSFER.md).

## One exact block and the closed-word certificate

Let u=(s,p), with s in (Z/Q)^D, D the acquired check memory, and
p in[-X,X]. The one-step state is s'=A s+b x. The cheapest permitted y is
acquired by centering d=(1+2V0)x-2s0 modulo2Q, then y=(d-x)/2. Its cost is

    c(s,p,x)=(x+p)^2+(x^2+d^2)/2.

All through-B words have this x alphabet. Choosing cheapest y preserves its
next residue state and cannot increase energy. The separate x=0 branch has
nonzero energy at least2Q^2=128, so is irrelevant below B<=47. Scalar signed
rotation lets a nonzero minimum use x0>0. Do not also impose the distinct
cheap-edge rotation condition.

For any nonnegative integer potential h on boundary states, let Fh be the
minimum of sum c+h(-s_n,-p_n) over n steps, with x0>0 and other x unrestricted
in the fixed alphabet. The terminal twist is a permutation, not an omitted
closure condition. A genuine negacyclic closed word starts at u and ends at-u,
and therefore gives

    Fh(u)-h(u) <= its physical energy.

Set h0=0 and acquire hk=F h_(k-1), with at most four fixed passes. No saturation,
terminal pruning or floating arithmetic. Let E={u:h1(u)<=B}; every closed
through-B word starts in E. Empty E proves exclusion. Otherwise a verified
min_(u in E)(hk(u)-h_(k-1)(u))>B also proves exclusion. Test after each pass and
stop at the first passing certificate; if none passes after four, return
UNKNOWN. A failed test is not a nonexistence claim. Truncate any reported
numerical lower bound at B+1, because E was acquired for this threshold.
Retain the original-coordinate incumbent throughout.

This is a sufficient certificate for closed paths, not an assertion that a
short free-boundary path closes. Repeated-block paths may have a smaller mean
cost than any one-block closed word, so four-pass success is unpromised.

## Exact distance-transform integration

For fixed s each local update is

    min_x [(p+x)^2+t_s(x)],
    t_s(x)=(x^2+d^2)/2+h_next(A s+b x,x).

An exact lower envelope of increasing-center parabolas uses integer ceiling
breakpoints and O(P) work, including the x>0 restriction at layer0. This reuses
the operation in
[cyclic_syndrome_transform.py](../../../../code/experiments/cyclic_syndrome_transform.py)
and [joint_suffix_width.py](../../../../code/experiments/joint_suffix_width.py); the
distance-transform algorithm itself is not new.

Each pass costs O(n Q^D P) arithmetic operations, replacing the naive extra
P factor and avoiding an explicit Q^(2D) start/end table. The numerical state
factor Q^D remains. At saved cap47, Q8,D6,X9 there are4,980,736 boundary states
including p, and at most396 cost per edge. Four exact passes are at most25344,
so uint16 storage with uint32 intermediate arithmetic suffices. Decline if
derived size/height guards fail. One potential array is about10MB; at most
four arrays, approximately40MB total, are saved plus small records. h0 is
implicit. No expanded tensor or all-pairs boundary table is allocated.

## Fixed budgets and independent checks

Proposed limits: compile30 seconds, producer45 seconds, checker60 seconds,
aggregate150 seconds including compilation/startup; input copy/seal measured
separately. One main instance, at most four passes, no tuning or retry. Record
every sparse proposal, recurrence candidate, offered parabola, hull removal,
value query, complete potential hash, minimum gap, eligible-state count,
resource exit and valid incumbent. Incomplete arrays stay temporary and are
never used as proofs; completed arrays/checkpoints are published atomically.

The independent checker reconstructs original G,J and preparation, checks all
incumbent proposals/recurrence identities, and replays each completed block
using a separately implemented rational-intersection lower envelope. It compares
every state value and verifies terminal sign permutation, eligibility, gap and
any final original-coordinate witness. No new scalar coefficient enumeration
is used on the main instance.

Predeclared small algebra controls validate the two envelope implementations
against direct action loops: t=0..31, P=2*(t mod10)+1, centers j-floor(P/2),
costs (17j^2+5j+11t) mod97, with both unrestricted and positive-x alphabets
whenever nonempty. A separate n4,Q2,U=1+X+X²,V=1,B3 transfer control uses the
NONCONSTANT terminal potential h(s,pindex)=(7s+3pindex+1) mod11. Compare its
full Fh block to direct path expansion, including terminal negation and x0>0;
separately check the closed-word inequality on every closed path in that
expansion. Do not equate a free-boundary minimum with a closed minimum. These
are operation checks, not substitute evidence for the main state scan.

No old main or optimizer is rerun. Source/checker review and a frozen protocol
must precede execution. Even success would be a reusable fixed-memory partial
readout, not an unrestricted quasipolynomial lattice algorithm.
