# Exact orthogonal-sum readout

Design only: no new projector scan, child construction or recognizer run has
occurred. Keep all eight original G,J inputs and their verified input-derived
metric bases U. Import no old chart, flag, score, minimum, factor, canonical
embedding or shortest witness. Earlier frozen outcomes remain unchanged.

## First integral projector

Scan basis columns in order. For w=Ue_j set V=[w,Jw,...,J^(n-1)w] and

    Pi=V*(V^T G V)^(-1)*V^T G.

Verify rank n, Pi^2=Pi, Pi^T G=G Pi and Pi J=J Pi. The lattice splits
orthogonally along this flag iff Pi is integral: Pi and I-Pi then preserve
Z^(2n), and their complementary images sum to the entire lattice. Conversely
an exact lattice split makes its orthogonal projector integral. Stop at the
FIRST integral projector; otherwise test all 2n columns and return UNKNOWN.
Record every failed gate, including repeated directions. No E-chart or norm
product test is required, and no child result influences split selection.

Saved matrix support already establishes structural feasibility for the last
three block inputs: G,J,C are block diagonal and the sole saved flag is(e0,e1),
so its projector is diag(I,0). This observation is not passed to the selector
or used to bypass any checks. No outcome is promised for the other parents.

## Children and deterministic basis preparation

Acquire column-HNF bases B0,B1 for the images of Pi and I-Pi. Verify
T=[B0 B1] is integral unimodular, B0^T G B1=0, and T^-1 J T has integral
cyclotomic diagonal blocks. This independently checks saturation/index1.

For each child, project every U column, discard zero projections and choose
the least-energy nonzero result (first-index ties). Express it in the child
basis, divide its integer coordinates by their positive gcd, and complete
the primitive vector to a unimodular integer basis using exact Bezout row
operations. Verify the completion and transport G,J. This preserves an
available input-derived short vector without SVP, fresh LLL or an archived
witness. Update the original-coordinate incumbent atomically if improved.

Clear a common parent metric denominator D if necessary. For EACH child
compute c=gcd of ALL integer Gram entries, divide its Gram by c and verify
integrality. Do NOT divide by quadratic energy content instead. All returned
energies/lower bounds are multiplied by c and final parent values divided
by D. Record this normalization even when a cheap bound skips recognition.

## Fixed readout

Apply the unary orbit-determinant/energy-grid lower bound first. A child
lower bound at least the CURRENT parent incumbent resolves that child for
minimum composition without requiring its exact minimum. Otherwise call the
validated [sparse-factor unary core](../../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/solver.py)
once with ONLY the normalized child id,G,J. Keep its K=3 spectral budget,
first-factor rule and numerical index limit512 unchanged. No GP fallback,
second factor, alternate split or historical answer is added.

Use only normally completed EXACT outputs as exact child minima. Preserve
UNKNOWN, timeout and error records, transporting and checking any retained
word in the original parent. Since mu(L)=min(mu(L0),mu(L1)), certify the
parent when both child lower bounds reach an attained parent incumbent;
otherwise return UNKNOWN. Children are processed in order(Pi,I-Pi).

## Fixed panel and budgets

Copy the same eight original inputs, in their original order, from the frozen
arithmetic-rounded-products panel. Copy only each verified U from its saved
preparation. Use a 30-second whole-process limit per parent and a 12-second
subprocess limit for each unary call, within the parent limit. Give the
independent checker 90 seconds and the entire run 360 seconds. No retry,
alternate split or parameter adjustment follows a failure. Atomic checkpoints
preserve every completed gate, child construction and recognizer checkpoint.

Charge the inherited metric-preparation seconds separately. The conservative
full old-worker cost may also be displayed, but contains preparation and must
not be added to it. Input-copy/seal, new processing and checking are separate
measurements. The old optimizers and checker mains are never rerun.

Pin the bounded unary solver, its theta dependency and its independent
certificate verifier. The new independent checker verifies original inputs,
every projector gate through the selected first split, unimodular child
completion, content division, all original-coordinate witnesses and minimum
composition. It independently invokes only the prior verifier's library API
on new child records. Source review and a frozen manifest precede execution.

This is an exact optional decomposition branch, not a complete global solver.
An integral projector need not occur in a written basis direction. A genuine
split can still leave a child outside the bounded recognizer's scope. Both
outcomes are UNKNOWN, and all prior frozen outcomes remain unchanged.
