# Blind degree-64 affine-orbit run

The single input is the upcoming degree-64 canonical product of the two CM half-field factors, supplied as one public integral Gram matrix \(G\) and one marked action \(J\). Freeze the code and this protocol before opening its matrices. Bind the first designated public input by file hash and ordered matrix hash before invoking the worker. The selector receives only the two public matrices and a fixed case name. No ancestry, chart, factorization, witness, reference minimum, degree-128 control or historical panel enters selection.

Use the [frozen pilot](../affine-orbit-pilot/protocol.md) without changing any choice of basis, targets, anchors, rounding, ranking or tie rule. With dimension 64 instead of 32 there are 64 LLL columns and 4,032 signed column pairs, or 4,096 raw targets. Use the first member of each distinct signed scalar orbit in the pilot's sorting order, up to eight anchors and 32,768 corrected target attempts. Reprice every completed returned residual in the original Gram and retain zero and repetition counts. A completed run returns the pilot's winner. No partial run returns a selected winner.

Run exactly once in a fresh Python process with a 60-second wall-clock deadline, including imports, input loading and checks. Only write-only logging is inserted in the pilot loop. Record each finished stage, all available pilot summaries, and the energy for every completed raw or corrected scoring batch, in target order. While working, a five-second timer records the active arithmetic routine and available loop indices. Progress records survive termination. A timeout or error is a charged outcome even if a candidate was already found. Do not replace it with a rerun or an independent nearest-plane implementation. Independently scored reference information, if later supplied, may be compared only after the selection outcome is saved.

Run with Python's bytecode cache disabled. The freeze pins the pilot, its four arithmetic dependency files, the adapter, this protocol and the runtime versions. The public input is bound in a separate receipt once it has been designated.

    python3 -B run.py freeze
    python3 -B run.py select /absolute/path/to/public.json
