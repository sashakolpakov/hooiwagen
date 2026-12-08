# Pre-execution source reviews

No constructor, producer, checker, arithmetic probe, or old executable
has run. This finalized review is included in the exclusive seal.

The root reviewed the protocol and full core sources: field.py, lll.py,
solver.py, build_panel.py. Exact H recovery, all 32 coefficient-product
constraints for the O-bilinear dual, H^(-T) contraction, Gram-LLL,
full value-ideal normalization and original saturated children passed.

The proof auditor independently checked the exact value module,
coefficient/value score ratio, trace-Fock constant and rank-eight LLL
capture prediction. The coefficient-field calculation is independent
of the producer and the proof-only word is not a solver input.

The proof auditor completed a static producer/core, checker and wrapper
review. Independent Q(i)(sqrt(2)) arithmetic, diagonal-coordinate Fock
contraction, Smith image/index checks, complete LLL replay, all sixteen
row tests, original saturated children, the 129-word reference,
corruptions and checkpoint handling passed. Numeric-string bit counting
and the final inventory exclusions were included in that review.

The implementer independently read the complete checker through main,
including partial states and corruption controls, and approved it.

The root independently read every source and the complete checker and
protocol. The exact arithmetic, common process group, startup-aware
limits, exclusive records, inventories and failure propagation passed.
Root and auditor authorized exactly one seal and one execution under
the unchanged 15/20/40-second limits. No retries or historical runs are
authorized. Only source reading and AST parsing preceded this seal.
