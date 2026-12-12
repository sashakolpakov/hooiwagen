# Independent review of the single frozen run

The frozen run and independent checker passed on all four declared inputs.
A read-only post-run review verified all 29 sealed hashes, the stored
process/checker statuses, exact full-bank floors, cover outputs, and work
records. No optimizer or checker was rerun and no frozen file was edited.

The independent checker reconstructs the mixed quartic kernel from physical
quadratic matrices, proves full integer-valued saturation using a separate
Smith-index calculation plus inclusion, and verifies every primitive
zero-lock lift, conditional strict bound, i-closure, and original-coordinate
height bound. It checks exact random weights and full complex consensus,
line saturation/transport, unchanged complete physical controls, and three
corruption rejections.

| Input | Known-zero real rank | Result | Final quotient GS floor times cap^4 |
|---|---:|---|---:|
| Native anisotropy | 10 | One infinity line covers all 8 nonzero candidates | 1 |
| Dense integral transport | 10 | One infinity line covers all 8 nonzero candidates | 1 |
| Dense quartic graph | 0 | Unresolved | 625/512 |
| Isotropic control | 0 | Unresolved | 32 |

The value-row lattice has index one in every case: the full quartic
integer-valued saturation adds no further divisor on this panel. The last
two floors are at least one, so no nonzero integer combination anywhere in
their declared full bank passes the strict bound. This is stronger than
the observation that the displayed LLL rows failed. It is a statement
about this bank and reference metric, not all tensor certificates.

The native and transported runs each accepted three of the eight sparse
product trials; accepted repetitions need not increase rank. Primitive
Schur closure then reached rank ten. Every finite RANSAC system had an
empty locus, certified by full consensus on its first random trial. The
successful covers came from the separately checked infinity-squared
chart. Consequently this run did NOT exercise nonempty finite sampling,
six-slice sampling, primitive-field acquisition, or resultant factor/root
readout. Those branches were reviewed in source, but their implementation
is not validated by this run.

The whole run took 23.735384 seconds including startup and checking.
The independent checker took 12.481128 seconds as a process, 11.401303
seconds internally. Inherited normalization/acquisition preprocessing is
charged separately at 28.631170 seconds; it was copied, not rerun. The
run is an exact acquisition/verification control and does not establish
a uniform probability of useful global capture.

Results SHA256:
`7e267b8e5478f70eee35df9879135303c01bf79c38d60786c21542afde924218`.
Freeze SHA256:
`ef7a9ef72199e92047cb0a21fab5704a6c498e95ca0547ed05e2f5f4539e290a`.
Independent checker SHA256:
`02d3da761987553e4f291882f6da80c672f4e7aad80d1170fef49a510f07df9f`.
