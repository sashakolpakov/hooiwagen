# Independent review of the frozen mod-four certificate

The single frozen run and independent checker passed. Read-only postreview
recomputed all 15 manifest hashes and verified the result digest binding:

    d5fbedb69bc792b2c97ed68a73eecfee9b8c4f64fbc4d49cebae7f5763683cd7

The original degree-eight Q=4 input has exact squared minimum 6. Its upper
witness is the verified least-energy column of the previously acquired U;
none of the 2,496 new sparse-basis proposals improved it. The new result is
the complete lower certificate through energy 5, not discovery of that
upper word or use of an archived minimum.

The producer tabulated 697 subsets, performing 1,936 syndrome XORs. Its
300 equal-syndrome joins contained 278 ordering rejects and 22 accepted
supports. All 38 sign-lift contexts were inconsistent, with checked
left-null witnesses and 205 row XORs. All support and context completion
flags, counters, original witnesses and exact input bindings agree.

The independent checker imports no producer code. It obtains supports
from all 256 systematic binary graph codewords and exhausts 496 sign
assignments across the contexts, separately from replaying instrumentation.
Thus the proof of absence does not rely on the producer's join or its
elimination result. All three corruptions were rejected: deleted support
coverage, a zero left-null obstruction, and a corrupted original witness.

Measured wrapper time was 0.794004625 seconds, including worker/checker
processes and their startups. Worker process/internal times were
0.231962292/0.077162625 seconds; checker process/internal times were
0.492224084/0.427970042 seconds. Copy/seal took 0.009098791 seconds
separately. Reused metric preparation was 0.033351125 seconds inside an
older 1.024754250-second worker envelope; these overlapping historical
times must not be added to one another as independent work.

The mathematical mod-four sign identity is prior repository work, as
credited in PROTOCOL.md. This run implements an input-derived lower
certificate for this previously unresolved case. It does not prove a
uniform small energy cap or solve the degree-16 coupled graph. Every old
UNKNOWN result remains preserved. No producer, checker, or previous
optimizer was rerun during postreview; no frozen file was edited.
