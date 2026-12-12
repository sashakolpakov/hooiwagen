# Independent static producer review

Result: PASS for the current producer and certificate contract. This is a
source-only review by the peer, completed before sealing. No source import,
fixture construction, compilation, candidate arithmetic, historical replay
or executable run was performed.

Full files read: [PROPOSAL.md](PROPOSAL.md), [PROTOCOL.md](PROTOCOL.md),
[producer.cpp](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/producer.cpp), [SOURCE_SCHEMA.md](SOURCE_SCHEMA.md), and
[readout.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/readout.py). The parameter serializer and coset/digit output
section of `prepare.py` were also read. This review does not substitute for
the separate full preparation, wrapper and independent-checker reviews.

## Native recurrence and completeness

The producer traverses every case, acquired coset and first digit. Each
layer has exactly `2*p*digit_count` states with the specified syndrome,
digit and nonzero layout. All cells begin at INF with sentinel predecessors;
only the selected initial cell is finite. Variable layer digit counts are
used consistently when decoding predecessors and indexing targets.

Every finite predecessor tries every new digit. Negative syndrome updates
are reduced correctly; the nonzero flag tracks physical numerators. INF
never enters cost arithmetic. The least predecessor index is retained on
ties. Terminal states use the target syndrome and nonzero flag, and every
terminal receives the negative negacyclic closing term. There is no partial
cost pruning. Context and case ties retain the earliest prescribed entry.

Backtracking uses the appropriate layer layout and reaches the unique initial
cell and sentinel. A wholly unreachable terminal set is a completed context
with null minimum/path/word, not a fabricated witness. Complete context
coverage, rather than a discovered improvement, determines exact eligibility.

## Parser, integer range and format

The initial review found unchecked formatted extraction before use of local
integers, and unsafe potential range arithmetic on malformed digits. These
were corrected and the final source was reread: every extraction is tested
immediately, fields are initialized, `r` and `t` use explicit signed bounds,
`z` lies in `[-3,3]` before multiplication, and the digit identity uses int64.

The fixed dimensions bound all state indices and costs. Cost multiplication,
addition and closing subtraction use signed64; the stated `45*n*p^2` bound
is conservative. Byte encoding is explicitly little endian and does not
serialize padded C++ structures. Signed integers are converted to the
specified two's-complement unsigned byte representation. The header has
exactly `136+12*n` bytes; cumulative offsets count cells, and payload cells
are exactly eight cost bytes plus four predecessor bytes. The parameter
digest is bound in the header and independently checked, not recomputed by
the native producer.

## Publication and accounting

Temporary files are created exclusively. Complete tables are flushed and
published without overwriting an existing target, followed by their exclusive
context JSON. Progress metadata is separately replaceable and is not a
complete certificate. A stopped unpublished context cannot contribute a
lower bound. Published payload and attempted transitions have separate caps;
partial transition work remains counted even when its context is unfinished.

The schema binds all context indices, first digits, layer dimensions, terminal
values, paths and hashes. The conservative complete-context offer and cell
counts charge all first digits. The certificate argument is valid: all
transition inequalities and an attained predecessor for every finite entry,
with the exact initial layer, imply Bellman equality by induction. The
independent checker must still validate those facts before final acceptance.

## Original-coordinate readout

The current readout verifies the full completed-prefix order, all header
lengths/offsets/digests, every reported terminal minimum and terminal state,
and the syndrome/nonzero path identities. It checks the complete scaled
energy including closure, the integral original lift through `B^-1`, and
the original Gram energy. The backend case summary now also binds the
selected terminal state. It handles finite and unreachable contexts
separately and preserves the earliest minimum context.

Readout deliberately does not rerun Bellman optimization or independently
prove native tables optimal; that obligation belongs to the separate
certificate checker. An accepted result additionally requires the protocol's
source bindings, complete schedule and independent certificate review.

No remaining producer or schema defect was found in this static review.
This approval does not authorize sealing or execution.
