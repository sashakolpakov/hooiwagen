# One read-only same-state gap-cover scan

Fixed before execution. Read the four completed uint16 potential arrays from
the frozen `../coupled-bellman-potentials/` run. Do not modify those artifacts,
call an old main, repeat a Bellman layer, or extend the pass count.

Bind the old manifest, results and independent replay result. Verify every old
frozen source hash, the result bindings, all four array SHA256 values and exact
lengths. Input is the completed n16,Q8,D6,B44 run; reject missing, malformed,
inconsistent or partial records.

Read little-endian uint16 and convert to Python signed integers. Set h0=0,
E={h1<=44}, and compute

    m(u)=max(h1(u), h2(u)-h1(u), h3(u)-h2(u), h4(u)-h3(u)),
    L=min_(u in E) m(u).

Visit every boundary index once in increasing order. Save the complete
histogram over E, its count, L, and the first minimizing index, with h0,...,h4,
all differences, residue digits and previous coefficient. Empty E certifies
exclusion directly. No prediction, parameter selection, restart or second scan.

Every genuine anchored closed through-cap word starts at some u in E, where
ALL four inequalities h_k(u)-h_(k-1)(u)<=q hold. Thus q>=L; outside-cap words
have energy>=45 and the separate x=0 nonzero branch has energy>=128. Report
min(L,45) as a global lower bound. Combine with the previously justified
summary bound28 without scanning again. If the new bound reaches45, the saved
verified incumbent proves minimum45; otherwise the minimum stays unresolved.
Never alter the old UNKNOWN record.

One new process, hard20-second cap including startup, hashing, I/O, scan and
publication. A process-group wrapper preserves any failure and never retries.
Source hashing/seal is separately timed. Output publishes exclusively and
atomically. Partial temporary output is not a certificate. The independent
review checks the attaining state by direct array reads without repeating the
full scan. Record counts, new time and inherited run time separately.
