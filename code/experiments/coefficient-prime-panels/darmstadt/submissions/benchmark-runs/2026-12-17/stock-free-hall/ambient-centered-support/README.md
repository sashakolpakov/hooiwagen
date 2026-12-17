# Ambient centering on a partial prime-conductor basis

For prime conductor \(p\), place the coefficient word in \(\mathbb Z^p\)
with a zero at the omitted site. The cyclotomic relation identifies
arrays differing by a constant. If the support has \(d\) sites and
the sum of the entries is \(T\), the squared norm in the orthogonal
quotient is
\[
C(a)=\|a\|^2-T^2/p.
\]
The \(d\) coordinates \(a_j-T/p\) and the additional coordinate
\(-\sqrt{p-d}\,T/p\) give exactly this norm. The Gram is
\(I-\mathbf{1}\mathbf{1}^{\mathsf T}/p\), with eigenvalues
\(1-d/p\) on the constant direction and \(1\) on its complement.
The implementation uses the true conductor in this formula for
every supported frame. A denominator of \(d+1\) represents a
different quotient when the support is partial.

An omitted coefficient \(t\) gives ordinary squared norm
\(C(a)+p(t-T/p)^2\). Therefore the shortest single rotation
comes from one of the available coefficients nearest to \(T/p\).
Its squared norm can be priced with integer arithmetic. The exact
check covers all 7,940 phases of 20 original rank-396 donors.
[Rotation replay](original-397-check.json)

The original rank-396/index-397/seed-zero support had 332 sites.
Both arms started from the same exact integer basis and used four
width-64 tours with 1,500,000 visits per window. They recorded
intermediate physical candidates and rechecked all terminal rows.

| Metric | Best raw square | Best single rotation of a logged word | Native CPU seconds |
|---|---:|---:|---:|
| Ordinary | 583,760,279,213 | 581,236,374,428 | 149.248 |
| Ambient centered | 621,242,073,562 | 619,776,667,695 | 147.712 |

Both runs exceeded the organizer cutoff of 163,991,127,822. The
centered metric returned the larger squared norm on this prepared
support. Its arithmetic identity holds independently of the quality
of the projected proposals.
[Matched clocks and original-HNF checks](first-matched-rank396.json)

The rank-378/index-379 repeat kept 350 coordinates and matched the
starting basis, width 72, and 1.8-million-visit window limit.
Both workers finished three tours before the elapsed-time guard.
Through those complete tours, the best rotated squared lengths were
234,886,716,198 ordinary and 219,386,354,126 centered. Including
both fourth-tour fragments changed the best scores to 199,175,093,245
and 210,988,863,174, respectively. The same physical readout can
therefore reverse the ranking when the extent of the search changes.
All four reported scores exceed the cutoff of 149,510,185,068.
[Equal completed-tour and guarded-run results](matched-rank378.json)
