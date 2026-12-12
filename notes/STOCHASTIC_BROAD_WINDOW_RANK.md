# Rank of randomly scaled joint broad windows

At a cut in the original physical coefficient word, let \(A,B\subseteq\mathbb F_p\)
be the attained prefix and suffix residue sets at fixed half grades. Retain just
one physical word per label on each side. Fix \(h\) circular intervals \(I_i\)
of integer lengths \(2\le L_i\le p/2\). For independent uniform
\(t_i\in\mathbb F_p\), put
\[
 M_t(a,b)=\prod_{i=1}^h 1[t_i(a+b)\in I_i].
\]
This is the zero-degree support matrix of one joint window query. Multiplying
the entries by \(e_p(c(a+b))\) only multiplies the two axes by diagonal
unitaries. The result concerns individually represented masks in
[broad-window contraction](BROAD_NATIVE_FOURIER_WINDOWS.md), including a prefix
of the random gate bank. The earlier
[ordered carry separator result](DYADIC_FOREIGN_WINDOW_RANK.md) concerns a
different mask partition.

## A large triangular minor without selecting a favorable dilation

Let \(N=\min(|A|,|B|)\), \(W_i=\lfloor L_i/2\rfloor\), and \(C>4\). Define
\[
 d=\left\lceil\frac{Cp^h}{N\prod_{i<h} W_i}\right\rceil,
 \qquad J=\left\lfloor\frac{W_h}{2d}\right\rfloor .
\]
With probability at least \(1-4/C\) over \(t\), the matrix contains an upper
unit triangular minor of order at least \(J/2\), with all entries on or above
the diagonal equal to one. Its rank is at least
\[
          \frac{N\prod_i(L_i/p)}{4(C+1)3^h}-1 .
\]
The intervals can depend on the input before drawing the multipliers. A
predetermined menu of intervals can charge the confidence for each member.

To prove it, draw auxiliary independent uniform translations \(\delta_i\).
Write \(x_i=t_i a+\delta_i\), \(z_i=t_i b-\delta_i\). They cancel in
\(x_i+z_i\). For each of \(A,B\) separately, the image vectors for two distinct
labels are independent uniform points of \(\mathbb F_p^h\). Indeed for a
fixed pair of distinct labels in one coordinate the two images determine
\(t_i,\delta_i\) uniquely. This remains true with \(t_i=0\) allowed. It makes
the occupancy count of any fixed rectangle have variance at most its mean.
Independence between the two marginal occupancies is unnecessary.

Write \(I_i=[\ell_i,\ell_i+L_i-1]_p\). For \(i<h\), restrict
\(x_i\in[0,W_i-1]\) and \(z_i\in[\ell_i,\ell_i+W_i-1]_p\). Every sum then
stays in \(I_i\). In coordinate \(h\), let \(u_h=\ell_h+L_h-1\) and use
\(x=x_h\), \(y=[u_h-z_h]_p\), both in \([0,W_h-1]\). On the restricted
submatrix the last gate accepts exactly \(x\le y\). Indeed
\(x+z_h\equiv u_h+x-y\), with distance from \(u_h\) at most \(W_h-1\), and
\(L_h+W_h-2<p\) prevents wrap into the opposite end of \(I_h\).

Divide \([0,W_h-1]\) into consecutive pairs of length-\(d\) bins, ignoring
any remainder. In pair \(j\), seek a left label with \(x\) in its first bin
and a right label with \(y\) in its second. These box occupancies each have
mean at least \(C\), so each is absent with probability at most \(1/C\).
Markov's inequality bounds the probability that more than half the \(J\)
pairs fail by \(4/C\). Choose one label on each side in every successful
pair. Earlier selected rows lie below later column thresholds. Later rows lie
strictly above earlier thresholds. This gives the triangular minor. Its
existence is a statement about \(t\) alone, so averaging over \(\delta\)
proves the claimed bound on \(t\). Finally \(N\prod_{i<h}W_i/p^h\le1\) and
\(W_i\ge L_i/3\) give the displayed lower bound.

The inverse of the restricted triangular matrix is the first-difference
operator of spectral norm at most two. Every singular value is therefore at
least \(1/2\). If the constructed minor has order \(k\), any approximating
matrix \(V\) of rank \(r\) over \(\mathbb R\) or \(\mathbb C\) satisfies
\[
                 \|M_t-V\|_F^2\ge (k-r)_+/4 .
\]
The same estimate holds after the separable character twist. An elementwise
approximation at sufficiently small absolute error also incurs the rank.
Exact rank of the zero-one mask holds over any field because the selected
minor has determinant one.

## Native first-shell application and limits

Use an actual first-shell cap \(\mu\), with half grades
\(e_L=\lfloor\mu/2\rfloor\), \(e_R=\lceil\mu/2\rceil\). For each half, two
distinct words with one residue have native difference of squared norm at
least \(\mu\). Their integral inner product is at most
\(e_{L/R}-\mu/2\le1/2\), hence at most zero. A nonzero equal-length family
with pairwise nonpositive dot products has size at most twice its dimension.
Indeed the Gram of the unit vectors has trace equal to the family size,
Frobenius norm squared at most twice that size, and rank at most the
dimension. Both residue sets therefore contain at least the signed unit
counts \(2^e\binom me/(2m)\) at their respective half size \(m\) and grade
\(1\le e\le m\). If both half sizes and both grades are linear in the
original dimension, these sets have exponential size. The same reasoning
applies on the last empty shell, with both grades at most
\(\lceil\mu/2\rceil\). Only distinct labels within each side are needed.
Common labels between the two sides present no problem.

For a fixed number of random probe scales and an exponentially large prime,
all-wide noncentral branches in the actual dyadic bin bank include
intervals of length \(\Omega(p)\) once \(M\ge8\). The displayed minor
therefore has exponential size at genuine linear-energy first-shell cuts.
Earlier central gates in a panel can already have exponential mask rank
when \(N\prod_i (L_i/p)\) is exponential. The final central intersection,
however, can be supported only at syndrome zero. All-wide branches can also
be omitted in a total-weight approximation if their kernel factors are
tiny. This rules out small-rank representations of the individual support
matrices at these cuts. Signed joint contraction, direct arithmetic
counting, and a sampler that needs only the conditioned final relation fall
outside the bound. The result concerns the specified physical cut.

## Adaptive interval endpoints

A weaker bound works simultaneously for **all** rectangular interval queries
at a given draw of \(t\). Write \(D_t(A)\) for the maximum ordinary count
discrepancy from \(|A|\prod_i |I_i|/p^h\). For each circular interval the
magnitudes of normalized Fourier coefficients are bounded by \(g(0)=1\)
and \(g(k)=1/(2\min(k,p-k))\) for \(k\ne0\), by the geometric formula. For
every nonzero \(k\in\mathbb F_p^h\), the scalar \(k\cdot t\) is uniform and
\[
 \mathbb E_t\left|\sum_{a\in A}e_p((k\cdot t)a)\right|^2=|A|.
\]
Sum the products of those Fourier bounds to obtain
\(\mathbb E D_t(A)\le \sqrt{|A|}(2+\ln p)^h\). The same holds for \(B\).
At probability at least \(1-2/C\) both discrepancies are below
\(C\sqrt{|A|}(2+\ln p)^h\) and its analogue for \(B\). Run the same staircase
construction with translations zero and take
\(d> Cp^h(2+\ln p)^h/(\sqrt N\prod_{i<h} W_i)\). Every paired bin is now
occupied, simultaneously for all choices of the endpoint intervals for which
the bound leaves complete bins. This allows selection of endpoints after
inspecting \(t\), with lower rank on the order of
\(\sqrt N\prod_i(L_i/p)/(3(2+\ln p))^h\), up to absolute constants and the
confidence factor \(C\).

## Exact replay

The finite replay first certifies the true native grade \(8\) by independent
exact split enumeration at \(n=16,p=47809,\omega=21588\). It calculates
explicit staircase minors for fixed seeded random gains and also finds exact
binary ranks of the full support matrices, giving certified lower bounds for
real ranks. The balanced true grade has 1,136 distinct labels on each side,
with exact native support rank 12. Across eight independent two-gate banks,
the all-wide masks have certified rank from 1,060 to 1,134. Across eight
three-gate banks, the range is 1,058 to 1,125. The first central masks in
the first draws have certified ranks 230 and 672. Completing the same
respective banks reduces both to the native rank 12, because each final
central intersection contains just the zero syndrome.
[Replay](../code/experiments/random_broad_joint_window_rank.py)
