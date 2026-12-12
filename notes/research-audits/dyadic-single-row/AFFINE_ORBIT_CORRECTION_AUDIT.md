# Auditing full-rank affine orbit correction

Alexander Kolpakov

This audit concerns the actual candidate generator in the
[frozen five-case pilot](affine-orbit-pilot/protocol.md). It does not assume
an exact CVP oracle or establish minimum retention for arbitrary inputs.
The historical remainder and degree-64 control are separate experiments.

## The priced operation

The input is an integral positive definite Gram matrix \(G\) and an integral
isometry \(J\) defining a rank-one action of
\(R=\mathbb Z[X]/(X^n+1)\), with \(n\) a power of two. Exact Gram-LLL
supplies columns \(b_1,\ldots,b_n\). The raw menu contains those columns and
both \(b_i+b_j,b_i-b_j\) for \(i<j\), exactly \(n^2\) words. Up to eight
distinct signed scalar orbits of columns supply anchors \(y\).

For each anchor form \(C_y=[y,Jy,\ldots,J^{n-1}y]\). It is nonsingular
by irreducibility of \(X^n+1\); its columns generate \(Ry\subset L\).
Reduce its Gram by ordinary LLL, obtaining a basis \(B\) of that same
sublattice. One nearest-plane pass on each unchanged raw target \(x\)
returns \(z=x-Br\in L\). Keep the cheapest nonzero raw or corrected word,
always repricing in the original \(G\).

There are at most \(8n^2\) corrections and nine LLL calls. Matrix powers,
integer determinants, rational LDL, rounding and repricing all have
polynomial written bit cost. The index \(|\det C_y|\) may be large, but
the operation does not enumerate its cosets. This is a priced operation on
every valid unary input, not an oracle for each coset optimum. Implementation
timeouts remain censored outcomes and must be counted.

With column bases and \(B^{\mathsf T}GB=L\Delta L^{\mathsf T}\), round
backwards in \(L^{\mathsf T}B^{-1}x\), subtracting the already chosen higher
coefficients. Half-up rounding leaves the transformed residual coordinates
in \([-1/2,1/2)\). Rounding \(B^{-1}x\) independently would be a different
operation. Raw candidates remain available when a correction raises energy
or returns zero. This mechanism already appears in
[NATIVE_DUAL_SHELL_RESIDUAL.md](../../NATIVE_DUAL_SHELL_RESIDUAL.md), which
reduces original basis rows modulo a word's full rotation lattice, and in
the related [anchor quotient proposals](../../CONDUCTOR_TARGET_FLAGS.md).
The experiment tests a particular selection rule and supplies new finite
evidence, not a new nearest-plane algorithm.

## Separating retention from rounding

After saving a completed blind run, an independently certified shell can
diagnose failure. In written lattice coordinates define
\[
 \rho_y(v)=C_y^{-1}v\pmod{\mathbb Z^n}.
\]
Then \(v-x\in Ry\) exactly when \(\rho_y(v)=\rho_y(x)\). Every corrected
residual retains its raw target's residue, whatever basis or rounding rule
is used.

If no raw target shares a residue with any shortest word at any anchor,
even exact optimization in these cosets cannot recover a minimum. This is
a failure to retain a minimum in the chosen subproblems.

If a target shares a **nonzero** residue with a shortest word, exact CVP in
\(Ry\) at that target would return a residual of squared length \(\mu(L)\).
A miss despite such coverage therefore concerns the rounding step. This
diagnosis does not supply an efficient replacement for that step.

For the zero residue, ordinary exact CVP returns zero, even when \(Ry\)
contains a nonzero minimum. Recovering that minimum requires nonzero-CVP or
SVP. Zero-class coverage is therefore recorded separately; merely deleting
zero from the output does not perform the additional computation.

Comparing exact rational residue tuples measures finite coverage. References
must not enter the selector or tune it on the same declared test set. The
number or fraction of covered cosets alone does not locate an arbitrary
lattice's shortest shell.

## Initial diagnostic

The five-case pilot improved the raw menu's one certified success to five.
Its inputs were historical metrics on one nonprincipal module, with archived
complete shells. The separate posthoc diagnostic checked all 40 anchors:
11 had no winning class, one had only zero-class coverage, nine represented
a nonzero winning class but Babai returned no minimum, and 19 returned a
minimum. Of 40,960 anchor-target pairs, 921 were in nonzero winning classes;
147 corrections were optimal. All five diagnostic processes finished in
25.23 seconds total. [Exact per-anchor ledger](affine-orbit-diagnostic/RESULTS.md)

On `fresh-nonfree-2`, anchor column 27 represents 48 of the 64 minima through
98 raw targets but returns none. On `hermitian-nonfree-14`, anchor column 21
contains the entire minimum shell; its three zero-class targets all correct
to zero. These are failures of individual selected anchors, not failures
of the overall pilot, whose other anchors succeeded.

Every output is an exactly verified upper bound. Optimality here comes from
separate reference computations. Neither retention of a minimum by the
whole polynomial menu nor success of nearest-plane inside a winning coset
has a uniform theorem. The remaining tests must keep these two questions
separate and retain every failure and timeout.

## The remaining historical panel and its actual miss

The unchanged rule attained 24 of 25 supported reference minima, versus
15 of 25 for the identical raw menu. Two rank-two inputs were unsupported:
one scalar orbit does not span those ambient lattices. The supported runs
charged 25,600 raw words and 176,128 corrections across 172 anchors, with
5,216 zero residuals. There were no timeouts or execution failures. The 27
processes used 51.45 seconds wall time in two worker slots; summed case
times were 99.75 seconds. Together with the pilot this is 29 of 30 supported
historical unary cases, not a probability claim about new lattice classes.
[Complete outcome ledger](affine-orbit-holdout/RESULTS.md)

On the sole miss, `fresh-nonfree-6`, raw length 99 became 92, but the minimum
is 90. Every one of its 64 shortest words belongs to a **nonzero** coset
represented in the selected menu. There are 250 winning anchor-target
incidences out of 8,192; none returned a minimum. No minimum belongs to the
zero class of any selected anchor. For example, anchor column 19, of index
37,249, reaches exactly one winning class through target \(b_{20}-b_{25}\).
Other anchors of indices 961 and 514 reach 88 and 157 winning targets.

The exact diagnostic accounts for all 524,288 target-minimum comparisons
using residue lookup, in 0.501 seconds including startup and reconstruction.
It supplies integer coordinate witnesses for each represented class. The
initial wrapper stopped on a schema error before any worker; that error and
the separately frozen corrected wrapper are retained.
[Diagnostic and full per-anchor counts](affine-orbit-diagnostic/holdout-misses/RESULTS.md)

Thus this particular whole-menu failure is a failure of rounding inside
retained subproblems, not a failure to retain a shortest vector. Paying for
an exact search in all those full-dimensional cosets is still unproved.
The diagnostic's knowledge of which cosets win must not be supplied to a
purported blind repair.

## A separate failure to retain any minimum

The degree-64 control uses the canonical unitary ideal
\((P_9/P_{200})^2\) at prime 257. Its class has trivial Galois stabilizer,
so it cannot be a scalar multiple of an ideal extended from any proper
subfield. A protocol fixed one unimodular scrambling seed before generating
the public file, which contains only \(id,G,J\). Its squared minimum is
four, with 256 words, established by the previous exhaustive certificate.
The new packaging checks transport and structure, not a new lower-bound
enumeration. [Input, validation and ancestry proof](no-descent-64/README.md)

The unchanged selector completed in 46.88 seconds and returned 47. It
checked 4,096 raw targets and 32,768 corrected proposals. A separately frozen
diagnostic compared all 256 minima with every raw target at every anchor.
**None of the selected cosets contains any minimum**, including the zero
cosets. Each anchor places the 256 minima in 256 distinct nonzero classes.
The 8,388,608 logical comparisons are accounted for by exact residue lookup;
the diagnostic took 10.31 seconds and checked the archived correction
energies without rerunning Babai or SVP.
[Blind result](affine-orbit-degree64/RESULTS.md) ·
[Exact missing-class certificate](affine-orbit-diagnostic/degree64/RESULTS.md)

This is a counterexample to minimum retention by the entire frozen menu.
Replacing its nearest-plane calls with exact CVP does not repair it.
Changing the anchors, raw targets or presentation could; the claim is about
the specified operation, not arbitrary algorithms or the computational
difficulty of the ideal. Its normalized minimum is four, so this is also
not an explicit family with a linearly growing normalized minimum.

The [extension lemma](AFFINE_ORBIT_EXTENSION.md) passes an independent
proof check. On block-diagonal copies of an integral unimodular Gram,
ordinary \(3/4\)-LLL cannot cross a block boundary: the previous block's
last squared Gram--Schmidt length is at most one, while the next block's
first integral vector has squared length at least one. The marked cyclic
wrap places all copies of a base anchor in one orbit. Lexicographic
minimization over block placements preserves strict base ordering, so the
same anchor orbits are selected. Orbit sublattices then split blockwise;
projections of raw targets are zero or signed base columns/pairs.

Consequently the verified failure persists at every dyadic degree
\(N\ge64\), excluding all \(4N\) shortest words from the frozen cosets.
The extended inputs have explicit degree-64 ancestry and constant minimum
four. This is an all-degrees counterexample to the selection rule, not a
hardness theorem or a new high-minimum family.

A later frozen certificate removes the eight-anchor cutoff. Every one of
the 64 ordinary \(3/4\)-LLL columns misses the complete shell through all
4,096 raw targets and zero. For each column, a recorded integer row \(u\)
and \(s>0\) satisfy \(uC=s e_1^{\mathsf T}\). The residues of raw targets
and those of all minima are disjoint modulo \(s\). This suffices to exclude
congruence without enumerating the quotient. Independent verification of
all 64 row identities, disjoint residue sets, 256 minimum energies and the
unimodular ambient basis took 0.571 seconds from saved certificates; no
selector was rerun. The certificates account for 67,108,864 raw comparisons
and 16,384 zero-target comparisons.
[All-column certificate](affine-orbit-diagnostic/all-columns64/RESULTS.md)

The inheritance argument consequently excludes every minimum from all
\(N^3\) column-anchor/single-or-pair cosets, counted with multiplicity, at
every dyadic degree \(N\ge64\). Signed rotation of a whole target does not
help, because both its anchor ideal and the full shell are rotation invariant.
Independent rotations of the two summands would define a different menu;
they are not excluded by this argument.

## Stronger ordinary reduction solves the same control

A separate posthoc baseline was frozen before running: one exact ordinary
Gram-LLL call with parameter \(99/100\), the same tie convention, and the
same 4,096-column/pair menu, with no orbit corrections and a 60-second cap.
It completed in 21.93 seconds. Five of its 64 columns already have squared
length four; the 4,032 signed pairs have minimum five. The saved basis is
unimodular and satisfies exact size reduction and the \(99/100\) Lovasz
conditions. Independent saved-basis multiplication and original-Gram
repricing confirm all five minimum columns.
[Frozen baseline and output](../../../code/research-audits/dyadic-single-row/no-descent-64/lll99-baseline/result.json)

Thus the degree-64 example is **not a demonstrated difficult instance for
ordinary reduction**. Stronger ordinary LLL succeeds faster than the tested
\(3/4\)-based correction menu. The counterexample and inheritance lemma
remain valid for that exact rule, whose initial reduction fixes its anchors
and targets; changing the reduction parameter changes the rule. The baseline
is explicitly posthoc and does not replace the earlier frozen outcome.
The block-boundary proof works for every fixed Lovasz parameter below one,
so this same \(99/100\)-LLL success also extends to every displayed degree.
Thus even the strengthened all-degrees separation remains specific to the
\(3/4\)-based candidate rule on presentations already solved by the stronger
ordinary reduction.

## Reproducibility limits

Independent read-only review found correct matrix orientation, exact tie
handling, original-energy checks and comparison against the identical raw
menu. The selector reads only \(G,J\); reference access occurs in the
comparison stage after saved output. Code inspection alone does not certify
external execution chronology.

The pilot freeze hashes its listed sources but omits some transitive helpers,
including the imported `box_union.py` identity routine. An interrupted pilot
worker would retain wall time and status but lose partial proposal counts.
Neither limitation changes the five completed records; future freezes and
timeout ledgers should close those gaps without rewriting the old archive.
