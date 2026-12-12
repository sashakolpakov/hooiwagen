The active existence construction replaces the large gluing quotient by the
ramified-prime filtration. The target remains worst-case exact SVP for the full
integral \((G,J)\) class in [Problem.lean](../formalization/Problem.lean).

The current [mathematical proof attempt](PRIMITIVE_COSET.md) sharpens the
required subroutine to bounded primitive-coset search with a separation promise.
A last-filtration-layer argument proves that this weaker subroutine would
still imply full exact SVP. Its quantum implementation remains unproved;
this new draft is being developed in mathematical prose before formalization.

The [binary normalization](BINARY_RAMIFIED_NORMALIZATION.md) now replaces
the naive powers below by exact unit-equivalent generators with at most
\(\log_2n\) factors. It preserves every affine shell, including on
nonfree inputs, and controls the added metric distortion by
\(2^{O((\log n)^2)}\). The related
[odd-dual construction](ODD_DUAL_CERTIFICATES.md) gives a verifiable
lower-certificate search. A bounded generator closes all layers of the
norm-97 test input with at most 451 covectors in a layer. The
[nonfree trace calculation](ODD_DUAL_BOUNDARY.md) additionally shows why
affine energy congruences must be included when rounding the bound.
A metric deformation gives a genuine gap after this rounding, so that
single quadratic cone is insufficient. The uniform primitive decoder
is still unconstructed.

Put

\[
n=2^k,\qquad \pi=1-\zeta,\qquad \Pi=I-J.
\]

The cyclotomic ramification identities give

\[
\pi^nR_k=2R_k,\qquad R_k/(\pi)\simeq\mathbb F_2,
\qquad L/\pi L\simeq\mathbb F_2^r.
\tag{1}
\]

For the matrix presentation, irreducibility of \(t^n+1\) over \(\mathbb Q\) gives
\(\chi_J(t)=(t^n+1)^r\), hence \(\det(I-J)=2^r\).
Also \((I-J)(I+J+\cdots+J^{n-1})=2I\), so the cokernel of \(I-J\) is killed by two.
It therefore has exactly the stated \(r\)-dimensional \(\mathbb F_2\) structure.
The divisibility \(\Pi^n\mathbb Z^D\subseteq2\mathbb Z^D\), together with their
equal indices \(2^{rn}\), proves the equality in (1).

Choose representatives \(\delta_q\), \(q\in\mathbb F_2^r\), with \(\delta_0=0\).
Every shortest nonzero \(v\in L\) lies outside \(2L\): otherwise \(v=2w\)
with \(0<\|w\|^2=\|v\|^2/4\).
Consequently

\[
v\in\pi^jL\setminus\pi^{j+1}L
\quad\text{for some }0\le j<n,
\]

\[
v\in\pi^j(\delta_q+\pi L)
\quad\text{for some }q\ne0.
\]

It follows that

\[
\boxed{\quad
\lambda_1(L)^2=
\min_{\substack{0\le j<n\\0\ne q\in\mathbb F_2^r}}
\ \min_{z\in L}\|\pi^j(\delta_q+\pi z)\|^2.
\quad}
\tag{2}
\]

This is an exact reduction to **\(n(2^r-1)\)** affine-coset optimizations, preserving
ring rank and the entire metric. It does not invoke an orthogonal coordinate split.
In an integer basis the objective in each call is

\[
(\delta_q+\Pi z)^{\mathsf T}G_j(\delta_q+\Pi z),\qquad
G_j=(\Pi^j)^{\mathsf T}G\Pi^j.
\tag{3}
\]

Since \(\Pi\) commutes with \(J\), each \(G_j\) is again positive definite,
integral, and \(J\)-invariant. Matrix powers with \(j<n\), the transformed metrics,
and Hermite/Smith representatives have polynomial binary description lengths in
the original input. The number of calls is polynomial for fixed \(r\).

An exact affine-coset solver would give the algorithm

```text
RamifiedSVP(G,J):
    Pi := I-J
    enumerate the nonzero representatives delta_q of Z^D / Pi Z^D
    candidates := []
    for j = 0,...,n-1:
        Gj := transpose(Pi^j) * G * Pi^j
        for q != 0:
            z := ExactAffineCosetMinimum(Gj,J,delta_q)
            append Pi^j * (delta_q + Pi*z) to candidates
    return a candidate of minimum exact G-energy
```

The correctness reduction is not a quasipolynomial implementation of
`ExactAffineCosetMinimum`. That specific primitive remains unconstructed.

There is a useful bounded-error composition property. Decode every quantum output
as an integer \(z\); the displayed affine formula then always gives a feasible
nonzero vector. Fix a shell containing a globally shortest vector. If its call is
optimal with probability at least \(2/3\), the minimum over **all** returned
candidates is globally shortest with probability at least \(2/3\), regardless of
the other calls' outcomes. A union bound over all calls is unnecessary.
The deterministic implication is checked as `best_from_one_optimal` in
[Ramified.lean](../formalization/Ramified.lean). The probability and quantum circuit models
are not formalized by that theorem.

Formal scope:

- [Ramified.lean](../formalization/Ramified.lean) proves the dyadic noncommutative-ring identity
  \((1-J)^{2^k}=1+J^{2^k}+2U\), injectivity of \(1-J\) for torsion-free inputs,
  the covering by adjacent filtration layers, and correctness from explicit
  affine-coset minimizers. The finite representative and minimization hypotheses
  appear in the theorem signature; no runtime is assigned to them.
- [RamifiedProblem.lean](../formalization/RamifiedProblem.lean) instantiates the energy,
  cyclotomic action, divisibility and injectivity facts for the original full
  \((G,J)\) target, and connects the reduction's conclusion to its exact-SVP predicate.
- The Lean divisibility proof needs only \(\pi^nL\subseteq2L\), not the full equality.
  The universal quotient cardinality \(2^r\), construction and size analysis of the
  representatives, and the quantum runtime have not yet been formalized.

Exact computational checks in
[ramified_filtration.py](../code/experiments/ramified_filtration.py) cover 20 Gram inputs
of dimensions up to eight with \(G=I+B^{\mathsf T}B\). The bound
\(x^{\mathsf T}Gx\ge\|x\|^2\) makes enumeration below a coordinate-unit upper bound
globally complete for each input. All cases agree with (2), and 6,651 separate
integer division/membership checks pass. Results are retained in
[ramified_filtration.json](../code/experiments/ramified_filtration.json).

For the quantum part, one candidate is a reduction of the special affine-coset
problems (3) to extrapolated dihedral coset states. The published
[Bai–Jangir–Kirshanova–Ngo–Youmans algorithm](https://eprint.iacr.org/2025/1046)
supplies a quasipolynomial EDCP solver in its stated parameter regime; it does not
supply this lattice-to-state reduction. In particular, its sample demand,
modulus size, state error, and the exact-SVP witness reconstruction must all be
proved compatible. The connection is a research direction, not an imported theorem.

The checked [scalar-sector calculation](QUANTUM_ROUTE.md) identifies the exact
orbit-convolution law that an orientation-removing state construction must
handle before ordinary EDCP can apply.

The related scalar-extension construction and its exact SVP recovery maps are in
[SCALAR_TOWERS.md](SCALAR_TOWERS.md).

The universal quasipolynomial quantum algorithm remains the active target.

The [arithmetic preprocessing branch](ARITHMETIC_ROUTE.md) gives exact descent
when the integral point set and metric visibly decompose into identical blocks.
Its proposed extension from primitive coset tails to global units is
[disproved](DYADIC_COUNTEREXAMPLE.md).
The [prime-17 scalar rule](PRIME17_DESCENT.md) supplies a further exact
preprocessing step without restricting primitive tails to global units.

The [coherent phase-state tower](PHASE_TOWER.md) now supplies a concrete quantum
scalar-extension operation with controlled copy consumption. A factory for its
initial hidden-optimum samples, or a full affine-coset optimizer, remains missing.
