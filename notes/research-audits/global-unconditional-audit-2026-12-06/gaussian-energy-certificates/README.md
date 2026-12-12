# Acquired exact certificates above the determinant floor

The single frozen run **passed in 0.1446 seconds**, including startup and
independent checking. From the Gaussian graph `y=(1+4i)x+16k`, the compiler
acquired a complete proof excluding every nonzero vector below energy 18,
then acquired and verified an energy 18 witness. The main advance is the
optimality proof: that upper witness is already a public basis column.
No hidden shortest vector or supplied lower certificate was an input.

The applicable Smith/orbit determinant floor is 2, including energy-grid
rounding. The weaker two-energy relaxation accepts energy 4. Correlation
identities and exact global Gaussian divisibility close this actual marked
lattice example. This is a fixed Gaussian PID construction with cost
polynomial in numerical energy; it does not settle the unrestricted
quasipolynomial SVP goal.

## What was acquired

[solver.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/solver.py) takes a Gaussian row, an even modulus and an integer
cap. It derives integer quadratic polynomials
`S=|x|²`, `T=|y|²`, `R=Re(y*conj(x))`, `I=Im(y*conj(x))` directly from the
four original integer lattice coordinates. It checks their congruences,
the quartic identity `ST=R²+I²`, and the cubic identity `Sy=(R+iI)x`.
There is no assumed integrality of otherwise real covariance variables.

At each acquired energy/correlation level, Gaussian Euclidean arithmetic
computes

    g = (S*Q) / gcd(R+iI-S*h, S*Q).

The stored Bezout identity proves that every original first coordinate in
that level is divisible by `g`. A generator norm greater than `S` rejects
the whole level. Otherwise `(g,(R+iI)g/S)` is an integral graph word of
energy at most the level's energy; the compiler verifies it directly.
It need not factor the proposed covariance exactly, solve a norm equation,
or enumerate physical vectors. The axis `S=0` has its own exact `Q²` bound.
[The theorem and proof language](THEOREM.md) give the full argument and
credit the existing integral/Hermitian covariance formulations.

The certificate representation has shared polynomial identities, complete
integer-interval covers, and Euclidean leaves. It is not a claimed flat
Sherali–Adams certificate or a scalar SOS circuit of a stated degree.
On the main example `S=T`, ordinary squared-norm inequalities also yield the
correlation intervals. The quartic identity is valid, but this example is
not a separation from every quadratic method supplemented by arithmetic.

## Frozen outcomes and costs

| Input and cap | Result | Energy contexts | Correlation pairs | Gaussian divisions | Construction seconds |
|---|---|---:|---:|---:|---:|
| `h=1+4i, Q=16, B=17` | Complete exclusion | 170 | 3 | 7 | 0.001583 |
| Same graph, `B=18` | Witness of energy 18 | 36 | 1 | 1 | 0.000446 |
| `h=1+2i, Q=8, B=5` | Complete exclusion | 20 | 0 | 0 | 0.000338 |
| Same graph, `B=6` | Witness of energy 6 | 12 | 1 | 1 | 0.000326 |
| `h=0, Q=2, B=4` | Pure-axis witness of energy 4 | 4 | 0 | 0 | 0.000155 |
| Odd modulus `Q=3` | Invalid input, retained | 0 | 0 | 0 | 0.000006 |

The pure-axis row is a feasibility control, not a claim that its witness is
shortest. The Q8 example already admits a simpler positive integral-valued
quadratic minorant: `(S+3T)/16` is a positive integer, giving energy at least
`16/3`, which rounds to 6. That control is distinct from the main proof.

For the main cap 17, 166 of the 170 energy contexts fail the norm congruence.
The four remaining pairs are `(2,2),(4,4),(6,6),(8,8)`. The first and third
have empty imaginary-correlation intervals. The remaining three complete
correlation leaves are

| `S,T` | `R,I` | Acquired generator norm | Reason for rejection |
|---|---|---:|---|
| `4,4` | `4,0` | 16 | Greater than `S=4` |
| `8,8` | `-8,0` | 64 | Greater than `S=8` |
| `8,8` | `8,0` | 16 | Greater than `S=8` |

These levels and divisors were computed by the common constructor. They
were not supplied as a hand-written branch list. The boundary query returned
`x=1`, `y=1+4i`, `k=0`, or original-basis coordinates `(1,0,0,0)`.

Main-case preparation took 0.000393 seconds, included in its construction
time. It used 118 recorded polynomial term products and seven Euclidean
division steps. Eight correlation interval lists contain seven total
integer values, including values in contexts whose other interval is empty;
these lists are stored in the proof and their creation is included in time.
Across the panel, twelve lists contain eleven values. Interval generation
is not conflated with the separately counted correlation-pair attempts.
The largest observed integer had 15 bits. Instrumentation is not a count
of every machine or bit operation.

The main proof serializes to 15,424 bytes with the recorded standard JSON
encoding; all six raw result rows occupy 32,484 bytes. Total case construction
was 0.002854 seconds. The independent checker process took 0.07020 seconds
including startup; its own measured checking/reference work took 0.007581
seconds. The worker took 0.07702 seconds and the aggregate parent process
0.14461 seconds. These are single classical timings on Python 3.14.6, not
quantum timings or an asymptotic performance estimate.

## Independent validation and preserved records

[check_independent.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/check_independent.py) imports no constructor. It binds
every returned input to the frozen panel, reconstructs thirteen integer
polynomials per valid case, and checks six identities, the Gram, marking,
energy content and all 36 two-by-two minors. It verifies complete level
coverage, every Euclidean chain and Bezout identity, generated witnesses in
the original Gram, and the reported energy/correlation/division counts.

Only after those checks, it enumerates the fixed small physical box
`[-4,4]^4` through energy 18. All 6,561 points were examined. The only nonzero
graph words through that cap are eight signed vectors of energy 18. This
reference enumeration contributes to the aggregate time and does not supply
the constructor's lower proof. Corrupt coverage, a changed polynomial
coefficient and a changed Bezout coefficient are all rejected; the original
artifacts are unchanged.

All six expected statuses matched, all independent checks passed, and the
30-second cap was not reached. No cases were replaced and no benchmark was
rerun. The per-case work cap was not exercised. It returns incomplete rather
than an exclusion if reached; the hard process cap likewise makes no new
exclusion claim from unfinished work.

[Protocol](PROTOCOL.md), [fixed panel](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/panel.json), [eight frozen hashes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/freeze.json),
[raw results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/run/results.jsonl), [run summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/run/summary.json),
[independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/independent_results.json), and [process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/process.json)
are preserved. All eight source/input hashes were rechecked after execution.
The one-shot runner refuses to replace the recorded run.

The conservative acquisition bound is
`O(B²(1+B/Q)²)` candidate arithmetic, with polynomial-bit Gaussian gcd costs.
The main scope limits are numerical-threshold dependence and the fixed
Gaussian PID. Growing cyclotomic degree introduces many more Hermitian
coordinates and global ideal-factorization constraints; this implementation
does not silently substitute its Gaussian extraction there.
