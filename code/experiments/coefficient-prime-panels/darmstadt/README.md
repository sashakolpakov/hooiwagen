# Darmstadt ideal challenge comparisons

The [submission registry](submissions/INDEX.md) tracks signed entries by input, seed and method. Its [import and verification commands](submissions/README.md) rebuild the database and manual form package.

The official inputs use the coefficient norm. A signed count includes each vector and its negative. The original comparison used fplll 5.5.0 and ran the trials serially on an Apple M5 shared with other programs. Small wall-time differences are sensitive to system load.

Read the signed coefficient vectors with `gzip -dc shortest-vectors.json.gz`. The download contains 624 signed words across eight small official instances, the official rank-64 instance and D8. For a fresh complete-ball run, `count_panel.py --vectors FILE` saves the sorted vectors through the requested radius. [Download the verified shortest-vector coordinates](shortest-vectors.json.gz)

## Complete counts at the same radius

Each cell gives median wall seconds and the number of explicit shortest vectors returned out of the independently checked total. The official rank-16 and rank-32 rows start from the original seed-zero HNF. All three methods pay for basis reduction and original-coordinate verification. Both counters receive the same inclusive squared cap. The fplll command `-a svp -m proved` receives the basis alone. [Per-trial results, exact counts and digests](full-shell-results.json)

| Input | Squared cap | fplll proved SVP | fplll complete count | Hooiwagen complete count |
|---|---:|---:|---:|---:|
| Official rank 16 | 1,711,513 | 0.323 s, 1/32 | 0.337 s, 32/32 | 0.276 s, 32/32 |
| Official rank 32 | 2,854,632 | 0.399 s, 1/64 | 0.428 s, 64/64 | 0.330 s, 64/64 |
| D8 tie control | 2 | 0.320 s, 1/112 | 0.310 s, 112/112 | 0.245 s, 112/112 |

A separate cold replay from official HNFs gave neither method a cap. Median wall time for fplll’s one proved word and Hooiwagen’s full shell was 0.355 s and 0.296 s at rank 16, and 0.398 s and 0.360 s at rank 32. The shell method acquired its radius from the best reduced row.

In the shared-cap table each of the three methods runs first once. The two complete-ball kernels return counts by squared norm, antipodal pairs and a digest of the sorted original vectors. The C++ fplll adapter uses unpruned enumeration, a checked radius allowance for floating-point error and exact integer evaluation. [Comparison driver](count_panel.py) · [fplll adapter](fplll_ball.cpp) · [Integer search](closed_ball.cpp)

D8 consists of integer vectors with even coordinate sum. The complete counters both use a common factor of eight in their search coordinates and check the unscaled outputs. Squared norm 2 gives four sign choices on each pair of coordinates, hence 112 words, or 56 antipodal pairs. Negacyclic rotation of any one returned vector gives 16 signed words in one of the seven orbits. At squared norm 4 there are 16 signed coordinate doubles and 1,120 signed four-coordinate words. Both counters returned the resulting nonzero ball counts of 0, 112 and 1,248 at caps 1, 2 and 4.

### Rank 64

Both rank-64 methods start with the same verified reduced basis and public candidate. Times exclude that initial shared reduction. At the first squared norm 4,906,283 the project certified **128/128 signed shortest vectors in 179.16 s wall** (123.38 s CPU), including fitting its width-40 search form and checking the original words. The completed search visited 3,247,613,667 nodes and 96 leaves. They form a single signed rotation orbit of the public candidate. Either method can generate that orbit immediately. The measured shell search certifies that it is exhaustive.

The direct fplll count used 2.310 s on a basis search. BKZ-40 won by the predeclared score below. It certified the nonzero ball at squared cap 2,800,000 was empty in a further 16.008 s (518,620,314 nodes). At cap 4,906,283 the separate 600-second trial timed out at 600.006 s. That trial had no progress stream. A separate instrumented trial on the same basis timed out at 60.007 s. It emitted three distinct sign pairs at 0.875, 7.643 and 40.521 s from adapter startup. All six observed signed vectors passed the original HNF check. The archival one-vector fplll command ran to a separate 240-second limit. [Complete-count trials](full-shell-results.json) · [One-vector trial](public-svp-results.json)

The hybrid run also gave fplll the project's orbit inequality. It fit and verified a width-40 profile, selected the 1:2 mixture out of six ellipsoids, and gave fplll the lifted BKZ-40 basis. Its native traversal sought representatives for expansion under signed rotations. The 300.016 s timeout included 3.047 s of setup. No projected-word callback occurred before the stop. The public candidate was available throughout.

PARI/GP 2.17.4 received the same verified rank-64 reduced basis and an inclusive cap in a separate 30-minute trial. It reached enumeration and returned neither a count nor coordinates in 1,800.21 s process wall, with 117.79 s CPU. The 179.16 s project trial used 123.38 s CPU. The measurements establish which run finished by its wall deadline. [PARI input, output contract and replay](benchmarks/pari64.md)

In a separate published one-vector experiment, Narisada et al. report 17 s for their rotation-based Gauss sieve at rank 64 and conductor 128 on a 3 GHz Intel Core i5, using their own experimental inputs. [Narisada et al., §5 and Table 1](https://globals.ieice.org/en_transactions/fundamentals/10.1587/transfun.2020CIP0014/_pdf#page=9)

## Official rank 128

At rank 54, conductor 81, seed eight, stock BGJ1 attained squared length 3,612,681 in 1.19 CPU seconds from that input. Stock fplll in proved mode certified the minimum in 50.87 CPU seconds including input generation. Counting the seven preceding seeds gives 12.06 CPU seconds to the witness and 349.92 to its proof. The listed seed-zero SVP vector has rounded length 1,937 and the seed-eight vector rounds to 1,901. [Organizer’s SVP standings](https://www.latticechallenge.org/ideallattice-challenge/svphalloffame.php)

At rank 60, conductor 61, the blind search certified both signs at 4,363,319 in 23.65 producer CPU seconds. Christopher Smith’s shortest listed vector on this input has squared length 4,434,614. Multiplication by the field root 26 times takes it to a shortest vector. At rank 256, conductor 512, seed zero the attained 299,135,891 improves Niharika Gauraha’s 601,161,490 by 50.24% in squared length. [Original rank-256 words and timed controls](benchmarks/rank256-cold/README.md) [Dated public vectors and exact replays](benchmarks/standings/README.md) · [Complete low-rank shells](benchmarks/non-dyadic/README.md)

At conductor 256, seed zero, Xixuan Deng’s April 2023 submission has squared length 14,303,762. A degree-32 class test for 49 possible odd prime-ideal norms below 257² gives the original-ideal lower bound 1,237,532. The published replay gives a squared lower bound of **2,200,001**. The latest independently checked lower bound is **2,304,501**. [Exact physical replay](benchmarks/rank128-window/README.md) A separately verified 2013 SVP submission by Ishiguro, Kiyomoto, Miyake and Takagi gives the upper bound **8,757,825**. The proper ideal generated by Deng’s word has exactly 256 shortest vectors, all signed rotations. They remain the entire shortest shell after the principal ideal is enlarged fourfold by integral half-sums of the rotations. In two 20-minute searches of the full ideal the generic basis reached only zero in 212,156,416 nodes. The basis retaining 41 known rotations returned 98 signed rotations in 229,142,528 nodes. Neither traversal completed. [Rank-128 original and sublattice comparisons](benchmarks/rank128.md)

## Rank-256 cofactor lower bound

On the official seed-zero rank-256 HNF, the real-profile lower bound and packing upper bound give **[1,440,001, 31,197,725]**. At least 129 distinct signed rotation orbits have squared length at most 31,238,506. [Integrated packing proof and reproduction](benchmarks/cumulative-packing/README.md) The [profile exclusion](benchmarks/profiles/README.md) uses the following arithmetic bound. Let \(I\) be the challenge ideal of prime index \(P\). Every nonzero word \(x\in I\) gives an integral cofactor ideal \(A=(x)/I\) with \(q(x)^{128}\ge P N(A)\). The dyadic prime is principal, and the smallest odd prime-ideal norm is 7,681. Below \(7{,}681^2\), the odd part of any cofactor has at most one prime factor counted with multiplicity. Norming the principal product \(IA\) to the degree-32 and degree-16 subfields gives two necessary class equations. The first 4,294 norms leave four root exponents over \(p=17{,}049{,}089\), namely 99, 227, 355 and 483. The replay obtains the exponents and primitive root from the class computation. [Class equations and order certificates](verify.gp) · [Original 285.24 s screen](rank256.json)

Put \(z=\zeta_{512}^2\) and work in the degree-64 subfield of \(\mathbb Q(z)\) fixed by \(z\mapsto-z^{-1}\). Exponents differing by 256 induce the same place there. Let \(J\) be the product of the challenge and candidate places in this field. If \(J=(g)\), the fractional ideal \(U=J/\overline J\) contains \(g/\overline g\) of normalized trace squared length one. For the two distinct contractions the verifier checks the full basis of \(U\) and enumerates its closed unit ball by rational LDL decomposition. The two trees visited 20,021 and 26,323 prefixes and returned only zero. All four orientations are therefore excluded, including after multiplication by a power of the dyadic prime. A further class scan rejects all 691 candidate norms in \((17{,}049{,}089,20{,}000{,}000]\). An independent sieve checks the candidate inventory of each scan. [Full replay and counts](rank256-extension.json) · [Exact ball verifier](cofactor_unit_ball.py)

For the basis check, clear denominators by \(D=Pp\). In the integral basis \(1,z^j+(-1)^jz^{-j}\) for \(1\le j\le63\), the ambient Gram is \(\operatorname{diag}(1,2,\ldots,2)\). At each prime dividing \(D\), membership in \(DU\) requires support only at the conjugate place modulo the prime and vanishing modulo its square at the selected place. The verifier checks both conditions by evaluation, using Hensel lifting for the second. It divides the resulting Gram by \(D^2\) exactly and checks determinant \(2^{63}\). Since \(U\) has ideal norm one, that determinant proves the proposed rows span the whole fractional ideal. [Basis for 99 and 355](basis-99.json.gz) · [Basis for 227 and 483](basis-227.json.gz)

The original flatter basis proposals took 13.33 and 14.49 s, respectively. The original continuation alone took 74.61 s. To replay with the recorded bases, install PARI/GP and python-flint and run the command below on the extracted official file. It reruns both class scans, verifies the bases, and enumerates both balls. The fresh public replay took 432.613 s for the initial screen, 12.031 s for the two stored bases and their unit balls, and 98.116 s for the continuation, or 542.759 s in total on the shared arm64 host (PARI/GP 2.17.4, Python 3.14.6, python-flint 0.9.0). The search for a shortest rank-256 word remains open. [Official rank-256 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim256.zip) · [Replay driver](cofactor_extension.py)

```sh
python3 cofactor_extension.py /path/to/ideallatticedim256index512seed0.txt --rows /tmp/rank256-class-rows.txt
```

The default command above reproduces the certificate through cofactor norm 20,000,000. Starting from that certificate, the adjacent interval \((20{,}000{,}000,25{,}000{,}000]\) contains 1,147 possible odd prime-ideal norms, all split primes. The degree-32 class test excluded 1,144. For each of the remaining primes (20,144,129, 21,225,473 and 22,547,969), eight top orientations passed in degree 32 and sixteen passed in degree 16. The two sets were disjoint at each prime. No degree-64 search was needed. Since \(25{,}000{,}000<7{,}681^2\), the earlier exclusion of purely dyadic cofactors and the complete odd-prime inventory give \(N(A)\ge25{,}000{,}001\). The resulting squared minimum bound is \(\lceil(25{,}000{,}001P)^{1/128}\rceil=1{,}197{,}304\). [Incremental result and orientation counts](rank256-window-25m.json)

To verify just this additional interval, use the official file, Python 3 and PARI/GP. The original incremental run took 198.65 s for the class scan and 199.08 s through verification on the shared arm64 host. The public replay took 270.73 s for the class scan and 271.39 s through verification, and matched the original transcript byte for byte. Both timings exclude the earlier certificate. The command checks the prime-power inventory by sieving and recomputes the orientation intersections from the certified class labels.

```sh
python3 cofactor_extension.py /path/to/ideallatticedim256index512seed0.txt --from-20m --rows /tmp/rank256-class-20m-25m.txt
```

The scan through 35,000,000 checked another 2,256 possible odd prime-ideal norms. The first stage verified 1,577 consecutive entries in 2,400.255 seconds before its wall limit. The continuation resumed strictly after its last checked norm, 31,965,697, and completed the remaining 679 entries in 1,330.643 seconds. At 27,934,721 and 33,848,833 the two class tests allowed disjoint sets of eight and sixteen orientations. All other entries failed the first test. Thus $N(A)\ge35{,}000{,}001$ and $q(x)\ge1{,}200{,}456$. The stored transcript records both phases and the independent candidate-inventory check. [Class-window results and replay](benchmarks/class-window.md)

## Rank-256 enumeration bounds

At the Blichfeldt cap of 33,499,932 used for the timed searches, the following bounds apply to an ordinary Fincke–Pohst enumeration of the entire closed ball on the official ideal. The output includes zero, both signs and every boundary tie. The node count also includes the root and every feasible partial assignment, including those without a completion. The two bases span the same lattice and give different estimates for the same output. [Recorded bounds, Gram–Schmidt data and basis digests](rank256-triangular.json)

| Stored row basis | Upper bound on number of vectors | Upper bound on total nodes | Time to certify both bounds |
|---|---:|---:|---:|
| [Official HNF, block-40 run](hnf-bkz40.fplll.gz) | < 2⁴⁹⁰ | < 2⁴⁹⁷ | 12.8853 s |
| [Huiwen Jia rotations, block-24 run](jia-bkz24.fplll.gz) | < 2⁵⁶⁰ | < 2⁵⁶⁷ | 14.8986 s |

Both basis archives contain project-computed integer matrices. The block-40 run stopped at its time limit and the block-24 run at its loop limit. The verifier authenticates the official HNF and proves that each stored basis spans its lattice by checking every row congruence and the determinant. Interval Cholesky decomposition gives lower bounds on squared Gram–Schmidt lengths. At each depth, the verifier uses them to bound the number of feasible suffixes by a product of one-dimensional Gaussian sums. The timings cover this arithmetic on the stored bases and exclude their preparation, helper compilation and interpreter startup. A fresh replay, which also rechecks the packing cap, reproduced every mathematical field in 27.9488 and 29.2260 s respectively (FLINT 3.6.0, python-flint 0.9.0, arm64). These are certificate timings. The timed partial traversal below counts visited nodes separately. [Darmstadt’s submissions, including Jia’s 2021 word](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php) · [Proof of the enumeration bound](../../../../notes/DUAL_TRIANGULAR_SHELL_COST.md)

From this directory, install FLINT 3 with its C headers and python-flint, then run the following commands on a platform with 64-bit C `long`. The verifier prints one JSON record per basis in a single object. [Verifier](triangular_bound.py) · [Cholesky helper](triangular_cholesky.c)

```sh
curl -fsSL https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim256.zip -o /tmp/ideallatticedim256.zip
unzip -p /tmp/ideallatticedim256.zip ideallatticedim256index512seed0.txt > /tmp/darmstadt-256.txt
cc -std=c11 -O2 triangular_cholesky.c $(pkg-config --cflags --libs flint) -o /tmp/triangular-cholesky
python3 triangular_bound.py /tmp/darmstadt-256.txt /tmp/triangular-cholesky > /tmp/rank256-triangular.json
```

### A tighter packing cap

The earlier finite spherical-code bound gives **31,360,003** for the original ideal. With $s=1192617/3125000$, the degree-31 rational test polynomial bounds the size of the spherical code by $A=14520436246816290359246515$. Averaging the number of lattice points in a translated ball and projecting them radially onto its sphere gives $\mu\le 2(1-s)(128!AP)^{1/128}/\pi$. Its right-hand side lies strictly between 31,360,003 and 31,360,004. The reference and *Small Carries* give the polynomial and proof. Relative to the exact squared determinant slope of the ideal, the new radius factor is between 29 and 30. On this smaller ball the HNF-derived basis gives fewer than **2⁴⁹⁰ nodes and 2⁴⁸³ full vectors**; the Jia-derived basis gives fewer than **2⁵⁶¹ nodes and 2⁵⁵⁴ vectors**. [Packing verifier](benchmarks/packing_bound.py) · [Classical spherical-code bound](https://arxiv.org/abs/1212.5966) · [Smaller-ball records](rank256-spherical-triangular.json)

### Rotation tests on the full ideal

On the same authenticated block-40 basis and at squared cap **31,360,003**, the ordinary exact Gram–Schmidt tree has a certified ceiling below $2^{490}$ nodes. Covering one representative of every rotation orbit gives a ceiling below **$2^{448}$ nodes**. The corresponding leaf ceilings are $2^{483}$ and $2^{441}$. These are bounds on exact tree sizes. The executable rounds its descriptor outwards and records the nodes it actually visits. [Ordinary tree certificate](rank256-spherical-triangular.json) · [Rotation weights and certificate](benchmarks/rotation-cost.json) · [Verification code](benchmarks/rotation_cost.py)

Let $v_j$ be the physical orthonormal Gram–Schmidt directions. Under the unitary negacyclic Fourier transform the 256 signed shifts act diagonally. Averaging $\sum_j w_j\langle z,v_j\rangle^2$ over these shifts cancels the cross-frequency terms. The verifier checks $\sum_j w_j |\widehat v_j(k)|^2\le1$ for every odd frequency $k$ using outward-rounded trigonometric and Gram–Schmidt enclosures. Each word of squared length at most the cap has a shift satisfying the weighted bound. Integer leaves are repriced in the original Euclidean norm and their rotations restored. The optional numerical optimizer proposes the weights; the integer column sums and interval theta products verify the stored weights independently. [Fourier enclosure](benchmarks/rotation_suffix.py)

A second version bounds the squared projection onto the last 148 directions by **20,254,542** for some shift of each word through the cap. A positive combination of this projection and the full squared norm gives a ceiling below $2^{460}$ nodes. On the solved official rank-16 control the projection test reached 26 signed shortest words directly and recovered all 32 after rotation.

At depth three we could compare complete counts on the same basis. The ordinary integer tree admitted **19,413,174** coefficient suffixes up to sign, including zero. The projection admitted **10,076,721** and the fitted weights **9,679,620**. The respective CPU times were 8.11, 4.16 and 3.85 seconds. These are partial coefficient assignments; deeper levels decide whether any extend to a short original word. [Exact node and timing records](benchmarks/rotation-results.json)

A lower bound explains why a faster implementation of this same tree is insufficient. On the block-40 basis at depth 112, **more than 2³³⁷ sign classes** pass both the fitted and ordinary quadratic bounds. Even allowing any single rotation-weighted diagonal bound with trace at most 256 leaves more than 2³¹² classes at depth 128. For a projected lattice of rank $d$ and covolume $D$ in the norm dominating the tested scores, Poisson summation gives a Gaussian mass of at least $(\pi/a)^{d/2}/D$ and a Gaussian mean squared norm of at most $d/(2a)$. Multiplying each Gaussian term by $1-\|v\|^2/B$ and taking $a=(d+2)/(2B)$ bounds the number of sign classes through $B$ below by $(2\pi B/(d+2))^{d/2}/((d+2)D)$. The verifier obtains $D$ from the initial basis rows' exact Gram determinant. A different basis, a bound on the cost to complete a suffix, or counting many suffixes together can change the search. [Reproducible prefix determinants](benchmarks/enumeration_floor.py) · [Counts on three measured bases](benchmarks/enumeration-floors.json)

From the Darmstadt reproduction directory, set up the official HNF and the three compiled helpers as in the enumeration and comparison commands on this page. The optional prefix comparison counts all accepted coefficient suffixes at depth three. A full-ideal traversal can verify a complete ball only if its tree finishes.

    python3 benchmarks/rotation_cost.py "$I" /tmp/bounded-form /tmp/triangular-cholesky --prefix-kernel /tmp/bounded-tree
    python3 benchmarks/bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --cap 31360003 --seconds 3600 --orbit-suffix
    python3 benchmarks/bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --cap 31360003 --seconds 3600 --orbit-weights benchmarks/rotation-cost.json

### Independent rank-256 comparisons

Both counting methods received the official full ideal, the same stored HNF-derived block-40 basis and squared cap 33,499,932. The word-search methods received that basis and were asked for a short vector. All returned integer coordinates were repriced in the original coefficient metric. Wall times and CPU times are distinct on this shared arm64 host. An interrupted counter can leave many points unseen.

| Task on the full challenge ideal | Method | Result | Search budget or time |
|---|---|---|---|
| Count the closed ball | Hooiwagen, outward-rounded integral tree | 90,894,336 visited nodes; only zero reached | 1,200.01 s in kernel; 26.30 s CPU last observed |
| Count or fill the stock of 512 sign pairs | PARI/GP 2.17.4, integer Gram, qfminim flag 2 | No count or vector returned | 1,200.11 s process wall; 64.32 s CPU |
| Count or fill the stock of 512 sign pairs | PARI/GP 2.17.4, 256-bit binary-real Gram, qfminim flag 2 | Reached enumeration; no result at cutoff | 1,200.13 s process wall; 58.59 s CPU |
| Find one short word | NTL 11.6.0, BKZ-32 | Best squared norm 1,086,260,965 | 900.12 s process wall; 34.23 s CPU |
| Find one short word | Voulgaris’s GaussSieve, single thread | Best squared norm 1,641,452,310, already an input row | 840.29 s sieve loop; 860.53 s process wall; 30.22 s CPU |

The earlier width-512 project beam achieved 1,159,612,569 from this same basis in 2.92 seconds of search. NTL eventually found a shorter word. The two measurements come from different runs and host loads. The two December 15 public submissions by Niharika Gauraha have squared norms **601,161,490** and **655,135,883**. The 2021 Huiwen Jia submission used to form the other stored basis has squared norm **731,054,363**. The replay locates all three entries by author, date and displayed length, checks the digests of their integer coordinates and verifies each against the official HNF. [Public leaderboard](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php) · [Word and index verifier](benchmarks/public_words.py) · [Tree results](benchmarks/tree-results.json) · [PARI and NTL records](benchmarks/external-results.json) · [GaussSieve run and port](benchmarks/gauss.md)

Let $x,y$ be Gauraha’s two words, in increasing order of length. The rank-256 lattices spanned by their signed rotations, $xR$ and $yR$, have coprime indices in the original ideal. Each index is computed as the absolute resultant with $X^{256}+1$ divided by the challenge index. Their sum is therefore the full ideal. In a complete search of $xR$ through the squared norm of $x$, the project counter visited 192,504 nodes and certified all 512 signed rotations as the shortest shell. For $yR$ it visited 1,404,874 nodes and again certified 512/512. Every nonzero word through the new packing cap must mix the two generators. [Signed counts, hashes and timing boundaries](benchmarks/tree-results.json)

The matched PARI trials used the same generators, coefficient metric and closed squared radii. PARI received the complete 256-by-256 Gram matrix in 256-bit binary-real representation. Every input entry round-tripped to the exact integer. The stock of 513 sign pairs exceeded the returned 256 in each run. We reconstructed both signs and compared the sorted physical vectors with the exact project shell. The table includes basis and Gram preparation, solver process time and coordinate verification; downloads and tool installation precede both trials.

A serial repeat charged CPU from process startup through signed output verification, including driver and child processes. The order was reversed for the second generator. Times in seconds on a shared Apple M5, one run per method and input. Both signed-set digests agreed.

| Squared cap | Signed vectors from each | Hooiwagen CPU / wall | PARI CPU / wall | CPU speedup |
|---:|---:|---:|---:|---:|
| 601,161,490 | 512/512 | 1.085 / 3.258 | 4.943 / 15.519 | 4.56× |
| 655,135,883 | 512/512 | 1.202 / 2.351 | 10.910 / 30.560 | 9.08× |

Compiling both Hooiwagen tools took 1.843 CPU seconds once. [All-process timing, commands and output hashes](benchmarks/principal-timing.json) The two project words at 467,271,775 and 531,445,611 also give complete second shells in their respective principal ideals. In serial runs from the supplied words, Hooiwagen certified all 1,024 signed vectors per input in 1.52 and 3.33 CPU seconds. Stock fplll recovered the same vectors in 5.46 and 5.75 CPU seconds. [Two-shell verification and timing scope](benchmarks/rank256-record-shell/README.md)

In the earlier wall-time series the second PARI run received a 1,200-second allowance after a separate 180-second pilot expired. Passing these same two matrices to PARI as literal integers used the 1,200-second limit on each without returning a count (66.83 and 70.28 CPU seconds). Both representations describe exactly the same supplied form. PARI uses different numerical routines depending on representation. Its returned words pass exact verification; the complete integer enumeration establishes the two shell sizes. [PARI procedure](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Linear_algebra__Vectors__matrices_and_sets.html#qfminim) · [Timing and signed-set hashes](benchmarks/external-results.json)

A further test enlarged the first principal ideal within the challenge ideal. The complete part of its index supported at 2 has order 8. Lifting the three independent binary relations between the rotation rows enlarges the lattice eightfold. An exact determinant and the original congruences verify the result. Enumeration through 601,161,490 still returned exactly the same 512 signed firsts, visiting 738,755 nodes in 17.01 s through verification. Trial division of the indices of both Gauraha ideals and Jia’s by all 664,579 primes through ten million found only this factor of eight. Consequently an intermediate lattice containing any one of these three principal ideals with relative index at most ten million cannot yield a shorter word by such an enlargement. For the odd-index ideals the only such intermediate lattice is the given ideal itself. [Saturation and trial-division records](benchmarks/saturation-results.json)

To reproduce these trials from this directory, set I to the extracted rank-256 HNF. The public word check needs network access to the Darmstadt table. The tree and packing verifiers use python-flint. The C and C++ commands below require FLINT development headers and a compiler with sanitizer support; the NTL command also needs NTL and GMP. Use a fresh directory for each solver’s output.

    I=/tmp/darmstadt-256.txt
    python3 benchmarks/packing_bound.py "$I"
    python3 triangular_bound.py "$I" /tmp/triangular-cholesky --cap 31360003
    python3 benchmarks/public_words.py "$I" --save-dir /tmp/darmstadt-public-words --trial-factor-limit 10000000
    cc -O2 -std=c11 benchmarks/bounded_form.c $(pkg-config --cflags --libs flint) -o /tmp/bounded-form
    c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined benchmarks/bounded_tree.cpp -o /tmp/bounded-tree
    python3 benchmarks/bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --cap 33499932 --seconds 1200
    for q in 601161490 655135883; do
        python3 benchmarks/bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --words /tmp/darmstadt-public-words --grades "$q" --window 256 --cap "$q" --seconds 1200
    done
    python3 benchmarks/bounded_tree.py "$I" /tmp/bounded-form /tmp/bounded-tree --words /tmp/darmstadt-public-words --grades 601161490 --window 256 --saturate-two --cap 601161490 --seconds 1200
    c++ -O3 -std=c++17 benchmarks/ntl_word.cpp $(pkg-config --cflags --libs ntl gmp) -o /tmp/ntl-word
    python3 benchmarks/compare_external.py pari "$I" --seconds 1200 --output-dir /tmp/pari-256
    python3 benchmarks/compare_external.py pari "$I" --real-gram --seconds 1200 --output-dir /tmp/pari-256-real
    for q in 601161490 655135883; do
        python3 benchmarks/compare_external.py pari "$I" --principal-word "/tmp/darmstadt-public-words/word-$q.json" --real-gram --seconds 1200 --output-dir "/tmp/pari-section-$q"
    done
    python3 benchmarks/compare_external.py ntl "$I" --ntl-word /tmp/ntl-word --seconds 900 --output-dir /tmp/ntl-256

The integer tree rounds each scaled Gram–Schmidt projection with certified error below one. For a fixed suffix the total shift error is at most the sum of its absolute coefficients. Subtracting this error before squaring gives a lower bound, so pruning preserves every genuine completion. Every reported leaf is converted to an original integer vector and checked. The rank-16 control reproduced the independently verified 32/32 signed vectors. PARI uses floating enumeration, and its bounded storage can stop a search early; the comparison driver distinguishes an unsaturated count from a filled stock. [Tree driver](benchmarks/bounded_tree.py) · [Interval form](benchmarks/bounded_form.c) · [Integer kernel](benchmarks/bounded_tree.cpp) · [External solver driver](benchmarks/compare_external.py)

### Which mixed cosets can meet the packing ball?

Let $J$ be the rank-256 sublattice generated by alternating the first 128 rotations of each Gauraha word. Its index $M$ in the challenge ideal has 1,013 bits. We tested translates of $J$ by projecting orthogonally away from its first 208 rows. If the last 48 coordinates already have squared distance above the cap for every completion, the original coset is empty in that ball. A surviving projection requires a separate full-dimensional test.

The scheduled targets were the 768 individual words from the two remaining banks of Gauraha rotations, Jia’s 256 rotations and the 256 reduced-basis rows, followed by signed sums and differences between the two Gauraha banks and between each bank and Jia’s. An integer character verifies all 164,608 target labels are distinct and nonzero, including after testing for opposite pairs. At the earlier cap of 33,499,932, the first 9,562 complete targets had no surviving suffix. They required 18,504,221 nodes in both the original full-dimensional search and the projected replay. On identical descriptors with the same public executable, the 256-dimensional kernel took 414.40 s and the 48-dimensional kernel took 71.88 s for those same completed tests. Both visited the same number of nodes; the projection reduced the arithmetic per node. An earlier projected run took 78.58 s. The 900-second full-dimensional run spent at least 773.925 s on these targets and interrupted target 9,563. At 31,360,003 the projected search rejected all **164,608/164,608** targets in **245,682,729 nodes and 941.40 seconds** of kernel wall time. The process used 35.03 CPU seconds, including reading its input. A separate run of the public replay reproduced all 245,682,729 nodes in 935.13 s of kernel wall time (996.65 s including setup and checks). Negation therefore excludes **329,216 distinct cosets**. The cap here is for the full ideal; these counts cover the specified cosets. [Run records](benchmarks/affine-results.json) · [Batch verification and source](benchmarks/affine_suffix.py) · [Integer suffix search](benchmarks/affine_suffix.cpp)

**Even an exact test in these 48 dimensions leaves more than $2^{840}$ distinct projected cosets.** Nearest-plane reduction modulo the projected row lattice puts one representative from every original label in a common orthogonal box. The sum of the squares of the 48 side lengths is at most 4,206,689,574 by interval Gram–Schmidt arithmetic. Divide each side into twelve equal intervals. Subtracting a fixed member of the fullest of the $12^{48}$ cells gives at least $\lceil M/12^{48}\rceil$ distinct original labels with projected squared length at most $4,206,689,574/144<31,360,003$. The projected labels are distinct here as well. For the square row matrix $A$ of $J$, the program verifies $Aw=h e_{256}$, $h=|\det A|$ and $\gcd(h,w_1,\ldots,w_{256})=1$. The integer character defined by $w$ has kernel $J$ and vanishes on the subspace projected away. Of the 256 unused Gauraha rotations, 241 individually generate the full cyclic quotient $I/J$, including the next rotation of each word. Thus the 256 rows of $J$ together with just the next rotation of $x$ generate the full challenge ideal over the integers. A search that lists these surviving labels individually must account for this population; implicit methods may treat them in groups.

From the benchmark directory use the public word and form setup above. The default command tests all 164,608 targets at the smaller packing cap; the second repeats the original matched prefix. The verifier checks the exact index, coset labels, interval error budgets and integer node counts.

    c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined benchmarks/affine_suffix.cpp -o /tmp/affine-suffix
    python3 benchmarks/affine_suffix.py "$I" /tmp/darmstadt-public-words /tmp/bounded-form /tmp/affine-suffix
    python3 benchmarks/affine_suffix.py "$I" /tmp/darmstadt-public-words /tmp/bounded-form /tmp/affine-suffix --cap 33499932 --count 9562
    python3 benchmarks/affine_suffix.py "$I" /tmp/darmstadt-public-words /tmp/bounded-form /tmp/affine-suffix --depth 256 --cap 33499932 --count 9562

For the principal quotient there is a complementary order test. Every word through 31,360,003 has additive order greater than 2⁴⁵⁷ modulo the longer public word’s ideal and greater than 2⁴⁵² modulo the shorter one's ideal. Indeed, the preimage of the elements killed by an integer is an ideal, and its index divides the absolute norm of each of its nonzero elements. For example, the unique enlargement of the shorter word’s ideal by a subgroup of order 23,525,401,537,537 has squared minimum at least **328,385,308**. Its index alone gives 288,327,491. [Index and original subgroup enumeration](benchmarks/prime-neighbor-results.json)

Write the enlargement as $J=(x)Q^{-1}$, where $Q$ is the unique prime above that subgroup order dividing $(x)$. The cofactor of a nonzero word in $J$ must have the same projected class as $Q$. The degree-32 test first admits norm 95,233. Up to 17,049,089 it admits six candidate norms, all split primes. We computed the degree-16 and degree-32 classes at a common root for each prime and checked all 256 orientations. None gave both required classes. The first odd prime-ideal norm is 7,681, whose square exceeds the scan limit, and dyadic factors are principal. The degree-32 class of $Q$ is nonzero, so a purely dyadic cofactor also fails. Taking the integer ceiling of $(17{,}049{,}090\,N(J))^{1/128}$ gives the stated bound. The full ideal’s real-profile lower bound is 1,440,001. [Paired class checks and endpoint](benchmarks/prime-neighbor-class.json) · [Verifier](benchmarks/rank_scaling_transfer.py)

On the two principal quotients, six and two dual coordinates exclude arithmetic progressions containing more than 2¹⁷⁴ and 2⁵³⁸ distinct labels respectively. Using 32 coordinates bounds the surviving fractions by 2⁻⁵⁵ and 2⁻⁵⁹ on their respective quotient populations. A separate test on signed Gauraha rotations proves that at least 14 distinct generators are necessary for a nonzero word through the packing cap, with arbitrary integer coefficients. The recorded full-basis reduction using one unused rotation also returned Gauraha’s shorter word. [Progressions](benchmarks/principal-progressions.json) · [Population bounds](benchmarks/principal-population.json) · [Sparse-support certificate](benchmarks/sparse-support-results.json) · [Basis reduction](benchmarks/short-pivot.json)

    python3 benchmarks/prime_neighbor.py "$I" /tmp/darmstadt-public-words /tmp/bounded-form /tmp/bounded-tree --index-only
    python3 benchmarks/rank_scaling_transfer.py "$(dirname "$I")" --neighbor-word /tmp/darmstadt-public-words/word-601161490.json --recompute
    python3 benchmarks/prime_neighbor.py "$I" /tmp/darmstadt-public-words /tmp/bounded-form /tmp/bounded-tree
    python3 benchmarks/principal_progressions.py "$I" /tmp/darmstadt-public-words
    python3 benchmarks/principal_population.py "$I" /tmp/darmstadt-public-words
    c++ -O3 -std=c++17 benchmarks/sparse_support.cpp -o /tmp/sparse-support
    /tmp/sparse-support /tmp/darmstadt-public-words 12 13

With the full squared cap of 31,360,003, the 148-direction suffix test visited 1,662,373,888 nodes in an hour (519.74 CPU seconds). The fitted weighted test visited 1,245,503,488 nodes in its hour (519.68 CPU seconds). Neither run returned a nonzero original word through the cap. Both depth histograms sum to the recorded visit count. [Complete timed records](benchmarks/rotation-results.json)

## Postprocessing public high-dimensional submissions

We selected the shortest listed Approx-SVP entry for every distinct official input at rank 512 or above on December 15, 2026. On two of the twelve inputs, multiplying the submitted word by a power of the cyclotomic root gave a shorter original word. Both starting vectors were submitted by Christopher Smith. On the other ten inputs, including the rank-796 word of Zhao, Ding and Yang, the starting word attained the minimum over its orbit. Each check used the official HNF, the submitted coefficient vector and the ordinary coefficient norm. [Darmstadt Approx-SVP standings](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php) · [Dated panel and signed inputs](benchmarks/public-orbit-results.json)

| Rank | Conductor | Supplied squared length | Best squared length in the orbit | Power of the root |
|---:|---:|---:|---:|---:|
| 560 | 1124 | 320,471,848,986 | 319,265,659,143 | 314 |
| 520 | 521 | 146,161,573,556 | 145,804,949,236 | 113 |
| 500, separate control | 1004 | 124,916,441,088 | 124,719,342,048 | 400 |
| 452, separate control | 908 | 170,292,962,034 | 170,292,962,034 | 0 |

For an odd prime conductor $p$, pad the coefficient array by a final zero. A rotation omits a coefficient $c$, then subtracts $c$ from each retained coefficient because $1+X+\cdots+X^{p-1}=0$. Its cost is $Q-2cS+pc^2$, where $Q$ and $S$ are the original squared length and coefficient sum. For conductor $2dp$, with $d$ a power of two, split positions by their residue modulo $d$ and use the same formula in the primitive $p$th root $-X^d$. A rotation by $dt+r$ shifts each block by $t$ or $t+1$. Increasing $r$ moves one block between those costs. Thus $O(n)$ integer operations find the minimum over the whole orbit. The implementation also performs every polynomial rotation directly and requires both methods to agree on the word, exponent and grade. The two controls were chosen by rank and conductor before scoring them. These computations used the submitted vectors as inputs and certify only their rotation orbits. [C++ kernel](benchmarks/coefficient_orbits.cpp) · [Independent polynomial and membership checks](benchmarks/public_orbit_panel.py) · [Control measurements](benchmarks/public-orbit-controls.json)

All methods returned the same minimizing word. We warmed each method, then measured six in-process calls in balanced order. At rank 560 the medians were 3.725 ms for direct rotations and 0.0511 ms for the block formula (73×). At rank 520 the corresponding times were 1.199 and 0.0380 ms (32×). The rank-500 and rank-452 control ratios were 53× and 52×. Compilation, input retrieval and independent word verification are outside these timings. The records include all timings and the improved signed coordinates.

At an arbitrary conductor, the leading coefficient of each rotated word satisfies the recurrence defined by the reciprocal cyclotomic polynomial. One series inversion recovers the entire period. Squaring the companion update gives each successive change in grade from that leading coefficient and a cyclic correlation. A constant number of polynomial products suffices for the correlations, all grades and one minimizing word. At the two highest remaining ranks below 512 with composite odd part, 440 and 416, both public words already minimized their orbits. The general calculation took 0.188 and 0.224 ms versus 1.157 and 1.725 ms for direct rotation. Before timing, the implementations also compared the full sequence of squared norms at all powers of the root. [Proof in Small Carries](../../../../manuscripts/small-carries/main.pdf) · [Composite-conductor controls, words and measurements](benchmarks/public-orbit-composite-controls.json)

    c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all benchmarks/coefficient_orbits.cpp $(pkg-config --cflags --libs flint) -o /tmp/coefficient-orbits
    python3 benchmarks/public_orbit_panel.py /tmp/darmstadt-large /tmp/coefficient-orbits /tmp/orbits.json --record benchmarks/public-orbit-results.json
    python3 benchmarks/public_orbit_panel.py /tmp/darmstadt-large /tmp/coefficient-orbits /tmp/control-orbits.json --record benchmarks/public-orbit-controls.json --controls
    python3 benchmarks/public_orbit_panel.py /tmp/darmstadt-large /tmp/coefficient-orbits /tmp/composite-orbits.json --record benchmarks/public-orbit-composite-controls.json --composite-controls

## Official ranks 512 and 1024

The input at each rank is the organizer’s seed-zero coefficient ideal of conductor twice the dimension. These milestones use squared Euclidean lengths. The two leaderboard columns are the largest integer grades meeting the organizer’s displayed strict length inequalities. A proof of exact SVP requires an attained length and a matching lower bound. [Challenge rules](https://www.latticechallenge.org/ideallattice-challenge/) · [Archived thresholds](benchmarks/scoring-thresholds.json)

| Rank | Whole-ideal lower bound | Packing existence upper | SVP board threshold | Approx-SVP board threshold |
|---:|---:|---:|---:|---:|
| 512 | 1,149,899 | 59,525,669 | 35,145,549 | 274,772,303,847 |
| 1,024 | 1,092,159 | 115,466,117 | 69,802,406 | 1,098,602,858,018 |

The original degree-32 and degree-16 class test alone gives 1,118,619 and 1,082,344. Reusing its cofactor bound in the real subfield of degree 64 raises these to **1,120,604** and **1,082,809**. Complete enumeration visits 5,112 and 3,927 nodes. The larger floors in the table also use a higher cofactor exclusion and signed constraints on the relative norm. The current record identifies the later independent checks by digest. The public fixtures reproduce the intermediate lower bounds and the packing ceilings. [Current whole-ideal terminal records](benchmarks/whole-ideal-current.json) · [Earlier profile searches](benchmarks/whole-ideal-dec16-1324.json) · [Earlier terminal records](benchmarks/whole-ideal-runs.json) · [Compact two-input proof and replay](benchmarks/relative-profile/README.md)

On seed one the whole-ideal floors are 1,136,849 and 1,089,805. The radial existence ceilings are 59,484,683 and 115,457,274. A separate population calculation guarantees 87,382 and 18,280,805,147 signed rotation orbits at the seed-zero squared radii 59,577,660 and 115,516,807. At the seed-one radii 59,536,639 and 115,507,961 the corresponding counts are at least 176,412 and 18,280,805,147. [Radial weighting and certified ceilings](benchmarks/cumulative-packing/volume_radial.md) [Proof, exact polynomial checks and original determinant replay](benchmarks/cumulative-packing/README.md)

| Rank | Shortest exhibited on seed zero | Shortest exhibited on seed one |
|---:|---:|---:|
| 512 | 241,891,857,396 | 227,078,884,453 |
| 1,024 | 33,715,925,071,433,049,071 | 33,272,215,304,152,020,619 |

On each rank-512 input two qualifying words generate the full ideal, as certified by their coprime principal indices. [Signed words, acquisition times and generator proof](benchmarks/qualifying-generators/README.md) On the two rank-512 inputs, four saturated rank-256 sections per seed have 256 signed firsts each. Another 64 saturated rank-192 sections per seed have 128 signed firsts each. Both section families have squared minimum 570,672,586,605 on seed zero and 575,923,014,045 on seed one. The shorter seed-zero word in the table lies outside every one of those sections. [Physical words and acquisition costs](benchmarks/attained-words-dec16/README.md) · [Rank-1,024 results and matched timings](benchmarks/projected-224/README.md) · [Saturated sections and exact verification](benchmarks/phase-sections/README.md)

| Rank | Earlier seed-zero principal generator | Earlier seed-one principal generator | Signed firsts in each generated principal ideal |
|---:|---:|---:|---:|
| 512 | 2,251,919,840,742 | 3,207,469,868,967 | 1,024 |
| 1,024 | 30,451,683,901,498,891,801,671 | 24,609,026,696,411,560,134,241 | 2,048 |

For each row, the two witnesses satisfy their own organizer HNFs. Each of the four proper principal ideals has the displayed witness as its shortest vector, together with all its signed rotations. The firsts span the principal ideal over the integers. On seed zero the same shell persists in eight larger ideals at rank 512 and one at rank 1,024. The largest tested indices over the respective principal ideals are 3,502,084 and 40,961. [Enlargement proof and replay](benchmarks/ideal-enlargements/README.md) The verifier reconstructs the original HNF bytes from the modulus and evaluation root, checks their SHA-256 and the word, and exhausts all multipliers through its squared length. It verifies the triangular lower bound using integer diagonal dominance. Run the following from this directory with Python, NumPy, SciPy, python-flint, threadpoolctl and a C++17 compiler. [Four signed words](benchmarks/physical-orbits/principal-orbits.json) · [Exact counts](benchmarks/physical-orbits/checked.json)

```sh
c++ -O3 -std=c++17 benchmarks/physical-orbits/principal_orbits.cpp -o /tmp/hooiwagen-principal-orbits
python3 benchmarks/physical-orbits/principal_orbits.py /tmp/hooiwagen-principal-orbits
```

The earlier packet benchmark reduced the tower words to squared lengths 52,272,422,012,241,706 and $3.279\times10^{36}$, respectively.

A pair of signed monomials $t$ on distinct packets supplies the first search plane. If $x=a+t$ is an original word and $H$ is the pure child kernel, then $H+R_{128}x$ is the full integral section of that plane: a unit tail coefficient recovers the multiplier, and subtraction leaves a word in $H$. The implementation searches a measured finite-index sublattice by Gaussian integer row operations. It lowers the extra weight on the tail until it reaches the physical coefficient metric. Those second-stage runs took 254.12 and 266.34 seconds including stage setup, after acquiring the child and running the rank-two stage. At rank 512 the final word uses all four coefficient packets. At rank 1,024 its new tracks are zero, and the gain occurred within the earlier plane. The raw starting tower also spent 2,400 wall seconds on each terminal flatter call. These quality gains compare verified words; the supplied-checkpoint stage times exclude that acquisition. [Rank-512 signed coefficients](benchmarks/native-word-512.json) · [Rank-1,024 signed coefficients](benchmarks/native-word-1024.json) · [Tower acquisition and limits](benchmarks/tower-results.json) · [Portable C++/Python search, fixtures and stage receipts](benchmarks/native-stage-replay.zip)

At twice the two packing caps, a Gaussian count certifies at least $2^{104}$ and $2^{202}$ distinct nonzero signed rotation orbits of actual words. At the respective Approx-SVP caps the counts are at least $2^{2963}$ and $2^{6456}$. These are population bounds; the determinant argument supplies no coordinates. [Exact population calculation](benchmarks/volume-populations.json) · [Gaussian verifier](benchmarks/enumeration_floor.py)

The class check certifies nonzero classes for both contracted evaluation ideals in the same degree-16 field. Since the top dyadic prime is principal, the cofactor of any nonzero original word must contain an odd prime ideal. Its norm is at least 12,289. The degree-32 calculation first excludes all possible cofactor norms through 200,000. Reusing 4,294 checked class records with the residue degrees at the larger conductors extends the scan through 17,049,089. Two of the 2,164 rank-512 candidates survive the first test, and neither has an orientation which passes the degree-16 check as well. All 1,061 rank-1024 candidates fail the first test. The packing proof uses a spherical polynomial in the original dimension. [HNF checks and packing bounds](benchmarks/rank-scaling-results.json) · [Degree-16 computation](benchmarks/rank-scaling-class.json) · [Degree-32 exclusions](benchmarks/rank-scaling-sweep.json) · [Extended class inventory and paired replay](benchmarks/rank_scaling_transfer.py)

Across the eleven rank-512 conductors in the organizer’s archive, every vector meeting even the approximation-board threshold must lie outside all root-of-unity multiples of proper subfields. For conductor m, Parseval on all m roots bounds the average squared conjugate by (m/n) times the coefficient grade. A nonzero original word confined to a proper subfield has field norm divisible by the official index P, so its coefficient grade is at least (n/m)P^(4/n). All eleven inputs satisfy P²>(nm)ⁿ. At rank 1,024 the same argument excludes both conductors’ proper subfields through their packing bounds. [All thirteen authenticated HNFs](benchmarks/rank-scaling-conductors.json)

**One Approx-SVP word.** The published quantum module algorithm returns independent original words with length at most $(\sqrt n+7)^2P^{1/n}/(2\pi)$ because a rank-one module is semistable. This is a zero-error expected quasipolynomial algorithm with recognized retries. Its sufficient squared grades are 20,457,306,730 and 61,395,918,740. The authors report sampler ranks exceeding $n^{208}$ in their construction. No quantum execution is included in these measurements. [Galactic algorithms, pp. 10 and 62–63](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=63)

Classically, one exact shortest-vector call in a coordinate section of rank **312 or 604** suffices. Each section contains the constant coordinate and thus retains index $P$. A certified spherical-code bound in the section places its shortest vector below the organizer’s threshold. DBKZ gives another sufficient schedule, with at most 24,151 exact rank-110 block calls at rank 512 or 41,770 rank-251 block calls at rank 1024 after LLL preprocessing. The calls are on projected primal or reversed-dual blocks. These are operation counts; measured prefix reduction is reported separately. [DBKZ finite schedule, Theorem 7](https://eprint.iacr.org/2023/140.pdf#page=20) · [Exact budgets](benchmarks/target-budgets.json) · [Arithmetic verifier](benchmarks/target_budgets.py)

For other conductors the coefficient metric need not be invariant under multiplication by the root. We averaged it over the root powers, applied the same theorem in the averaged metric, then chose the least costly rotation in the original metric. The resulting squared length bounds clear the numerical Approx-SVP threshold on all thirteen archived rank-512 and rank-1024 inputs. At conductor 2040 this check uses the exact determinant of an averaged block; the bound from its diagonal alone misses the threshold. The running time is expected strict quasipolynomial at fixed native rank $k=\varphi(s)$ for odd part $s$. The ledger displays $k$ for each instance, ranging from 1 to 1,024. The large-$k$ applications provide a finite accuracy bound with an expensive rank dependence. [Metric and determinant calculation](benchmarks/orbit_metric.py) · [All thirteen native ranks and length bounds](benchmarks/orbit-metric.json)

**Which coordinates must participate?** Classifying coefficient positions modulo 16 at rank 512 and modulo 32 at rank 1024, the full exact checks ruled out every two-class support at the Approx-SVP cap. These are 120 and 496 pairs, with arbitrary integer coefficients. Signed rotation reduces the checks to eight and sixteen separations. The 1024-dimensional input took 232.8 seconds for the complete 64-coordinate exclusions using rounded modular evaluations with a proved rounding allowance. At rank 512 the direct checks took 298.1 seconds. [Section bound, timing comparison and replay](benchmarks/block-sections.md)

To construct a full basis, the tower driver doubles the dimension at each stage. Even coordinates retain the child ideal. Each odd unit coordinate receives a compensating vector of even coefficients so that the original evaluation vanishes. This basis has determinant equal to the official index. The driver records a verified original word after every stage and times the reducer separately. The radix driver instead writes the evaluation residues and modulus in base 2¹²⁸ and adds carry coordinates. With integer scale greater than the square root of the requested squared cap, every augmented vector through that cap has zero carry and projects to its original word. [Tower driver](benchmarks/dyadic_tower.py) · [Radix embedding](benchmarks/radix_basis.py) · [Independent definitions of the signed benchmark shells](shortest-vectors.json.gz)

The radix embedding recovered all 32 signed rank-16 shortest vectors in 0.85 s. On the seed-zero 512- and 1,024-dimensional inputs it reduced the maximum entry width from 5,120 and 10,240 bits to 147 and 148 bits. Flatter returned no basis within 40 minutes per augmented input (371.5 and 371.1 CPU seconds). At rank 256 extraction of the integer carry kernel returned a full original basis. Flatter followed by one MPFR-256 BKZ-32 tour on that basis produced a verified row of squared norm 11,590,719,000. Gauraha’s public word is shorter. [Dimensions, commands, timing records and returned words](benchmarks/radix-results.json)

**Complete high-rank sublattices.** The reduced tower generator $w=g(X^s)$ has 128 child coefficients, with $s=4$ at rank 512 and $s=8$ at rank 1,024. Its principal ideal is the orthogonal sum of $s$ copies of $gR_{128}$ in disjoint coefficient positions. In each child, let $G$ be the Gram matrix of the 128 rotations of $g$. For a positive integer $T$, the matrix $H=\lfloor G/T\rfloor-128I$ satisfies $H\preceq G/T$ by diagonal dominance. We chose $T$ so that $q(g)/T<2^{27}$, enumerated the entire closed ball for $H$, and repriced its leaves in $G$. Only the 256 signed rotations attained the child minimum. A shortest word in the orthogonal sum occupies exactly one copy. This gives **1,024/1,024** and **2,048/2,048** signed shortest vectors in the two full-dimensional proper principal ideals. The searches took 9.73 and 79.92 s, including HNF verification. An independent signed GMP traversal used a different rounded form, exact fraction-free elimination and no orbit pruning. It recovered the same shells in 6.99 and 32.89 s. The receipts give each very large sublattice minimum and the generator that attains it. [Rank 512](benchmarks/principal-packet-512.json) · [Rank 1,024](benchmarks/principal-packet-1024.json) · [Sublattice verifier](benchmarks/principal_packet_ball.py) · [Independent exact traversal](benchmarks/principal_packet_exact.cpp)

**Generating the full ideal.** Pair each tower word $w$ with the measured consecutive-section word $v$. The indices $|N(w)|/P$ and $|N(v)|/P$ are coprime on both inputs. The index of their sum divides both, so $wR+vR=I$. Subtracting a ring multiple of $w$ from $v$ preserves this identity. To do so, round the coordinates of $v/w$ independently with the correct means. The expected squared residual is $q(w)\sum_j t_j(1-t_j)\le n q(w)/4$, where $t_j$ are the fractional parts. Fix each round-up or round-down by conditional expectation, then accept only exact integer reductions in the original norm. This shortens the second generator's squared length by factors of **57.4** and **64,826** at the two ranks. Each resulting pair still spans the full challenge ideal. For either individual generator $f$, the geometric mean bound $q(af)\ge |N(f)|^{2/n}$ for nonzero integral $a$ exceeds the approximation threshold on these inputs. A qualifying word must therefore mix the two generators. [Rank-512 pair and verified multiplier](benchmarks/mixed-packet-512.json) · [Rank-1,024 pair](benchmarks/mixed-packet-1024.json) · [Norm, Bézout index and reduction checks](benchmarks/mixed_packets.py)

**Which combinations require search?** Write $R_d=\mathbb Z[Y]/(Y^d+1)$, $d=128$, $w=g(X^s)$ and $D=N(g)$. The verifier computes $a=D/g$ in $R_d$. On both inputs it finds an integer $\beta$ with $(Y-\beta)a\equiv0\pmod D$. Thus any polynomial multiplier of $v$ reduces modulo $wR$ to $b=\sum_{j<s} k_jX^j$. The quotient $I/wR$ has order $D^s/P>D^{s-1}$ and exponent dividing $D$, so it needs all $s$ scalar generators. For any word $z$ of squared length at most $B$, every coordinate of $z/w$ has absolute value at most $\sqrt{Bq(a)}/D$ by Cauchy–Schwarz. This is less than one half at both Approx-SVP caps. For a given $b$, center each coefficient of $a v b$ modulo $D$, then multiply by $w/D$. This recovers the only possible word through the cap in that class. Encoding then decoding the two signed native-search words in the table reproduced every original coefficient. [Exact encoder and decoder](benchmarks/mixed_address.py)

A small number of scalar coefficients leaves a large search. Using 32 of the modular coordinates rounded to 384 bits, the verifier forms a lattice with $s$ input coordinates and 32 residue coordinates. A multiplier with $|k_j|\le K$ incurs at most $sK/2$ rounding units per residue. Exact Gram–Schmidt lower bounds for the reduced lattice exceed the resulting squared budget throughout $K=2^{90}$ at rank 512 and $K=2^{175}$ at rank 1,024. The zero address is excluded separately by the norm of $w$. Uniform class sampling also has success probability below $2^{-11756}$ and $2^{-63422}$ respectively, by packing disjoint balls of radius half the original length lower bound around the cap words. These checks apply to the displayed generators. [Rank 512](benchmarks/mixed-address-512.json) · [Rank 1,024](benchmarks/mixed-address-1024.json)

**Which coefficient supports can work?** Allow arbitrary integer values on any one complete 128-coordinate packet and any two additional coefficient sites. Certified dual-coordinate tests exclude every nonzero word of this form through the Approx-SVP caps at both ranks. The 579 and 3,143 support cases after rotations took 15.48 and 76.16 seconds to replay from the supplied child bases, including verification of the official HNFs. There is a larger structured section in which a qualifying word is guaranteed. Take one free child packet, one copy of the child on a pair of distinct packets with equal or negated rotated coefficients, and additional disjoint free packets to reach dimension 384 or 640. Before the evaluation constraint the Gram matrix has exactly one doubled identity block of dimension 128. The constant coordinate maps onto $\mathbb Z/P$, so the section has covolume $2^{64}P$. Blichfeldt’s inequality puts an actual word through squared length 6,315,443,618 or 380,470,992,246, respectively, in the specified section. [Support proof and replays](benchmarks/head-two-tails.md) · [Section bounds](benchmarks/target-budgets.json)

**Exact shortest shells in the original sections.** Fix the measured final word $p$ and the degree-128 field $E$. For each packet $j$ take every original word in $Ep+E X^j$. These are saturated sections of ordinary rank 256. The checks give the following complete answers.

| Ambient rank | Heads $j$ | Exact minimum squared | Signed vectors at that minimum |
|---:|---|---:|---:|
| 512 | 0, 1, 2, 3 | 52,272,422,012,241,706 | 256 in each section |
| 1,024 | 1, 2, 3, 4, 5, 6, 7 | 3,278,799,947,792,976,718,842,232,859,661,816,012 | 256 in each section |

Within each input, the displayed sections share the same 256 signed rotations of $p$. To see completeness, write $S=\sum p_l\bar p_l$, $T_j=S-p_j\bar p_j$ and $C_j=\gcd_{l\ne j}|N(p_l)|$, omitting zero packets. If $z=aX^j+bp$ is original and $a\ne0$, then $p_l z-z_l p=a p_l X^j$ is original for each $l\ne j$. Thus $P$ divides every $N(a)N(p_l)$, and $|N(a)|C_j\ge P$. Orthogonal projection away from $p$ at each embedding followed by AM–GM gives $q(z)^{128}\ge P^2 N(T_j)/(C_j^2N(S))$. This lower bound exceeds $q(p)^{128}$ in the eleven sections listed. On the line $Ep$, the gcd of all packet norms is one, so integrality of $bp$ forces $b$ integral. Exact closed-ball enumeration in its rank-128 Gram matrix returned exactly the signed child rotations of $p$ on each input. The GMP verifier visited 16,831 and 47,537 nodes, taking 4.00 and 10.25 seconds from the supplied word. [Exterior-bound verifier](benchmarks/native_plane.py) · [Rank-512 bounds](benchmarks/native-plane-512.json) · [Rank-1,024 bounds](benchmarks/native-plane-1024.json) · [Signed enumeration](benchmarks/native_line_shell.py) · [Traversal counts and timings](benchmarks/native-line-shells.json) · [Independent interval traversal](benchmarks/native-line-interval.json)

The same certificate applies at any dyadic child degree $d$ in this coefficient model, with exponent $d$ in the norm inequality. Given an original word whose packet norms have gcd one, enumerate the child line once. Every head with a nonzero transverse packet and a lower bound strictly above that line minimum has the same complete shortest shell. This gives a test on a new instance as soon as an original word is available.

For comparison, we measured fplll on one nonorthogonal section per input, with the same incumbent. The installed build accepts enumeration dimensions below 256. In both supplied section bases the last Gram–Schmidt squared length already exceeds the cap, so the last coefficient is zero throughout the full ball. At dimension 255, fplll returned **256/256** signed words on each section, with the same coordinate hashes as the exact certificates. Including section setup, the last-coordinate proof and readout, the times were **20.30 s** and **34.32 s**. On one fresh timed replay from each supplied original word and the official HNF, all field-norm tests and the shared multiplier traversal together took **8.60 s** and **33.32 s** (1.54 and 7.05 CPU seconds). These totals include all four and eight axes, both script startups, exact readout and hashing. The fplll comparisons used the supplied candidate and an additional reduced child basis. [Total times and solved axes](benchmarks/native-plane-timing.json) [Section-by-section counts, direct build limit and successful generic runs](benchmarks/native-plane-fplll.json)

The remaining rank-256 section is head zero at rank 1,024. Its squared minimum lies between **73,784,842,315,991,567,604,765** (conditional integer projections) and **50,721,632,956,131,817,640,127,386** (radial packing on its exact covolume). [Updated section bounds](benchmarks/section-cost/README.md) On the same 96-row prefix, BKZ exhibited a word of squared length 3,536,555,737,269,671,272,461,313,283 and a stock BGJ1 lift reached **2,817,997,523,307,886,460,516,606,753**. Every qualifying word in the five-track extension must therefore use at least one of the three added tracks. [Section bounds and audit hashes](benchmarks/whole-ideal-runs.json)

A separate pair of anchors on each input gives 28 saturated sections of rank $n/2$ over the integers. All their successive minima are known. In each of the sixteen mixed sections, the first $n/4$ squared minima equal the smaller anchor grade and the next $n/4$ equal the larger. [Anchors, complete spectra and signed lists](benchmarks/pair-sections/README.md)

A subsequent test used two new tail coordinates and corrected the resulting original word in the earlier section. It improved on a pure child correction for all 10 specified targets at rank 512 and all 36 at rank 1,024. Exact packet minors put the two winning words outside every rotation of the earlier twelve axis planes. Their squared lengths exceeded the corresponding packet-search incumbents by factors of about 38 and 88,719. [Matched comparisons, signed words and replay](benchmarks/plane-escape.md)

**A cyclic quotient from the measured rows.** Two of the shorter Gaussian rows also generate the whole ideal at each rank. For this different principal generator $x$, set $D=N(x)$ and $h=Dy/x$. At one coefficient $h_i$ the verifier found $\gcd(D,h_i)=P$. The residue of $y$ has additive order $D/P=[I:xR]$, so one integer $k$ gives every class modulo $xR$. Centering the coefficients of $kh$ gives the unique possible representative through the Approx-SVP cap by the same Cauchy–Schwarz test. Its proven squared decoding radius is $4.636\times10^{15}$ or $1.622\times10^{44}$ (the linked records give the exact integer bounds). The scalar modulus still has **9,033 or 69,656 bits**. Multiplying $y$ by the inverse of $h_i/P$ modulo $D/P$ yields a replacement for rotation $i$ of $x$. Its coordinate in that rotation after centering is exactly $P/D$, so the other rotations and this replacement have covolume $P$. [Rank-512 generators](benchmarks/cyclic-pair-512.json) · [Rank-1,024 generators](benchmarks/cyclic-pair-1024.json) · [Scalar and full-basis verifier](benchmarks/cyclic_word_basis.py) · [Measured bases](benchmarks/cyclic-basis-results.json)

The two cyclic bases took 14.39 and 374.58 seconds to construct; subsequent flatter searches reached their 600-second limits. With the shorter rank-512 periods from seeds zero and one, every interval of 2²⁵⁷+1 labels admits at most one word per ball at the packing radius. At the organizer radius a change of period certifies intervals of 2⁶⁵+1 labels on each input. The label interval is supplied. [Rank-512 charts and complete interval checks](benchmarks/scalar512/README.md)

On the earlier four- and eight-generator bases, two 720-second flatter runs returned no basis. The largest input coefficient had 44 and 84 bits, respectively. On the frozen native section bases, checkpointed fplll BKZ improved the quality of the supplied best row by 1.31× at rank 512 on the real rank-384 basis. On the matched real rank-256 bases, the factors were 2.19× and 2.93× at ranks 512 and 1,024. These were verified shorter original words. The whole-section BKZ tours timed out and the best words from the larger native search remained shorter. [Full-ideal basis construction and measured costs](benchmarks/mixed-basis-results.json) · [Window sizes, full runs and exact BKZ transform replays](benchmarks/native-bkz.md) · [Independent determinants of the supplied working bases](benchmarks/section-covolume-results.json)

Two full-basis rotation searches had 20-minute native wall limits at the whole-ideal squared caps. At rank 512 the verifier reached an observed 16.6 GB while materializing candidates and was stopped before a signed count was available. At rank 1,024 the kernel visited 1,249,280 nodes and emitted 1,107,996 relaxed candidates in 2.69 GB. Streaming verification found zero nonzero original words among them. The search had kept 895 of the 896 tail coordinates at zero on every visited leaf. The existing head-plus-two-coordinate exclusion therefore already ruled out that entire visited region. From the supplied tower basis the rank-1,024 run took 1,994.82 s, including startup, setup and 665.69 s of candidate verification. A 94.6 s resource pause counted against the native wall allowance. The earlier basis reconstruction was timed separately. These incomplete trees leave the full-ideal intervals in force. [Search, readout and memory measurements](benchmarks/rotation-large.json) · [Sparse-support certificate](benchmarks/head-two-tails.md) · [Replay of the visited support and 3,143 lower-bound checks](benchmarks/rotation-fft-controls.json)

The separate consecutive-coordinate trials gave each original input 24 minutes. Both returned verified bases through width 112. Neither final reduction (width 312 or 604) returned a basis before timeout. FLINT constructed the identical final input matrices 3.71× and 3.77× faster in a warm, matched setup comparison. [Stage timings, words and matrix hashes](benchmarks/section-search-results.json) · [Official HNF replay](benchmarks/section_search.py)

    python3 benchmarks/rank_scaling.py --input-dir /tmp/darmstadt-large
    python3 benchmarks/rank_scaling.py --input-dir /tmp/darmstadt-large --all-conductors
    H=/tmp/darmstadt-large/ideallatticedim512index1024seed0.txt
    python3 benchmarks/rank_scaling_class.py "$H"
    python3 benchmarks/rank_scaling_sweep.py /tmp/darmstadt-large --recompute
    python3 benchmarks/rank_scaling_transfer.py /tmp/darmstadt-large --recompute
    # Regenerate the cached degree-32 rows on the rank-256 input with cofactors.py --bound 20000000 --rows PATH.
    unzip -q benchmarks/native-stage-replay.zip -d /tmp/native-stage-replay
    # The extracted README gives both signed-word checks and the fresh-search commands.
    python3 benchmarks/mixed_packets.py "$H" benchmarks/mixed-packet-512.json
    python3 benchmarks/mixed_address.py "$H" benchmarks/mixed-packet-512.json
    python3 benchmarks/mixed_address.py "$H" benchmarks/mixed-packet-512.json --word benchmarks/native-word-512.json
    python3 benchmarks/principal_packet_ball.py "$H" benchmarks/principal-packet-512.json /tmp/bounded-form /tmp/bounded-tree
    c++ -O3 -std=c++17 benchmarks/principal_packet_exact.cpp $(pkg-config --cflags --libs gmpxx) -o /tmp/packet-exact
    python3 benchmarks/principal_packet_exact.py "$H" benchmarks/principal-packet-512.json /tmp/packet-exact
    python3 benchmarks/section_search.py --rank 512 --input-dir /tmp/darmstadt-large --verify benchmarks/section-search-results.json
    python3 benchmarks/cyclic_word_basis.py "$H" benchmarks/cyclic-pair-512.json --basis /tmp/cyclic-512.fplll
    python3 benchmarks/section_covolume.py "$H" benchmarks/native-bkz-512-r384.json.gz --diagonal 1 147
    python3 benchmarks/target_budgets.py --input-dir /tmp/darmstadt-large
    python3 benchmarks/enumeration_floor.py --instance "$H" --population
    python3 benchmarks/dyadic_tower.py "$H" "$(command -v flatter)" /tmp/tower-512 --terminal-seconds 2400
    python3 benchmarks/radix_basis.py "$H" "$(command -v flatter)" /tmp/radix-512.json --bits 128 --cap 274772303847 --seconds 2400

## Reproduce the comparisons

Compile both kernels from this directory with the fplll 5.5.0, MPFR and GMP development libraries. Python requires python-flint, NumPy and SciPy for the full panel. Fetching the inputs checks the official file digests before saving them.

```sh
c++ -O3 -std=c++17 fplll_ball.cpp $(pkg-config --cflags --libs fplll mpfr gmpxx) -o /tmp/fplll-ball
c++ -O3 -std=c++17 closed_ball.cpp -o /tmp/closed-ball
D=/tmp/darmstadt-inputs
python3 public_compare.py --fetch-only "$D"
panel() { python3 count_panel.py --fplll-ball /tmp/fplll-ball --project-ball /tmp/closed-ball "$@"; }
panel --d8 --cap 2 --repeat 3 --one-vector --output /tmp/d8-count.json
for cap in 1 4; do
    panel --d8 --cap "$cap" --repeat 3 --output "/tmp/d8-$cap-count.json"
done
panel --instance "$D/ideallatticedim16index32seed0.txt" --cap 1711513 --repeat 3 --one-vector --output /tmp/darmstadt-16-count.json
panel --instance "$D/ideallatticedim32index64seed0.txt" --cap 2854632 --repeat 3 --one-vector --output /tmp/darmstadt-32-count.json
```

The additional rank-16 and rank-32 checks use seeds 1, 2 and 3, with one run per kernel per input. Both methods finished on all six and their sorted coordinate digests agreed with the earlier independent records, giving eight checked small official instances including seed zero. In seed order, rank 16 returned 32 words at each of the caps 1,810,804, 1,676,248 and 1,732,211. Rank 32 returned 64 words at each of 2,799,709, 2,862,166 and 2,690,107. To replay one, download its official HNF and check the input and vector digests. [Official generator](https://www.latticechallenge.org/ideallattice-challenge/generator.php)

```sh
rank=32
seed=1
file="$D/ideallatticedim${rank}index$((2*rank))seed${seed}.txt"
curl -fsS -d "dimension=$((2*rank))&seed=$seed&sent=true" https://www.latticechallenge.org/ideallattice-challenge/generator.php -o "$file"
panel --instance "$file" --cap 2799709 --output /tmp/darmstadt-32-seed1-count.json
```

### Rank-64 commands

For the raw fplll count, the basis selector tries unimodular insertions from the candidate's rotation orbit and BKZ block sizes 32, 40, 45 and 50. It checks the determinant and original memberships for every candidate basis, then selects the smallest sum of estimated suffix-ball volumes. The receipt records the costs of all trials. Use a new or empty output directory. Set `FPLLL_STRATEGY` if fplll's installed BKZ strategy file is in a nonstandard location. The separate range check bounds the signed integers used by fplll 5.5.0 on the recorded rank-64 basis. [Basis selection](prepare_basis.py) · [Integer range check](verify_enumlib_range.py)

```sh
I="$D/ideallatticedim64index128seed0.txt"
python3 prepare_basis.py "$I" /tmp/darmstadt-bases
python3 verify_enumlib_range.py /tmp/darmstadt-bases/selected.basis
python3 public_compare.py --ranks 64 --method shell --seconds 600 --input-dir "$D" --output /tmp/darmstadt-64-project.json
raw64() { python3 count_panel.py --instance "$I" --basis /tmp/darmstadt-bases/selected.basis --fplll-ball /tmp/fplll-ball "$@"; }
raw64 --cap 2800000 --seconds 120 --output /tmp/darmstadt-64-empty.json
raw64 --cap 4906283 --seconds 600 --output /tmp/darmstadt-64-shell.json
raw64 --cap 4906283 --seconds 60 --backend default --progress --output /tmp/darmstadt-64-progress.json
```

The hybrid command below records completed stages as JSON lines and progress on standard error. It uses GNU `timeout` (often installed as `gtimeout` on macOS). GNU timeout uses exit status 124 when the limit is reached. Pass `--saved-weights` to replay the exact stored weights on another numerical stack. That mode excludes fitting from the measured work. [Hybrid driver](orbit_fplll_ball.py) · [Rank-64 basis and public word](rank64.json)

```sh
timer=$(command -v timeout || command -v gtimeout)
"$timer" --kill-after=5s 300s env FPLLL_BACKEND=native FPLLL_PROGRESS=1 \
    python3 orbit_fplll_ball.py 4906283 --instance "$I" --certificate rank64.json --ball /tmp/fplll-ball \
    > /tmp/darmstadt-64-hybrid.jsonl 2> /tmp/darmstadt-64-hybrid-progress.jsonl
```

## Archived one-vector comparison

The earlier 14 trials used a separate driver. The receipt preserves the three fresh-process times per method on each small input, the two single rank-64 trials, compiler and source hashes. At rank 64 fplll inserted the public candidate by a unimodular change of basis, spent 0.471 s on BKZ-32, then entered proved SVP. The earlier project run took 187.29 s for all 128 vectors. The initial shared reduction, network transfer and compilation are excluded. [Archived measurements](public-svp-results.json) · [Published rank-64 candidate](https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php)

Run both historical arms on macOS or Linux using the dependencies above and the fplll executable on PATH.

```sh
python3 public_compare.py --output /tmp/darmstadt-one-svp.json
```

Omit `--input-dir` to download to a temporary directory. Pass `--input-dir /tmp/darmstadt-inputs` for offline use and `--ranks` for a subset. The official generator uses the cyclotomic conductor in its dimension field. Rank 64 comes from the downloadable archive. [Seed generator](https://www.latticechallenge.org/ideallattice-challenge/generator.php) · [Rank-64 archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim64.zip)
