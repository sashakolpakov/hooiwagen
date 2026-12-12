# Independent audit of bounded-profile rank-one descent

The main theorem in [BOUNDED_PROFILE_DESCENT.md](BOUNDED_PROFILE_DESCENT.md) passes this proof audit. Its deterministic classical exact-SVP/CVP algorithm uses the Gram matrix and marked scalar action. A qualifying word, its profile and its prime divisors need not be supplied. Published manuscripts remain unchanged.

In an ideal chart, set \(A=(x)I^{-1}\) and \(P=\alpha I\bar I\). Both are integral and \(P A\bar A=(h_x)\). This correctly forces the support of \(A\) under primes dividing the norm of \(h_x\) in its own field. The stated prime cutoffs put the lower-field congruence kernel inside the decomposition group. Dividing coordinates by \(x\) yields a stable ideal and metric at degree \(D=\max(2m_x,b_x)\).

For unimodular inputs, \(P=R\). Conjugation-fixed primes cancel in \(A/\bar A\), and oddness of the class groups lets one descend \([I]\) after descending \(2[I]\). The remaining positive metric unit is a square. Relative trace then gives an ordinary orthogonal sum of blocks of dimension at most \(b_x\). This argument includes nonprincipal extended classes. The full-signature unit theorem is classical. [Dummit–Dummit–Kisilevsky, Proposition 2](https://arxiv.org/pdf/1809.02185#page=6)

The constructive part uses the existing [hidden-subfield decoder](manuscript/src/dyadic-decoding/block-descent.tex): test dyadic degrees with norm-prescribed generators, normalize the relative norm, apply rational Hilbert 90, and retain the dyadic power in the ramified decoder. The fractional-ideal generator test is within [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2). Neither the unknown word nor a class group is computed. The cost \(2^{O(D)}\operatorname{poly}(S)\) is consistent with these steps.

The full-ball argument checks: each occupied block costs at least \(1/4\), because twice its word lies in the integral parent. At fixed cap \(B\), at most \(4B\) blocks occur. For \(k>4\sqrt B\), a local ball word is uniquely closest to zero in its class modulo \(kC\). Exact CVP over these classes and block placements gives the stated \(2^{O_B(D)}n^{O(B)}\operatorname{poly}(S)\) bound. This fixes \(B\), rather than claiming polynomial dependence on an arbitrary binary-encoded cap.

The independent replay completed successfully:

```sh
gp -q -f -s 256000000 experiments/bounded_profile_descent.gp
```

| Fixture | Result |
| --- | --- |
| Degree 32, prime 449, root 24 | No words of energy one or two; 1,024 at energy three; profile degree eight and norm 449; relative class number 17 |
| Scrambled degree-64 extension | Two recovered integral orthogonal dimension-32 components, index-one sum; 2,048 shortest words |
| Scrambled degree-128 extension | Four such components; 4,096 shortest words |
| Degree 64, prime 4481, root 3107 | Energy-three word with profile degree 16 and norm 4,870,847; the height inequality proves nonprincipality |

The first three shell claims use exact rational ellipsoid enumeration. The last checks arithmetic and invokes the height and norm-two classification theorems for minimality; it is not a separate ambient enumeration. LLL proposes the finite replay's projectors. Their integrality, orthogonality, complete index-one span and shell counts are certified. The theoretical recognition algorithm covers inputs where those proposals fail.

The final marked-cubic comparison can use the stronger odd-denominator constant. A reduced quotient \(C/\bar C\) has no dyadic factor, so \(N C\) is odd. Its seventeenth-power unitary generator has denominator \((N C)^{17}\). The existing [odd-denominator shell bound](DENOMINATOR_SHELL_REFINEMENT.md) gives \(N C\ge1.23^{n/17}\), strengthening the valid \((7/2)^{n/136}\) bound. Marked cubic indices can thus grow exponentially while the recognized degree stays at most 32.

The new word criterion controls decoding of the whole lattice, including CVP and shells with other values. Its prime-descent component is classical. [Pan–Xu–Wadleigh–Cheng](https://arxiv.org/abs/2004.10278) Bounded energy alone does not bound the profile degree or prime cutoff. This theorem does not supply the missing weak vector for the rank-two hidden-frame problem.
