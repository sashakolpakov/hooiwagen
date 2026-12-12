# Exact binary-row checks for short words in a Smith quotient

Alexander Kolpakov

The [Python replay](../../../code/research-audits/dyadic-single-row/check_smith_bit_cut.py) compares the minimum and the complete set of minimizing nonzero source words with direct signed-word enumeration. All 36 comparisons passed. They cover six fixtures at every integer squared-norm cap from 0 through 5.

```sh
python3 research-audits/dyadic-single-row/check_smith_bit_cut.py
```

For a check \(a_jx=d_jz_j\), the program expands the signed coefficients of \((a_j,-d_j)\) in binary and processes the rows from low to high. If a bit row reads \(v\) and the incoming carry is \(c\), the outgoing carry is \((c+v)/2\). It must be an integer. Each check starts and finishes with zero carry. A source variable pays its squared value upon its single introduction. Each slack variable is introduced in its own check, with \(|z_j|\le\lfloor\sqrt{DU}\rfloor\) at source dimension \(D\) and cap \(U\). Only a nonzero source value sets the nonzero flag.

The program materializes a table after **each individual variable introduction** and after each bit row. At each cut it selects a rationally independent basis of the unread rows restricted to the introduced variables. Its state stores their evaluations, the carry, and the nonzero flag. It reconstructs every required reading before advancing. Each state retains its least cost and all tied predecessors. Traceback checks the recovered source words and slacks against the original integer equations.

| Check | Minimum through cap 5 | Winners | Peak rational rank | Peak states | Singleton introductions attempted | Row reads attempted |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Degree 4, root 2 modulo 17 | 5 | 8 | 2 | 95 | 425 | 338 |
| Moduli 4 and 8 | 3 | 2 | 3 | 153 | 321 | 259 |
| Modulo 64, fractional reconstruction | 2 | 2 | 3 | 68 | 438 | 138 |
| Three source columns all zero | 1 | 6 | 1 | 7 | 39 | 21 |
| Two source coordinates, no checks | 1 | 4 | 0 | 2 | 15 | 2 |
| One check, no source coordinates | empty | 0 | 1 | 1 | 1 | 2 |

For the joint check the rows are \((1,1,2,0)\bmod4\) and \((0,1,-2,1)\bmod8\). The first and fourth input axes generate the two quotient factors. Each separate kernel has minimum 1. The joint winners are exactly \(\pm(1,-1,0,1)\). For the modulus-64 row \((23,11,13,23)\), the unread coefficient rows at bits 1, 2, and 3 recover the row on bit 4 by adding the first two, subtracting the third, and dividing by two. The program checks that every reconstructed value is integral.

Across all caps the program charged **5,067 transition attempts**, comprising 3,070 introductions and 1,997 row reads. It discarded 836 for exceeding the energy cap, 954 for odd intermediate sums, 198 for nonzero terminal carries, and 120 because a cheaper record already occupied that state. The other 2,959 attempts created a state, lowered its cost, or added a tied predecessor. The script prints the rank and occupied state count at every cut for cap 5. Complete traceback serves here as a finite validation of ties.
