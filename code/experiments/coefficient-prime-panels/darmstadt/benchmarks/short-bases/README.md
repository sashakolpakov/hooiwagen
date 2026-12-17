# A qualifying whole integral basis exists on each of four original inputs

Each official dyadic Darmstadt ideal below has an ordinary integral basis of its **entire** lattice with every row strictly below the Approx-SVP cutoff. This is an existence consequence of the previously proved whole-ideal minimum ceilings. No short basis is retrieved here.

| Original rank | Seed | Proved squared first ceiling $U$ | Squared ceiling on every row of some whole basis $nU/4$ | Organizer squared cutoff |
|---|---:|---:|---:|---:|
| 512 | 0 | 59,525,669 | **7,619,285,632** | 274,772,303,847 |
| 512 | 1 | 59,484,683 | **7,614,039,424** | 274,583,112,094 |
| 1,024 | 0 | 115,466,117 | **29,559,325,952** | 1,098,602,858,018 |
| 1,024 | 1 | 115,457,274 | **29,557,062,144** | 1,098,518,724,127 |

The [proof](proof.md) starts with the independent rotations of a shortest word. At each step it extends an integral basis of the intersection of the ideal with the span of the rotations used so far. This gives squared Gram–Schmidt lengths at most $U$ and ordinary squared row lengths at most $nU/4$. The short-vector-to-basis conversion is classical. [Gentry, Peikert and Vaikuntanathan, Lemma 2.1](https://web.eecs.umich.edu/~cpeikert/pubs/trap_lattice.pdf)

The standard-library checker reconstructs the original HNF identities, verifies the organizer cutoffs with integer arithmetic and applies the basis bound. To check the hashes of the preceding packing certificate as well, run:

```sh
python3 -B verify.py --whole-four ../whole-four
```

The upper bounds used here come from the [whole-ideal packing replay](../whole-four/README.md). The signed coordinates of a qualifying basis remain unknown on these four inputs. [Input data](inputs.json) · [Numerical results](checked.json) · [Review scope](review.md)
