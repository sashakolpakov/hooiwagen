# Independent replay of exact-grade packing and quartic descent

Root independently ran both `python3 -B experiments/exact_grade_one_check.py` and `gp -q -f experiments/dyadic_four_squares.gp`. Both exited successfully. A separate agent audited the ambient enumeration code. These additions check different parts of the exact compiler; they are not an end-to-end run on a general hidden nonfree module.

## Complete ambient balls

| Supplied saturated plane | Degree | Source cap | Squared scale | Ambient words tested | Words satisfying the single check |
|---|---:|---:|---:|---:|---:|
| `(x,y,x+y)` | 4 | 6 | 1 | 100,281 | 1,129 |
| `(y,(2-X)y)` | 4 | 10 | 1 | 47,921 | 25 |
| `x=(1+i)y, z=x+y` | 2 | 2 | 8 | 23,793 | 9 |

The total is **171,995 ambient words**. On the ambient side the only membership test is the packed modular dot product. It does not reuse the source plane equations as a filter. An independent unary-theta convolution checks the ambient ball's cardinality. The source side uses explicit parametrizations and their exact source quadratic forms. Both sides share the underlying recursive integer-ball generator. The test compares complete signed sets at every grade, including grades where no word should occur, and verifies closure under the scalar shift.

The code certifies its split prime, root order, coefficient separation radix and field-norm bound. Thus this is a useful check of the one-check step and exact grading. The supplied planes are small and explicit. It does not implement the whole arbitrary-Gram-to-`6r` transformation, test a nonprincipal module, or benchmark a QP SVP algorithm. [Replay source](../../../../code/experiments/exact_grade_one_check.py) · [Proof of the one-check step](../../../EXACT_GRADE_ONE_CHECK.md)

## Quartic four-square recursion

The GP replay represents `4+zeta_16+zeta_16^-1` exactly through the real quartic tower. It makes four rational, two quadratic and one quartic call. The returned common rational denominator is `624781765044` and the exact sum of four squares equals the requested element.

A second supplied representation has a 1,339-bit rational denominator. One genuine LLL-selected reflection reduces the absolute algebraic denominator norm from 5,353 bits to 482 bits, after which exact approximation returns the same ordinary denominator above. The field-valued norm identities are checked exactly. The rational leaves use exhaustive four-square search on these finite values; they do not implement the asymptotic Las Vegas integer base algorithm. The latter's expected polynomial complexity comes from the cited prior theorem. [Replay](../../../../code/experiments/dyadic_four_squares.gp) · [Complexity audit](FOUR_SQUARE_COMPILER_AUDIT.md)

Together with the prior 1,536 exact energy comparisons and the separate twelve-step quadratic denominator replay, these checks support the algebra used in the compiler. Its general guarantee remains the mathematical proof. No quantum execution or general minimum-acquisition procedure was tested.
