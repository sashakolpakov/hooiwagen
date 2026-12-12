# Reciprocal two-place list-decoding replay

The example uses $n=8$, $p=31$, $k=1$, and the primitive 16th root $7+13i$ in the field with $i^2=-1$. A word chooses one signed position from each block `{0,5,6,7}, {1}, {2,3}, {4}`. A negative sign adds 8 to the reported exponent. At least three of the four signed exponents must lie in the menu `{0,1,9,2,3,4,12}`. The one public syndrome is the sum of the four locators. Its Frobenius conjugate gives the inverse-power sum. The list bound here is $3^2>7(4-2-1)$.

The decoder moves the finite and infinite expansions to $Z=-1/2$ and $Z=0$ by substituting $T=2+1/Z$. It combines two length-three jets by the Chinese remainder theorem and reduces the two polynomial rows. It then interpolates the paired projective points with multiplicities, using Hasse derivatives over the quadratic field. The implementation computes all bounded-degree rational roots using both affine charts, lifting the roots of univariate polynomials in the residue field one power-series coefficient at a time. Each recovered ratio is substituted into the full interpolating polynomial and checked against the physical locator, syndrome, and list constraints. A negative cofactor degree instead forces a single projective direction. The decoder receives no list of physical words.

The reference check constructs all 128 physical four-letter words separately. A second check tests the odd infinity sign on the 448 signed triples on distinct positions. It checks the two jets directly and does not apply the four-letter list decoder to those triples. The full option compares every recovered set with the reference for each of the 961 possible syndromes in this field.

Run from the repository root with Python 3 and python-flint 0.9.

```sh
python3 -B research-audits/lee-local-density/rational-list-replay/reciprocal.py --all-syndromes --workers 6
```

The default run checks the positive, negative and forced-direction targets named in the [recorded output](../../../../code/research-audits/lee-local-density/rational-list-replay/reciprocal-results.txt). This is a finite arithmetic replay for $k=1$.
