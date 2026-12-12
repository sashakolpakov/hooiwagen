# Exact replay of the sparse cyclic-syndrome trellis

Alexander Kolpakov

For integer weights \(a_1,\ldots,a_N\) and a cyclic group of order \(q\), the program returns a nonzero integer word of least squared coefficient norm satisfying \(\sum a_i x_i=0\pmod q\) through a supplied cap. It also records the least nonzero-prefix cost and one witness at every syndrome that admits an unrestricted suffix. Run the [standard-library Python implementation](../../../code/research-audits/dyadic-single-row/check_sparse_syndrome_trellis.py) from the repository root.

```sh
python3 research-audits/dyadic-single-row/check_sparse_syndrome_trellis.py
```

At a step of weight \(a\), the program groups predecessor syndromes by their cosets of \(\langle a\rangle\). In each coset it solves the suffix congruence as one arithmetic progression in the cyclic coordinate. A predecessor of cost \(c\) contributes an interval of radius \(\lfloor\sqrt{B-c}\rfloor\). It merges the intervals, splitting at the wrap, and visits only progression points in their union. Three translated copies of each predecessor suffice for the lower envelope of the quadratics \(c+(y-u)^2\). This last step uses the one-dimensional squared distance transform with integer breakpoints for traceback. At syndrome zero a separate calculation compares a previously nonzero word with the first nonzero multiple of the cyclic order. The empty prefix remains available at zero cost. [Felzenszwalb and Huttenlocher, Algorithm 1](https://www.theoryofcomputing.org/articles/v008a019/)

The earlier joint-syndrome search gives the sparse cyclic update, its extension to Smith coordinates and a radix family with a proved state bound. Its Python implementation already checks the cyclic envelope. This replay adds the explicit union of wrapped intervals intersected with the allowed suffix progression, layer-by-layer witness checking, and the large composite CRT control. [Sparse cyclic updates with all orders retained](../../JOINT_SYNDROME_SEARCH.md#sparse-cyclic-updates-with-all-orders-retained) · [A proved radix family](../../JOINT_SYNDROME_SEARCH.md#a-proved-radix-family) · [Earlier implementation](../../../code/experiments/joint_syndrome_sparse.py)

## Independent comparisons

The reference enumerated every signed prefix with squared norm through the cap. Across **136 cases and 610 layers**, every stored syndrome and minimum energy agreed. The test independently checked the returned witnesses by recomputing their norm and syndrome. It encountered 638 intervals crossing the cyclic boundary before merging. The fixtures included zero weights, non-surjective weight lists, the trivial group, and 96 reproducible random inputs.

| Dyadic coefficient check | Caps | Least nonzero squared norm through each cap |
| --- | --- | --- |
| Degree 4, root 2 modulo 17 | 0, 1, 2, 3, 4, 5, 8, 11 | empty, empty, empty, empty, empty, 5, 5, 5 |
| Degree 8, root 8 modulo 97 | 0, 1, 2, 3, 4, 5, 8, 11 | empty, empty, empty, empty, 4, 4, 4, 4 |

## Large numerical caps

Set \(a=2^{1024}\). For weights \((a,a+1)\) modulo \(a(a+1)\), reduction modulo each coprime factor gives the exact source lattice \((a+1)\mathbb Z\oplus a\mathbb Z\). Its minimum is \(a^2\). The modulus has 2,049 bits.

| Cap | Result | Progression points visited across both steps | Nonzero states after each step |
| --- | --- | ---: | --- |
| \(a^2-1\) | empty | 2 | 0, 0 |
| \(a^2\) | \((0,a)\), up to sign | 2 | 0, 1 |
| \((a+1)^2\) | \((0,a)\), up to sign | 2 | 1, 1 |

A separate degree-two dyadic test used the unit weights \((1,a)\) modulo \(a^2+1\), where \(a^2=-1\) in the quotient. At cap 9 it visited eight progression points and certified emptiness, in agreement with independent signed-word enumeration. The work in these tests depends on occupied prefix states and interval intersections. General inputs can have many such states.
