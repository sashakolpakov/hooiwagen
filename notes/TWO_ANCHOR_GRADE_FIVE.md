# Testing the two-anchor conductor lines at squared energy five

Six inputs in the two published degree-64 panels have minimum five. We fixed all six before running the higher-energy test, kept the original energy-six anchor pool, and priced both stages on every input. A full single-anchor line contained a minimum on five inputs. On the sixth, at prime 70657, neither stage reached any of the 21 minimum orbits. [Construction and original panels](TWO_ANCHOR_SUBLINE_RENEWAL.md) · [Exact higher-energy replay](../code/experiments/two_anchor_grade_five.py)

The new test uses the same \(Y=X^2\), lower field \(F=\mathbb Q(Y)\), and ordered anchor pair construction as the earlier replay. For each prime \(p\), the native condition is \(f(\omega)=0\bmod p\) at the least positive root of order 128. The anchor scan visits 575,424 even words and retains exactly the previous anchors. Every ordered pair is considered even if a single line has already succeeded. Both stages price the complete grade five on their regular lines.

| Prime | Root | Anchors | Single anchors with a hit | Regular ordered pairs | Pairs with a hit | All minimum orbits | Single-line orbits | Additional pair orbits | Additional mixed orbits |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 68993 | 1133 | 146 | 3 | 21166 | 0 | 22 | 3 | 0 | 0 |
| 69761 | 2815 | 120 | 2 | 14280 | 450 | 28 | 2 | 3 | 0 |
| 70657 | 315 | 129 | 0 | 16510 | 0 | 21 | 0 | 0 | 0 |
| 72577 | 53 | 139 | 5 | 19174 | 328 | 25 | 3 | 3 | 0 |
| 76289 | 704 | 128 | 1 | 16256 | 208 | 24 | 1 | 1 | 0 |
| 76673 | 1497 | 128 | 3 | 16256 | 160 | 25 | 3 | 1 | 0 |

An orbit consists of the 128 signed rotations of an original word. A mixed orbit has nonzero components in both \(F\) and \(XF\). All eight additional orbits lie on the pure axes, so the original lower-field axis test already makes them accessible. In particular the 450 successful pairs at 69761 give just three additional orbits.

## Complete line prices on this grade

On the missed input, pairing two sublines from four distinct anchors recovers three of its 21 orbits. This broader search was developed after the six-input test. [Complete four-anchor replay](FOUR_ANCHOR_SUBLINE_SEARCH.md)

For a mixed word of cost five, the lighter component costs one or two. Normalize the **whole word** by a signed power of \(Y\). The lighter component then becomes \(1\) or one of \(1\pm Y^j\), \(1\le j\le16\). For each orientation the complementary component must have the remaining cost, three or four. At cost four the replay includes both signed four-site words and all magnitude-two singletons.

A prime-independent filter enumerates 617,152 nonzero half-words through cost four and stores only their auxiliary modular evaluations, separately by energy. Each prospective line requires at most 66 lookups. After a modular hit, the exact field quotient of the line and the normalized light component determine the only possible complementary word. The replay checks integrality, exact cost, the original native row, and exact characteristic-zero line incidence. It also handles auxiliary zero coordinates and singular reductions. For a pure word, normalized ordered-support joins find every native axis representative, including those with a magnitude-two digit. A separate original 64-coordinate count confirms each first shell after completing the line search.

Run `python3 experiments/two_anchor_grade_five.py` from the repository root with python-flint installed. The replay asserts the table and prints the number of lookups, positive modular filters and exact field ratios for each input. These are fixed-grade costs. The result gives no coverage bound as the minimum grows.
