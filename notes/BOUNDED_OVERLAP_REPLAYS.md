# Evidence from bounded-energy signed overlaps

The first rectangular overflow sufficed to certify the true minimum at degrees eight and sixteen using the original native lattice. In degree sixteen a difference of two arms of the graded walk supplied a minimum before any complete walk at the winning cap had been listed. The lower-cap decisions still required individual walks. The construction and the general diamond bound are described in [Bounded overlap diamonds](BOUNDED_OVERLAP_DIAMONDS.md). The [exact replay](../code/experiments/bounded_overlap_diamonds.py) reports the costs at each cap.

## Input order and decisions

The native inputs use a dual row selected by exact LLL and all its consecutive signed rotations. HNF triangularizes the resulting reading basis. The scalar frontier cap is three in both native runs, so their first oversized level consists of two consecutive readings. The setup includes the integer basis transformations, the first-layer comparisons, and recovery of each surviving literal two-symbol window. The native inputs and the row selection procedure come from [Rectangular prefix overflow](RECTANGULAR_PREFIX_OVERFLOW.md).

For row-vector physical coordinates $x$, let $R$ be the rational matrix giving the complete reading $xR$. With $l,u$ certified eigenvalue bounds on $RR^t$, the integer walk grade is at most $\lfloor uB\rfloor$ at physical cap $B$. The tests use exact rational leading principal minors on a dyadic mesh. The native coefficient frame gives $l=u=1$ and reading lattice index $p$ in these coordinates. The runs instead use the original short native dual frames and pay their measured distortion. No additional rational-frame balancing or rescaling is assumed.

| Input $(n,p,\omega)$ | Physical incumbent | Prefix widths and edges | Comparisons | Literal windows | Certified $(l,u)$ | Reading index |
|---|---:|---|---:|---:|---|---:|
| $(8,3217,279)$ | 12 | $3,7$, 10 edges | 30 | 7 | $(1845/65536,14869/32768)$ | 1 |
| $(16,1153,194)$ | 4 | $3,9$, 12 edges | 58 | 9 | $(1863/16384,104747/65536)$ | 4 |

For each cap, the algorithm counts paths by starting overlap, ending signed overlap, and exact grade. Ancestor bit sets identify reachable pairs joined by two different paths. A longest-chain computation selects serial diamonds. It also tests differences of a stored prefix and another incoming prefix at a common vertex that can reach the required signed terminal. Both paths use the same suffix. For each candidate difference it clears the precise denominators of that difference in the integral reading basis and verifies the resulting physical word. A cell whose paths exceed the specified listing budget remains unresolved if these tests fail. The four runs below complete their stated decisions.

## Native results and costs

* **Degree eight.** Cap 10 has 769 signed paths through reading grade four and their direct membership and energy checks prove absence. At cap 11, listing 97 paths gives a word of energy 11. All 16 original minima have squared reading norm three. A difference of two equal-grade arrays has even squared reading norm, so the arm test alone could not return this shell. Ranks index the 16 distinct signed rotations of the returned word.
* **Degree sixteen.** All 34,113 signed paths through reading grade four are checked at physical cap three and none gives an affordable native word. At cap four, 762 DAG vertices and 1,941 edges encode 686,401 signed walks through grade six. Five serial-arm probes and 68 additional merging-arm probes find a native difference of energy four and residue order one. No complete path is listed at this cap. Its 32 signed rotations are indexed and inverted exactly.

The ledger below sums over all physical caps starting at one, including repeated grades. An order probe uses a cached sparse array key. The decisions do not build a quotient-residue dictionary. The per-cell path listing limits were 5,000 at degree eight and 50,000 at degrees sixteen and thirty-two. These finite replay budgets do not bound the required listing cost on general inputs. The positive-definiteness search used 35 tests at degree eight and 40 at degree sixteen. The independent ambient sphere audits were run after the overlap decisions.

| Input | Graded vertices / edges | Signed paths counted / individually listed | Serial / additional arm probes | Distinct order tests | Independent sphere nodes |
|---|---:|---:|---:|---:|---:|
| Degree eight | 1,671 / 2,766 | 3,339 / 2,667 | 102 / 1,254 | 799 of order one | 105,153 |
| Degree sixteen | 1,962 / 4,596 | 725,540 / 39,139 | 40 / 1,815 | 15,018 of order one and 19,104 of order two | 121,329 |

## Matching halves after all tested individual differences miss

The tight-frame construction can change the cost of membership dramatically on the same native prime. At degree eight and \(p=3217\) the frame generated from the rational construction has index and exponent 1,946,114. With frontier cap three the first position already overflowed, and at the sharper measured score cap 69 the graph counted 94,979,777 signed walks. All 2,069 distinct differences from the serial and reference-arm tests had order 973,057. Their smallest tested native multiple had energy 341,427,213,217.

Using the same one-position window and original incumbent 12, the two half-walk tables each contained 23,297 affordable halves in 18,243 distinct residues. There were 51,714 half-prefix visits in total and 349 pairs with matching residues. After enforcing the joint grade, physical membership, nonzero flag and original energy cap, exactly 32 native words remained. They support a uniform, reversibly indexed initial state. Independent physical enumeration found that 16 of them attain 11. Its ground probability is therefore \(1/2\), with no choice of a winning residue. The limiting cost here is the number of half-walk prefixes and compatible pairs. [Tight-frame state replay](../code/experiments/tight_frame_half_walk_state.py)

## Homogeneous parity controls

In degree $n=32$, first require each four equally spaced physical coefficients to agree modulo two. This signed-rotation-stable ideal has index $2^{24}$ and quotient exponent two. The coordinate frame is isometric. The supplied HNF yields cap four. With frontier cap one, the first reading already overflows at width three. Five edges and five prefix comparisons give five literal windows. At cap three, all 41,729 signed walks are listed and excluded. At cap four, four serial-arm probes suffice after counting 617,153 walks in 158 vertices and 461 edges. The frame-and-order inequality certifies the hit, and a word of energy four is recovered. Across all caps the run builds 445 vertices and 1,115 edges, counts 660,996 signed walks, lists 43,843, and makes 14 serial and 610 additional arm probes. Seven distinct tested arrays have order one and 41,728 have order two. Every unit array is accepted by the one-site window at grade one, so the full walk-image index here really is $2^{24}$.

The second control requires all reading coefficients $y_i$ to agree modulo two, of index $2^{31}$, and uses physical coordinates $x=(1+X+X^2+X^3)y$. Physical LLL supplies cap eight. At width eleven the one-site overflow has eleven HNF edges and 90 comparisons. A grade-one graph of 65 vertices and 127 edges counts 65 paths. One serial-arm probe and two additional probes encounter two arrays of order one and one of order two. The latter arm difference is $1-X$ in the reading coordinates. Its checked native multiple has physical coordinates $2(1-X^4)$ and energy eight. The program verifies on the input generators that every physical word has even coordinates and coordinate sum divisible by four. Hence $x/2$ has even coordinate sum, proving the nonzero energy lower bound eight. This lower bound is separate from the grade-one search. The controls illustrate small actual order at a large index. The known structure also supplies elementary direct solutions.

Run the four checks with

```sh
python3 experiments/bounded_overlap_diamonds.py
python3 experiments/bounded_overlap_diamonds.py --degree 16 --limit 3 --path-budget 50000
python3 experiments/bounded_overlap_diamonds.py --degree 32 --limit 1 --path-budget 50000
python3 experiments/bounded_overlap_diamonds.py --degree 32 --order-two-control
```
