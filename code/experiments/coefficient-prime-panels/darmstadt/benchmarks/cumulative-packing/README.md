# Whole-ideal packing bounds and counts of signed rotations

These certificates apply to the original Darmstadt power-basis coefficient metric. An upper bound here guarantees an integer word of the stated squared norm or less. Each orbit count is a lower bound on the number of distinct signed rotation orbits inside that same closed ball.

| Rank | Seed | Squared upper bound | Signed rotation orbits |
|---:|---:|---:|---:|
| 256 | 0 | 31,238,506 | 129 |
| 512 | 0 | 59,577,660 | 87,382 |
| 512 | 1 | 59,536,639 | 176,412 |
| 1,024 | 0 | 115,516,807 | 18,280,805,147 |
| 1,024 | 1 | 115,507,961 | 18,280,805,147 |

Use Python 3 with python-flint and assertions enabled. Both commands rebuild all five original HNF byte streams from their index and root and check their SHA-256 digests. The first rebuilds the three rational spherical polynomials and checks all 31, 63 and 127 critical points. The second also bounds each normalized polynomial on 256 angular intervals by exact Bernstein coefficients, then checks the two cases in the population proof. The proofs cover all possible squared minima. The commands use local files only.

```sh
python3 verify.py
python3 population.py
```

Radial weighting lowers the existence ceilings further. The orbit counts in the table use the squared radii displayed there. [Weighted calculation and verifier](radial.md)

## Integrated bound

In dimension n write the normalized Gegenbauer expansion as f=Σ cⱼPⱼ with cⱼ≥0 and c₀>0. The coefficients are checked by exact rational arithmetic. For an endpoint H≤1/2 put w(t)=(1−t²)^((n−3)/2)/(1−t)^n. The certificates verify that the running integral of wf from −1 through h is nonpositive for every h≤H. Isolating all sign-changing zeros of the two rational polynomial factors exhausts the critical points. The independent reader bounds the incomplete beta moments by a positive series, with a geometric tail bound and local interval bounds across each isolated zero.

On a two-ball lens let a be the hyperbolic cosine of the log ratio of the two radii. Changing variables from their product to the cosine t gives the equal-radius density w times ((1−t)/(a−t))^n, up to a nonnegative constant depending only on the separation and ratio. This multiplier is decreasing. At separation at least √(2(1−H)) every nonempty ray ends at h≤H. Integration by parts therefore makes each such lens contribute a nonpositive signed integral.

In a unit ball translated uniformly over a fundamental domain, let N count lattice points. Harmonic positivity gives a lower bound c₀N² for the sum of f over ordered pairs of directions to them. After scaling to minimum distance √(2(1−H)), all separated pairs have nonpositive integrated contribution and the diagonal contributes f(1) times the mean of N. Jensen’s inequality now bounds that mean by R=f(1)/c₀. Undoing the scale gives the upper bound 2(1−H)(P(n/2)!R)^(2/n)/π on the squared minimum, where P is the organizer determinant. The integer floor is verified with directed arithmetic.

The integrated method follows the spherical-to-Euclidean test-function construction of Sardari and Zargar. The five instances above use rational perturbations and an explicit certificate for the running integral. [New upper bounds for spherical codes and packings](https://link.springer.com/article/10.1007/s00208-023-02738-z)

## Population at the same radius

Put B one integer above the stated squared ceiling and m=n/2. Use scale √(2(1−H)/B) in the same integrated inequality. Differences of squared length at least B still have nonpositive integrated contribution. The remaining differences must collectively account for at least M−1, where M=(πB/(2(1−H)))^m/(m!PR). The strict positive slack at this integer B is checked for each HNF.

If the squared minimum exceeds the stored integer h, each remaining pair has half-separation at least a=√((1−H)(h+1)/(2B)). Its fractional lens volume is bounded above both by (1−a²)^m and by 2vₙ₋₁(1−a²)^((n+1)/2)/(vₙ(n+1)a), where vⱼ is the unit ball volume. Removing two inner balls of radius r costs at most 2r^n. On the remaining lens the cosine lies between 1−(1−H)/r² and the smaller of 1 and 1−2a²+(1−r)²/2. The 256-cell polynomial certificate bounds its positive contribution there. Dividing the slack by the resulting per-difference upper bound gives the count in this case.

If the squared minimum µ≤h, take the n linearly independent rotations of a shortest word. For each support and each pattern of positive coefficient magnitudes of squared sum k, all 2ˢ signs give distinct words of average grade kµ. For kh<B at least a fraction (B−kh)/(B−h) have grade at most B−1, since even a successful nonzero word costs at least µ and any failure costs at least B. Count sign pairs with integer rounding, sum patterns with k≤18, then divide by 2n and round up. Every nonzero signed rotation orbit in this dyadic field has size 2n. The smaller of the two certified cases proves each count in the table. In particular each displayed rank-1,024 ball contains at least 37,439,088,941,056 distinct nonzero vectors. The certificates supply their existence and population; finding coordinates remains a separate computation.

A bounded weight expressed in terms of the volume coordinate gives smaller existence ceilings on all five inputs. The orbit counts above retain their listed radii. [Volume weight, ceilings and offline verifier](volume_radial.md)
