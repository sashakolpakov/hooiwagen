# Modular simulation with a bounded integer output

Analytical lemma, 9 December 2026. Root proposed the bit-cost repair while auditing arithmetic Nullstellensatz construction; the proof auditor independently reached and checked the same modular-simulation argument. The lemma below is separate from the additional interfaces required by a particular elimination algorithm. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Exact arithmetic interface

Let an algorithm over Q take rational input of bit length at most beta, use at most S arithmetic operations and tests, and have only addition, subtraction, multiplication, division by a nonzero value, and equality-to-zero tests as its numerical operations. Its other control and bookkeeping must have polynomial cost in S and the written input. All sampled rational constants have bit length at most kappa; sample the original random tape independently of the simulation prime. Polynomial identity tests, if present, must already be implemented by bounded arithmetic evaluation on that tape. No ordering test, integer-part operation, factorization oracle, or unpriced algebraic-number operation is included in this interface.

Suppose that on a successful exact execution the designated output b is an integer with |b|<2^H, where H is an explicitly available bound. Intermediate rational heights need not have a polynomial bound. There is a randomized simulation that recovers that same b with additional failure probability at most epsilon, in expected time polynomial in S,H,beta+kappa,log(1/epsilon). It is a bounded-error simulation, not an exact certificate-verification procedure.

## 2. Prime selection and the correct branch

Fix the original random tape. Write a rational intermediate value as an unreduced numerator/denominator pair. If both input pairs have binary lengths at most h, each allowed arithmetic operation creates a pair of length at most 2h+2. Consequently all pairs on the exact rational branch have length at most

    H_big = 2^(S+2) (beta+kappa+2).                         (1)

Include every input denominator, intermediate denominator, nonzero value tested for zero, and nonzero divisor in a list of integers whose prime divisors would cause a discrepancy. The total logarithm of their absolute product is O((S+input_size) H_big); input_size is included in the written-data and operation bound. Thus there are at most that many distinct bad primes. This argument counts the actual exact branch after fixing the tape, rather than all possible branches.

Choose a uniform random prime p in [2^(L-1),2^L), using independent rejection sampling and a polynomial-time primality test. An elementary prime-counting lower bound gives Omega(2^L/L) primes in this interval for sufficiently large L. Taking

    L >= H+2 + C(S+input_size+log(beta+kappa+2)
                        +log(1/epsilon)+1)                 (2)

with a sufficiently large absolute C makes the probability of a bad prime at most epsilon. Prime generation has expected polynomial cost in L; it scans random L-bit integers, not all integers in the interval. This argument is unconditional.

At any prime outside the bad set, induction on the computation shows that every zero test has its exact rational answer, every denominator is invertible, and every arithmetic value is the reduction of the exact rational value. Thus the simulated computation follows exactly the same branch. The extra probability bound holds for each original random tape and hence after averaging over it, independently of the original algorithm's success probability.

## 3. Recovering the small output and pricing failures

Since p>2^(H+1), the unique representative of the simulated output in (-p/2,p/2] is exactly b on a correct successful branch. It is unnecessary to reconstruct any large intermediate rational or to expand a polynomial certificate. The field operations cost polynomially in L. Their number is S, and the control and tape generation have the stated cost. If the exact algorithm's failure probability is delta, the simulation succeeds with probability at least 1-delta-epsilon.

For an adaptive search with an explicit bound Q on the number of arithmetic calls, assign additional simulation error epsilon_total/Q to each call. The extra prime bit length is O(log Q+log(1/epsilon_total)). Incorrect calls can be stopped at their stated operation budget; overlarge search trees can likewise be stopped at the proved successful-run size bound. These cutoffs yield a bounded-runtime error outcome rather than silently uncharged work. They must not be interpreted as mathematical exclusion certificates.

## 4. Application requiring separate interfaces

If an arithmetic elimination algorithm on s integer polynomials of degree d in N variables has S=(s d)^{O(N)} rational-operation cost and produces a nonzero integer c in their integer polynomial ideal with H=(s d)^{O(N)} poly(beta), the lemma prices c in the same singly exponential dimension class with a fixed polynomial input-height exponent. Its prime divisors can then be factored within that bit budget by the already used quantum factoring interface. On the successful branch every characteristic in which the original polynomial system has a solution divides c.

The final-height estimate alone does not supply the arithmetic algorithm. An application must separately establish a rational-operation construction of the particular small c, handle arbitrary inconsistent input systems, and price algebraic-closure feasibility at every finite characteristic. The proposed primary sources are [Hagele--Morais--Pardo--Sombra, *On the Intrinsic Complexity of the Arithmetic Nullstellensatz*](https://www.maia.ub.es/~sombra/publications/intrinseco/arn.pdf), Sections 5--7 and Theorem 2, and [Giusti--Heintz--Sabia, *On the efficiency of effective Nullstellensatze*](https://doi.org/10.1007/BF01200407), Sections 1.2 and 2. Neither interface is strengthened merely by citing this lemma. The separate [singly exponential elimination companion](SINGLY_EXPONENTIAL_BIT_ELIMINATION_AND_LOGARITHMIC_MODEL_READERS.md) proves the specific application with these additional interfaces.

Full analytical coverage through (2), Sections 1--4. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
