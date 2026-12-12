# Exact finite coverage check

This protocol is written before running `count.py`. It tests the finite
consequence of `RELATIVE_DESCENT_CHAIN_COVERAGE.md`, not general SVP hardness.
Every chain is allowed arbitrary scalar recharts and arbitrary intermediate
dyadic degrees. Terminal degrees are fixed at 1, 2, 4, 8, 16.

For top degrees 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096:

1. Compute the exact relative class number using the generalized-Bernoulli
   resultant formula in the root `IDEAL_CLASS_MINIMUM.md`. Use recursive cyclic
   norms to evaluate the resultant. Check exact divisibility and agreement
   with FLINT's direct resultant through degree 128 and the six recorded
   values 1, 1, 1, 17, 359057, 10449592865393414737.
2. Compute and unconditionally certify the full base class numbers with PARI
   `bnfinit` and `bnfcertify` for degrees 2, 4, 8, 16. Degree 1 has class number
   1. Give each PARI process a 30-second timeout. A failed certification is a
   failed prerequisite, not a value to accept under GRH.
3. For top degree greater than 16, form the exact coverage upper bound
   C=4*sum_m h_m*2^(n/m). The class subgroup H has size at least
   h_minus/2^(n/2+1). Report the largest positive integer k for which
   C*2^(n/2+1+k)<=h_minus. If there is no such k, label the bound trivial.
4. Record exact integers, runtimes, package versions and hashes of the script,
   protocol and theorem sources. Avoid decimal conversion of intermediate
   resultants. No individual failed class is identified by this count.

No quantum routine, vector enumeration or general class-group computation at
the top degree is run. Fast resultant arithmetic and small-field certified
class numbers suffice. Passing the checks validates this finite computation;
it does not replace the theorem proofs linked above.
