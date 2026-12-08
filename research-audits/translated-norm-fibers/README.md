# Exhaustive audit of two exact translated norm readings

For dyadic field degree n and k=1,2,3 fix R=ℤ[X]/(Xⁿ+1), Y=X², S=ℤ[Y]/(Y^(n/2)+1) and τX=−X. The input is an ordered pair of readings N(z),N(z+1) modulo M=2^(2k) in S. Each nonempty fiber below lists all physical residues z modulo q=2^k in R compatible with that exact pair. Both zero and nonunits were retained.

| n | k | No compatible residue | One | Two |
|---:|---:|---:|---:|---:|
|4|1|240|16|0|
|4|2|64,000|256|1,280|
|4|3|16,424,960|4,096|348,160|
|8|1|65,280|256|0|
|8|2|4,289,331,200|65,536|5,570,560|
|8|3|281,108,461,649,920|16,777,216|366,498,283,520|

Writing z=a+Xb gives N(z)=a²−Yb² and N(z+1)−N(z)=2a+1. The difference fixes a modulo M/2, hence fixes both a modulo q and a² modulo M. Independently of a, solving the first reading then amounts to a square fiber for b, since Y is a unit. Enumerating all b modulo M/2 is exact: replacing any b by b+(M/2)c preserves its square modulo M. Every realizable reading pair corresponds to one a modulo M/2 and one attained square value, and every input pair (a,b) modulo M/2 has 2ⁿ lifts to the fine input space. If b₁²≡b₂² mod M, then (b₁−b₂)(b₁+b₂)∈4ᵏS. There is one prime above 2 in S. By its additive valuation one factor must be in 2ᵏS, giving b₁≡±b₂ mod q. Both signs lift to the same readings. Thus any two residues in a fiber are related by τ. The proof is independent of the finite counts.

All six cases completed with no timeout or counterexample. The 1,053,780 enumerated square inputs included 702,480 repeats of a square value. Direct multiplication of the original norms on all 131,328 fine inputs in the three smallest cases independently reproduced both the low-residue histogram and the histogram of fine-input multiplicities. The other cases used the exact decomposition above. The largest pair space has 2⁴⁸ elements. The total subprocess wall time across the six cases was 1.00 s. All fine-input multiplicities and missing counts are retained in result.json. This is a conditional decoder check given both correct readings of the same z.

Run from any directory with a NumPy-enabled Python and assertions active. The driver checks its source hash against the protocol. The protocol SHA-256 before the first run was 5d9a980283d94acac98297d337bd3b3ba3314bcc850519fc092c2c3680a6cecc.
