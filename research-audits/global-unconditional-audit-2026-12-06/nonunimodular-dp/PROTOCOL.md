# Frozen nonunimodular finite-index controls

Freeze two rational Euclidean lattices at squared cutoff B=5:

* `(1/5) [[3,-4],[4,3]] diag(2,1) Z^2`, predicted a=5, b=10.
* `(H4/2) diag(1,1,1,2) Z^4`, with the symmetric Sylvester
  Hadamard matrix displayed in check.py, predicted a=2, b=4.

Use no existing solver imports and no floating arithmetic. Check the integer
intersection by every residue class modulo the denominator of the inverse
basis; acquire denominator cosets independently from residues of original
basis coordinates. Compare the exact cost/syndrome recurrence with complete
ordinary-coordinate enumeration using the independently computed diagonal
Gram. Compare all actual rational vectors as well as theta counts.

At every prefix, verify that cost h determines the norm character h/D.
Enumerate each character fiber in the integer quotient and check its size
gcd(D,2)b/D. Record the even example's zero-cost moves and the failure of
the smaller b/D bound. These are finite controls of the new lemma, not a
general solver or a complexity benchmark. The source and this protocol
are written before execution and hashed in the resulting record.
