# Signed vectors in the original Darmstadt ideals

The coefficient of X^j is entry j of each vector, starting at zero. All squared lengths use the ordinary Euclidean metric on those integer coefficients.

| Rank | Seed | Verified squared length |
|---:|---:|---:|
| 128 | 0 | 8,757,825 |
| 128 | 1 | 15,030,063 |
| 256 | 0 | 467,271,775 |
| 512 | 0 | 505,776,281,426 |
| 512 | 1 | 575,923,014,045 |
| 1,024 | 0 | 3,329,214,499,915,031,246,554 |
| 1,024 | 1 | 3,263,110,470,628,964,678,670 |

Run `python3 -B verify.py` in this directory with standard Python. The verifier reproduces every byte of each organizer HNF from its determinant and evaluation root, including the challenge parameters in the footer. It checks the SHA-256 digest, evaluates the signed word at that root modulo the determinant and recomputes the integer sum of squares. [Signed coordinates](words.json) · [Verifier](verify.py)

The rank-128 seed-zero length was already attained by Ishiguro, Kiyomoto, Miyake and Takagi in 2013. The seed-one word came from a stock sieve on a reduced basis of its own organizer ideal. At rank 256, the first 134 rows of the acquired basis gave a determinant-based existence ceiling of 542,253,163, below the incoming word at 546,724,354. Pump-and-jump reduction of that section took 190.04 process CPU seconds. A subsequent sieve on its first 112 rows emitted the word at 467,271,775 by 62.77 further sieve CPU seconds. Reading only the final database gave 571,210,900. The original rank-256 minimum remains open. [First shell in a proper subideal of the new word](../rank256-record-shell/README.md)

The larger-rank results also preserve the signed outputs from the sieve. The two rank-1,024 words are from different seeds and each passes its own organizer check. Earlier attained values and their acquisition times remain available. [Earlier signed records](../attained-words/README.md) · [Whole-ideal existence ceilings](../cumulative-packing/volume_radial.md)

At rank 512 the determinant rule selected the first 146 rows on both seeds. The pump took 184.06 and 183.65 process CPU seconds. The best subsequent stock lifts cost 631,389,422,083 and 667,156,072,266, above both incoming lengths. On the same inputs the stock sieve before pumping reached 559,173,978,399 and 575,923,014,045. Each comparison used the front and final 112-row windows of the chosen section. [Gram determinants, run hashes and times](rank512-repeat.json)
