# A single residue test on three attained rank-256 words

In the full rank-256 organizer ideal, let \(J\) be the enlargement of the public word ideal by 188,203,212,300,296 cosets. An integral polynomial annihilates every fractional residue of \(J\) in the multiplier coordinates. For any translate, all coefficients after multiplication by that polynomial therefore have prescribed fractional parts. A positive lower Fourier bound converts the sum of their squared distances to integers into a lower bound on the squared length of every word in that translate.

Three later original words of squared lengths 551,050,234, 546,724,354 and 467,271,775 supply 1,536 disjoint signed translates of \(J\). The same fixed polynomial excludes a shortest word from all of them, at the verified full-ideal packing ceiling 31,197,725. They account for 289,080,134,093,254,656 distinct cosets of the earlier public word's principal ideal. The complete quotient by \(J\) still has 1,035-bit order.

Run `python3 -B verify.py` with python-flint and assertions enabled. The checker reconstructs the organizer HNF, the two public generators, the three attained words, the exact quotient order and the Fourier inequalities. It also replays a separate finite-group moment estimate. [Small offline input](data.json.gz) · [Verifier](verify.py)
