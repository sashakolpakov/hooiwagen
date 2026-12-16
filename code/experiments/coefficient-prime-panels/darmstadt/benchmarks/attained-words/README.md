# Signed words on the four original high-rank inputs

Run `python3 verify.py` with the Python standard library. The program reconstructs every organizer HNF row and its footer from the original determinant and evaluation root, checks the pinned byte digest, and verifies the signed coordinates by modular evaluation and an integer sum of squares. All four vectors are in [words.json](words.json).

| Rank | Seed | Attained squared length | Sieve CPU seconds |
|---:|---:|---:|---:|
| 512 | 0 | 557,812,227,291 | 34.84 |
| 512 | 1 | 575,923,014,045 | 34.81 |
| 1,024 | 0 | 3,926,904,124,146,685,777,847 | 31.45 |
| 1,024 | 1 | 3,815,561,556,869,463,569,637 | 138.74 |

The times cover the recorded 112-dimensional BGJ1 solver runs on prepared bases. The rank-512 seed-zero run moved its previous word to the first row of the same lattice. The rank-1,024 seed-zero run used 16 rotations of an anchor with 96 additional head rows. All lengths use the organizer's ordinary coefficient metric. The four ambient minima remain open.
