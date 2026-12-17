# Original rank-128 squared minimum intervals

| Official conductor-256 seed | Lower | Signed upper | Complete tree visits | Production / independent kernel CPU s |
|---|---:|---:|---:|---:|
| 0 | 2,200,001 | 8,757,825 | 1,029,888,980 | 48.90 / 69.54 |
| 1 | 2,000,001 | 14,426,709 | 2,383,035,516 | 123.06 / 162.89 |

Each lower bound covers every nonzero vector of the original ideal. The seed-zero upper is the 2013 word of Ishiguro, Kiyomoto, Miyake and Takagi. On seed one a stock BGJ1 lift on the first 112 rows of a warm physical BKZ54 basis improved the earlier 15,030,063. The winning transient arrived between 59.05 and 68.95 solver CPU seconds. The terminal-only minimum was 14,971,389. The verifier reconstructs the improved signed word from its 112 coefficients and checks its original HNF. Exact minima remain open. [Signed data and original timings](full-results.json)

Run the following commands from this directory with Python, python-flint and a C++17 compiler.

    python3 -B verify_full.py 0
    python3 -B verify_full.py 1

The verifier regenerates and hashes both literal organizer HNFs. For each supplied full basis it checks determinant, original membership and the signed upper witness. An exact Gram inequality bounds one triangular form by the physical norm in every orientation. A second inequality bounds the sum of a second form over the 128 signed-power orientations, so at least one rotation of each word passes its budget. The first inequality holds at this same rotation. Integer bounds on all coordinates follow from the inverse of the first form. The reader exhausts the resulting closed integer tree up to sign and counts only zero at the stated cap. The default run independently recomputes every branch. The option `--prepare-only` checks the geometry, signed word and tree input digest. The fitted forms and reduced bases are supplied. [Integer reader](enumerate_full.cpp) · [Verifier](verify_full.py) · [Whole-input endpoints](../whole-ideal-current.json)

The earlier seed-zero quotient proof through 2,165,000 uses 96 coefficient readings and a separate physical Schur bound. It remains replayable with `python3 -B verify_physical.py` and visited 1,812,787,409 nodes. [Earlier quotient receipt](result.json)
