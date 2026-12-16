# Signed vectors in the original Darmstadt ideals

The coefficient of X^j is entry j of each vector, starting at zero. All squared lengths use the ordinary Euclidean metric on those integer coefficients.

| Rank | Seed | Verified squared length |
|---:|---:|---:|
| 128 | 0 | 8,757,825 |
| 128 | 1 | 15,030,063 |
| 256 | 0 | 467,271,775 |
| 512 | 0 | 489,983,142,723 |
| 512 | 1 | 575,923,014,045 |
| 1,024 | 0 | 3,128,618,261,026,091,563,594 |
| 1,024 | 1 | 3,202,581,355,953,633,221,191 |

Run `python3 -B verify.py` in this directory with standard Python. The verifier reproduces every byte of each organizer HNF from its determinant and evaluation root, including the challenge parameters in the footer. It checks the SHA-256 digest, evaluates the signed word at that root modulo the determinant and recomputes the integer sum of squares. [Signed coordinates](words.json) · [Verifier](verify.py)

The rank-128 seed-zero length was already attained by Ishiguro, Kiyomoto, Miyake and Takagi in 2013. The seed-one word came from a stock sieve on a reduced basis of its own organizer ideal. At rank 256 the parent basis incorporated Gauraha’s supplied words at 601,161,490 and 655,135,883 and our earlier words at 718,523,375 and 723,087,829. The first 134 rows of the acquired basis gave a determinant-based existence ceiling of 542,253,163, below the incoming word at 546,724,354. Pump-and-jump reduction of that section took 190.04 process CPU seconds. A subsequent sieve on its first 112 rows emitted the word at 467,271,775 by 62.77 further sieve CPU seconds. Nine recorded upstream and reduction stages plus the winning sieve stage account for **944.68–956.56 CPU seconds** on this historical path. This subtotal excludes the initial HNF-to-BKZ40 reduction, public-word acquisition and some basis construction and verification. The logs provide no cold end-to-end wall time. Reading only the final database gave 571,210,900. The original rank-256 minimum remains open. [First shell in a proper subideal of the new word](../rank256-record-shell/README.md)

At rank 512 the determinant rule selected the first 146 rows on both seeds. Pumping took 184.06 and 183.65 process CPU seconds. The subsequent front and final 112-row sieves attained 631,389,422,083 and 667,156,072,266. The corresponding unpumped stock searches reached 559,173,978,399 and 575,923,014,045. [Gram determinants, run hashes and times](rank512-repeat.json)

## Comparing physical sieve outputs

Write the original word as $a+Xb$, with $Y=X^2$. We ran public G6K BGJ1 on the same 112 previously acquired rows of each input with the ordinary squared length $q$ and the two metrics $q\pm(2/3)\langle a,(1-Y)b\rangle$. We scored transient lifts and the terminal database in the original coefficient metric. On rank-512 seed zero the negative metric improved the previous 505,776,281,426 to **489,983,142,723** by 36.97 solver CPU seconds. Its terminal database gave 557,172,732,147. The positive and ordinary controls gave 537,471,919,105 and 559,173,978,399. The negative, positive and ordinary runs used 63.91, 70.22 and 69.15 solver CPU seconds. All three matched the prior 575,923,014,045 on seed one.

The previous rank-1,024 words had squared lengths 3,329,214,499,915,031,246,554 and 3,263,110,470,628,964,678,670 on seeds zero and one. We compared the positive then negative searches with two ordinary searches using different random seeds. Each run used the same 112-row frame for its input and retained 65,536 terminal entries. The table counts distinct original signed-rotation orbits attained through the indicated squared length over the completed runs. Each orbit contains 2,048 vectors. The complete population through these thresholds remains open.

| Seed | Common squared threshold | Orbits from two signed metrics | Orbits from two ordinary runs |
|---:|---:|---:|---:|
| 0 | 3,694,474,025,934,703,235,577 | 5 | 1 |
| 1 | 3,619,094,208,993,920,587,377 | 2 | 3 |

With the same 124.20 solver CPU seconds on seed zero, the signed sequence reached 3,486,971,101,087,924,585,924 and the ordinary sequence reached 3,694,474,025,934,703,235,577. Completing both signed runs took 150.47 seconds and gave the seed-zero word in the first table. On seed one, at 128.42 solver CPU seconds the signed sequence reached 3,512,516,529,849,975,332,166 and the ordinary sequence reached **3,202,581,355,953,633,221,191**. Completing the signed runs took 142.79 seconds and gave 3,253,837,356,857,256,063,003. The winning ordinary word appeared during sieving and was absent from its final database.

These clocks start with prepared frames and exclude setup and final verification. The equal-budget comparison uses completed runs. An earlier seed-one positive run separately consumed 85.45 CPU seconds before its guard stopped it. Earlier signed records and whole-ideal existence bounds are available separately. [Earlier signed records](../attained-words/README.md) · [Whole-ideal existence ceilings](../cumulative-packing/volume_radial.md)
