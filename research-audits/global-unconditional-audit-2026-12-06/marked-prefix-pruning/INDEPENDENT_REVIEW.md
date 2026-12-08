# Independent arithmetic and frozen-run review

The final 21 source hashes match the pre-execution manifest. This review did
not rerun an optimizer or change a frozen source. Before execution it checked
the affine polynomial content, Smith-divisor floor, exact Fischer rejection,
coordinate transport, incremental tail updates, atomic witness checkpoints,
and process-group deadline wiring. Two reporting omissions were corrected
before the final freeze: required verifier failures and budget-worker/reference
failures now propagate to the final exit status.

The independent tiny checker imports no pruning backend. Its saved results
exhaust the three designated small balls and the nonempty ordinary suffix
ball using exact inverse-Gram coordinate bounds. The minima are 5, 11 and 101;
the fixed suffix has exactly the four stated vectors of energies 5, 7, 7 and 9.
The ordinary fixture intentionally retains its written basis in every mode.
Thus this control genuinely exercises its modulus-two suffix rule, but it is
not an unchanged-LLL comparison.

The completed artifacts have 36 main outcomes (30 complete, six incomplete)
and 36 budget outcomes (eight complete, 28 incomplete). Independent checks
verify all 72 returned witnesses in the original Grams, all completed main
minima, all nine Smith lists, two higher-rank determinant controls, and counter
identities. Re-aggregation from the saved JSON agrees with the report:
423,960 node-entry attempts, 423,924 candidate attempts, 89,992 prefix tests,
24,591 Fischer tests, eight prefix rejections and four Fischer rejections.
There were no main incumbent improvements; the separate budget panel had 20
improved incumbents, including 12 retained after interruption.

The main and budget process totals are respectively 25.27293 and 8.92428
seconds; independent checks take 0.26256 seconds. Shared setup process costs
include Python startup and must be distinguished from the smaller internal
`setup.total_seconds` field. The outer process record is 39.64209 seconds.
All recorded searches ended normally, at their node allowance, or at the soft
deadline; the hard-kill recovery path was reviewed but not exercised here.

The README correctly distinguishes a lower node count after timeout from a
pruning improvement. It also states that every main initial incumbent already
matched the archived minimum, so this panel measures certification rather than
discovery. The global grid saves nodes on the norm-97 cases. The stronger cuts
add overhead and do not complete the even minimum-six input; they make I193
time out where the baseline completes. No universal complexity improvement is
established by these observations.
