# Frozen bounded-row injectivity check

Before execution fix n=8, q=7, Lee cap h=3, and all signed rows in {-1,1}^8. Enumerate all integer coefficient words of Lee weight at most three. For each row and word compute all eight readings <a,J^j x> mod7. Check injectivity of this full syndrome. Count all row-word pairs and scalar readings.

Separately test q=6, the all-ones row, x=3, x'=-3X. Both have Lee weight three and must have identical syndromes. This tests the strict boundary for general Lee words, not binary words.

Hash PROTOCOL.md and check.py into manifest.json before execution. Save exact counts and hashes in results.json without overwriting. No prime assumptions or floating-point arithmetic enter the assertions. This is an exhaustive fixed-dimensional check, not a random distribution experiment.
