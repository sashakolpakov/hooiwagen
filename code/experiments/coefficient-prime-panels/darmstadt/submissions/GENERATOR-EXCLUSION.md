# Online-generator dimensions: submission status

The 35 rows in [`STRICT-CAMPAIGN.csv`](STRICT-CAMPAIGN.csv) (and the 104 eligible
`strict_qualified` rows behind them) use inputs returned by the organizer's online
generator at ranks 4–48. They are not in the advertised download menu (ranks
150–1024), and no captured organizer posting exists at any rank below 52. They were
therefore treated as generator-only candidates whose Hall of Fame eligibility
needed organizer confirmation rather than as listed-dimension submissions.

## Probe result

On 2026-12-20 a single strict-pending probe was submitted through the same organizer
workflow used for the accepted entries:

- Hall/input: SVP, rank 48, index 144, seed 0
- Entry ID: `2f2c374502ef3e0c4bc68e500eb6e2b76bfae01674be450403635289d199a1a4`
- Squared norm: 3,314,586 (displayed score 1,821)
- Participant: Hooiwagen
- Result: HTTP 200 but the response body was the blank **Submission form** page,
  with no "Congratulations" line and no admitted Hall-of-Fame row. A retry after the
  form contact was corrected returned the same blank form. No matching public row
  appeared in the fresh standings capture; the SVP hall still has no rank-48 row.

Receipt and attempt evidence is under
`research-audits/standings-db-20261217/community-submission-20261220-generator/`
(with the first probe preserved under `community-submission-20261220-generator-attempt1/`).
The remaining 34 generator-dimension pending entries were not submitted.

## Disposition

All 35 pending rows and 104 eligible rows remain archived for teaching and offline
analysis in `STRICT-CAMPAIGN.csv`, `GENERATOR-ONLY.csv`, `HALL-DIMENSIONS.csv`, and the
SQLite `strict_pending` / `strict_qualified` views. They are not counted as accepted
Hall-of-Fame results, and no submission event was recorded for the rejected probe.
If the organizer later confirms that online-generator dimensions are eligible, the
archived entries can be submitted from the existing strict campaign views without
re-running the searches.
