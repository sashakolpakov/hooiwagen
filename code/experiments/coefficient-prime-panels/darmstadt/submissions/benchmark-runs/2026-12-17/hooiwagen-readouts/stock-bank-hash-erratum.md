# Correction to the stock bank hashes in two guarded Ubuntu runs

The top-level `stock_bank_sha256` field in each archived receipt contains the hash of `worker.clock`. The report writer reused the stock bank path variable while collecting clock files. Use the SHA-256 in the final column to identify the original stock bank.

| Rank / index / seed | Recorded SHA-256 of `worker.clock` | Correct SHA-256 of stock NPZ |
|---|---|---|
| [60 / 93 / 22](../../../evidence/51a12d0fdcc1dfe461f469405cface6725bfc5b75590cbc13e87390614e2f3c1.gz) | `345adb6987ccb6a15d1e6a6c966f68e013c917958e15e7a48892574657ab0b2a` | `8704ee8696675764c6011c3ea2745f111ee53c39c648944ae0cfd8be525a7bf2` |
| [64 / 160 / 21](64-160-21-incomplete.json.gz) | `5dc883964296d723912bf4434d593ba31eb20704dc1cda493c3a9ea59cb92082` | `05d5a7f82cd9959ee5eb33a96c83a967fe3b796096adc070f4b6aecca1976628` |

The acquisition protocol embedded in each receipt records the stock archive under `stored_basis_npz_sha`. Rehashing the original `60-93-22.npz` and `64-160-21.npz` files reproduced both corrected values. The worker clocks, emitted vectors and guard statuses have independent checks in the archived receipts.
