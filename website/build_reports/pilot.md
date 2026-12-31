# Audit of `pilot`

Written by `website/build_audit.py`. Compared with commit `5f9bcd4d`.

## Summary

| | |
|---|---|
| JSONs in the staging folder | 6 |
| passed | 6 |
| FAILED | 0 |
| REVIEW | 0 |
| INVALID | 0 |
| Not built | 0 |
| Changes: expected | 102 |
| Changes: unexpected | 0 |
| Changes: missing | 0 |
| Changes: review | 0 |
| Changes: ignored | 0 |

## JSONs that did not pass

None.

## Expected changes that were found, by quantity

| Quantity | Changes | JSONs |
|---|---|---|
| photometry | 28 | 1 |
| references: codes | 21 | 3 |
| references: new keys | 16 | 6 |
| line flux | 10 | 1 |
| redshift | 7 | 2 |
| offset | 6 | 3 |
| P(O|x) | 5 | 5 |
| redshift type | 5 | 5 |
| derived quantity | 4 | 2 |

## All JSONs

| JSON | Status | expected | unexpected | missing | review | ignored | Promoted |
|---|---|---|---|---|---|---|---|
| FRB20180301A_host.json | passed | 29 |  |  |  |  | yes |
| FRB20180916B_host.json | passed | 5 |  |  |  |  | yes |
| FRB20180924B_host.json | passed | 9 |  |  |  |  | yes |
| FRB20190614D_host.json | passed | 5 |  |  |  |  | yes |
| FRB20230814F_host.json | passed | 43 |  |  |  |  | yes |
| FRB20240119A_host.json | passed | 11 |  |  |  |  | yes |
