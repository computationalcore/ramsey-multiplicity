# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## Unreleased

- 2027-01-01: draft 0.1 of the paper on 9 and 8 points now has the two newest values, the proofs for their counts, and credits that were missing.
- 2027-01-01: for 9 points, two memory mistakes in `check_k9_first.cpp` are repaired and the new pattern was counted again, with the same exact value. The explanation, the checks in three small programs and a few credits are clearer. No value changes.
- 2027-01-01: credits added. Shanahan on the pages for 11 and 9 points, Even-Zohar and Feinstein on the page on the extra bit for 8 points, and King's tests with 24 chances on the page on the newest 8-point value. For 11 points the proof and the first program are corrected, and the largest part was counted again. No value changes.
- 2027-01-01: for 11 points, the first program with the exact fractions and the proof of the bound (`k11/WHY.md`). The value stays the same.
- 2026-12-31: a lower value for 11 points, 0.588872492880: Shanahan's pattern with chances in both directions.
- 2026-12-31: a lower value for 9 points, 0.590860840223, with five chances in the first row of the pattern.
- 2026-12-31: a slightly lower value for 8 points, 0.612537775923: King's pattern of December 30 with more digits in its chances.
- 2026-12-31: draft 0.1 of a new paper on 9 and 8 points, with proofs that the counts are right.
- 2026-12-31: a second program counts the exact value of our newest pattern for 8 points, 0.612540928503, and gets the same fraction.
- The repository is now called `ramsey-multiplicity`, because it holds results for 8 and for 9 points. The old address still leads here. Files for 8 points are in `k8`, for 9 points in `k9`, papers in `paper`.
- For 8 points, two programs that count the exact value of the new pattern, with what they printed.
- 2026-12-30: a lower value for 9 points, 0.590930905385. The program for 9 points now also counts patterns with chances. The README names King's lower value for 8 points, 0.612537781578.
- 2026-12-29: a slightly lower value for 8 points, 0.612540928503, from King's table with one extra bit.
- 2026-12-29: a lower value for 9 points, 0.591191325706.
- 2026-12-28: a lower value for 8 points, 0.612580807024, and a first value for 9 points, 0.593472801178.

## [1.2](../../releases/tag/v1.2) - 2026-12-26

- A new pattern with 32,768 parts lowers the upper bound from 0.630204388319 to 0.630198121848. The two earlier tables are unchanged. The program now also knows the new table.

## [1.1](../../releases/tag/v1.1) - 2026-12-26

- Corrected credits and descriptions of earlier work in Sections 1, 5, 6 and 7 of the paper, and two more checks in the README. The bounds, the tables and the program are unchanged.

## [1.0](../../releases/tag/v1.0) - 2026-12-26

- First version.
