# Submission queue (human-readable export)

Generated 23 Dec 2026 from `strict_submission_comments` (the same view `registry.py queue` prints).
Regenerate after any `registry.py rebuild`. The database (`entries.sqlite3`) is the source of truth; this file is for reading/copying.

## Submittable now (download/posted dimensions)

Count: 1 (submitted and accepted by organizer 23 Dec 2026 — see status under the entry; regenerate after rebuild)

### Approx-SVP rank 442 index 443 seed 0

- squared norm q: 181822971283
- display score: 426407
- comparison: vacant
- entry_id: c4be0302cd5410b3e0d2b73456290931ebd51a7cb82666343913cb2836a0a1b8
- status: accepted by organizer 2026-12-23 (submission.php response: norm 426407, "your vector enters the aSVP Hall of Fame"); recorded via `registry.py record-status`. This is a verified Approx-SVP qualifier, NOT a certified minimum (no certified-minima proof for this input). SVP cutoff for this input is 30,402,078; the vector is in the Approx band only.
- vector file: vectors/443-0/181822971283-db863dedd60a7524.txt
- vector (copy exactly into the submission form):

```
[-7620 1635 -21442 16917 -16748 -15355 7258 31617 1694 8396 420 -580 -39786 1663 -3942 -12740 3459 7526 13974 -9163 15899 8945 17336 16403 22491 5894 22780 -26598 -15849 -1490 -2841 -5624 552 -829 -1895 -8250 5007 14051 -16794 18281 -57 14509 19103 -46044 -50328 -22143 -13054 -15158 -22860 19712 10015 2252 -39863 8398 58643 17680 4094 -4759 13886 -5990 51905 16929 -28480 -8683 -35264 -3318 15540 -4407 1542 28047 8159 -12608 -2336 -20572 20543 -10795 -38901 -14410 2384 13793 -4942 22095 -8700 -17952 7847 -20208 18567 14700 -19817 -30639 1572 -34855 -3306 -1990 28655 -8325 24381 -15626 -26382 -15621 -9856 -3690 -50240 -22111 -16908 -7364 -7669 -69513 -8135 44879 7999 51248 -21871 7606 -29188 -3015 11073 11195 17810 6844 -4992 12935 6360 -2021 -27694 -44309 2463 -17303 13415 -10676 -19355 -18392 968 6099 -23903 10172 14810 -16475 -26384 7837 34883 2160 31881 -758 10823 -3087 6005 10441 481 10791 -11447 -32678 -39819 20262 -11015 22445 14031 -8753 9283 -9378 5559 6950 11089 14464 2313 10789 18786 4798 29174 -16728 16497 -57554 -25720 59415 -4076 44966 -15040 34659 -2235 20528 -10934 58686 3104 -4803 16180 11392 10966 -9074 19274 20044 -16441 5834 -9405 -26709 -15478 -1843 15440 -5601 33214 11474 8290 34039 17661 30692 -12531 -42897 -8205 12064 50561 -35917 20982 -25707 41476 -6412 -26967 -17709 17105 15696 9997 35814 -5139 -22231 -2876 -9366 -8933 8938 -9748 -28078 18720 -4507 3093 -11437 2645 2879 14738 -5521 -3495 -36616 -43428 1862 5325 33429 -15152 28701 -1149 33474 -38549 4503 -4665 12447 -11449 10383 -4806 -8428 18758 -11664 -6277 15663 -19532 -14322 10097 -21324 -28005 11928 -14349 10105 5666 21697 30558 7756 -25126 -23897 28867 -18885 24269 37478 44054 -16903 8050 -47385 -2274 -10487 13874 21083 21383 -8954 -20952 -36675 -15133 -20452 -18223 -13698 4406 -32779 -19389 -10663 11530 -7221 8963 -2878 -10230 -11632 -33263 -5494 13283 -19777 22446 6596 10706 -4413 21058 -37248 29275 11371 34052 2546 -2849 7966 -19255 -22495 -7663 656 -25195 -29117 5519 2377 -15839 9954 14765 47009 -8796 -23151 30535 -37202 5523 -16064 -51 -4899 -17974 11803 -27984 29355 -20811 -7352 11518 5227 3057 -13641 -367 8689 -20518 3826 -2562 -26668 4615 17893 13244 4519 6202 25482 -1325 28631 36710 -385 -8456 6278 -11427 9341 -5500 27414 19849 -309 -2048 14226 14607 18390 288 -5573 34538 12874 18773 -5686 -23677 5068 -821 51737 -20790 -17477 -8867 3535 -2719 -27597 -13966 -15330 9240 45 22932 -11197 5302 -27934 -23397 -2871 25103 15235 5244 -6587 22314 -10658 -17661 40484 7664 2405 -25343 14286 15745 -20704 -7970 9764 25901 -3213 -19317 41226 -26702 -13947 -3366 -7183 -9487 5705 24805 6745 -16128 23427 -7610 12664 -38205 27018 -11124 25094 1473 -1432 -37345 1752]
```

- submission comment:

```
Hooiwagen exact HNF carry, projected tours and signed physical readout. Squared norm 181822971283. Hooiwagen repository https://github.com/sashakolpakov/hooiwagen
```

## Record after organizer acceptance

```sh
python3 registry.py record-status --help   # fill entry, hall, date, receipt from the organizer response
```
Do not mark an entry submitted/accepted before the organizer receipt exists.

## Archived pending (generator dimensions, NOT submittable)

36 pending rows exist in `strict_pending`; the 35 below are `online_generator` ranks 4-48 and stay archived under `GENERATOR-EXCLUSION.md`. Listed for completeness only; vectors remain at their `vectors/...` paths.

| hall | rank | index | seed | q | vector file |
|---|---|---|---|---|---|
| Approx-SVP | 4 | 12 | 2 | 583605 | vectors/12-2/583605-6e6bcb9a1b218ce8.txt |
| Approx-SVP | 6 | 7 | 1 | 777600 | vectors/7-1/777600-6ff27ae25927de6d.txt |
| Approx-SVP | 8 | 16 | 0 | 1567202 | vectors/16-0/1567202-6c2d687596f12f2c.txt |
| SVP | 8 | 15 | 1703 | 661540 | vectors/15-1703/661540-7fa026dc8b563b75.txt |
| Approx-SVP | 10 | 22 | 3625 | 894481 | vectors/22-3625/894481-38db32f8e14557b1.txt |
| Approx-SVP | 12 | 13 | 0 | 1143110 | vectors/13-0/1143110-3dfe06a135bc455a.txt |
| SVP | 12 | 21 | 1738 | 979585 | vectors/21-1738/979585-85e28f28695edb1b.txt |
| Approx-SVP | 16 | 32 | 0 | 1711513 | vectors/32-0/1711513-87790dc76501bf2d.txt |
| SVP | 16 | 17 | 1734 | 1029619 | vectors/17-1734/1029619-5cb89d9ca6d90c7f.txt |
| Approx-SVP | 18 | 19 | 0 | 1427234 | vectors/19-0/1427234-25ba2643b1a12085.txt |
| SVP | 18 | 19 | 0 | 1399113 | vectors/19-0/1399113-882da82d1bc9e108.txt |
| Approx-SVP | 20 | 25 | 0 | 1656959 | vectors/25-0/1656959-067b239780b121bf.txt |
| SVP | 20 | 25 | 0 | 1486997 | vectors/25-0/1486997-885253c5b48a0205.txt |
| Approx-SVP | 22 | 23 | 16 | 1718273 | vectors/23-16/1718273-3ae9042365e112d1.txt |
| SVP | 22 | 23 | 31 | 1511805 | vectors/23-31/1511805-9cd67772624d56a0.txt |
| Approx-SVP | 24 | 72 | 0 | 1975891 | vectors/72-0/1975891-b9a65895578cb3c3.txt |
| SVP | 24 | 72 | 0 | 1766357 | vectors/72-0/1766357-3151eb46304f294f.txt |
| Approx-SVP | 28 | 29 | 22 | 2144540 | vectors/29-22/2144540-1260037a5d568298.txt |
| SVP | 28 | 29 | 22 | 1761189 | vectors/29-22/1761189-ec88f3842901c0c7.txt |
| Approx-SVP | 30 | 31 | 14 | 2301268 | vectors/31-14/2301268-e2ab4e59ba9db4ab.txt |
| SVP | 30 | 31 | 22 | 1782779 | vectors/31-22/1782779-ecbf2e7b7768aa43.txt |
| Approx-SVP | 32 | 64 | 0 | 2854632 | vectors/64-0/2854632-6db8004ba0675f81.txt |
| SVP | 32 | 51 | 1710 | 1913725 | vectors/51-1710/1913725-78a0cee06f49010a.txt |
| Approx-SVP | 36 | 37 | 27 | 2699513 | vectors/37-27/2699513-69c5202fa6c67d6a.txt |
| SVP | 36 | 37 | 14 | 2557205 | vectors/37-14/2557205-d84891ee73a7b7ca.txt |
| Approx-SVP | 40 | 41 | 0 | 3272671 | vectors/41-0/3272671-0e64e6c69083a0fb.txt |
| SVP | 40 | 41 | 0 | 2636046 | vectors/41-0/2636046-bf7e03ac4d106029.txt |
| Approx-SVP | 42 | 43 | 0 | 3153182 | vectors/43-0/3153182-33cab2ec990ab2e7.txt |
| SVP | 42 | 43 | 0 | 3134930 | vectors/43-0/3134930-75d3a9c75ec8a30a.txt |
| Approx-SVP | 44 | 92 | 23 | 3265582 | vectors/92-23/3265582-d8367559dc4b82da.txt |
| SVP | 44 | 92 | 16 | 2884923 | vectors/92-16/2884923-086b9c8f773b47d5.txt |
| Approx-SVP | 46 | 47 | 0 | 3409902 | vectors/47-0/3409902-ed96d055d088e724.txt |
| SVP | 46 | 47 | 0 | 3280033 | vectors/47-0/3280033-8219e3e90fc1c0b4.txt |
| Approx-SVP | 48 | 144 | 0 | 3515349 | vectors/144-0/3515349-90806fd14f29b268.txt |
| SVP | 48 | 144 | 0 | 3314586 | vectors/144-0/3314586-dbcc32aaa84284c5.txt |
