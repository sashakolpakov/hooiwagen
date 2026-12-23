# Submission queue (human-readable export)

Generated 23 Dec 2026 from `strict_submission_comments` (the same view `registry.py queue` prints).
Regenerate after any `registry.py rebuild`. The database (`entries.sqlite3`) is the source of truth; this file is for reading/copying.

## Submittable now (download/posted dimensions)

Count: 1 (best vector submitted and accepted by organizer 23 Dec 2026; regenerate after rebuild)

### Approx-SVP rank 442 index 443 seed 0

- squared norm q: 158070099152
- display score: 397580
- comparison: vacant
- entry_id: 1d4b5e25645db91b1e1feafb80e7a6647b8cce865fd25bdf9eb63abd17d61391
- status: accepted by organizer 2026-12-23 (submission.php response: norm 397580, "your vector enters the aSVP Hall of Fame"); recorded via `registry.py record-status`. Improves the earlier admitted 181,822,971,283 on the same input. This is a verified Approx-SVP qualifier, NOT a certified minimum (no certified-minima proof for this input). SVP cutoff for this input is 30,402,078; the vector is in the Approx band only.
- vector file: vectors/443-0/158070099152-cf6940647e7a29bc.txt
- vector (copy exactly into the submission form):

```
[-3125 16664 55884 -28052 -50 37201 22513 -12272 31465 -784 42780 -21782 -25032 -15095 16936 5423 -9559 28099 -32727 40322 -7504 20850 -41559 15182 -19339 22341 -12140 446 -21374 331 -7160 -6659 47648 -11645 -23343 17358 15441 6548 -2721 26813 -12956 19392 -25465 729 -19711 -9630 -14113 -9246 2506 15937 -14530 -14581 10535 -15090 5523 -27287 -17860 4791 -15184 -33271 6564 -20505 -12203 -2950 -10304 -17255 -6296 6825 -3022 -13618 -8665 -8666 -6291 -8694 9089 -5197 -6852 24256 19401 -13475 7596 -14982 2109 14550 -816 470 -21134 -16232 28395 -23025 6792 -15613 -15624 -30711 5069 418 42296 11935 -2485 1087 6732 -17544 26015 14436 -18862 5373 -30147 -2746 -12008 6722 31107 6949 3738 -23477 -32501 3266 -12806 4587 13872 -16387 7081 18344 -38094 10152 -20593 4521 28958 -7111 16262 7072 2452 -24515 -8292 22469 30075 13797 17003 -13973 7165 -9841 19533 9536 -5103 -16016 -32515 15495 30051 25835 10960 -5949 -1850 19370 2249 31023 -1883 -28849 -1732 -18474 -21172 11582 7312 25096 10932 -1786 24085 -18922 18064 -34199 -3601 -39144 13460 -9964 3854 -7151 -27047 -22212 386 984 6135 6997 16292 -3336 2388 4559 1628 -7177 1523 9099 16467 51318 -30748 26304 -15941 16801 -39469 -23712 -35436 -26057 -3481 2208 -12576 28863 -16540 -14406 -5496 -5960 -11135 14116 -9471 21040 6962 -5020 -28287 -6641 -3461 31754 16756 -11285 12562 268 17666 7410 7019 21822 -34197 -4541 -36346 -6116 4157 1357 45321 -16612 5441 -2038 -15709 -33602 11511 10814 -12910 -20741 -7887 -4110 7999 -13002 3383 -12880 994 22018 -211 9722 -11926 13738 5970 -9836 7764 -7121 14846 14162 -11388 -11831 -15551 -10277 15822 -22820 -11962 4701 -5529 5749 10966 -3155 17478 928 -15904 6761 -7153 -3562 2932 4510 4626 5917 -407 20657 -1633 6753 -10023 -17993 -10764 -6277 -18486 28 -26571 -18465 3707 14577 -11910 13008 3839 3646 -4605 5463 -14948 -13747 -6374 20762 1047 -7057 6920 10776 -3843 1211 6710 -8995 -18912 -4744 -1718 26443 -780 -1484 -16232 -45 -12001 -11989 8363 -47054 -13546 4713 6395 42208 36695 1407 11711 -6985 5212 -5132 19539 28872 25969 3475 -17840 -20317 -13792 -330 -28001 28899 -17862 8104 11918 -10667 15276 30751 12291 6978 -12301 -8440 5837 -32450 60995 -1262 -10434 -28982 17139 8345 -21175 27114 20468 -5512 -6294 17908 -28647 11064 25049 -16983 -12263 71211 22755 27276 42327 -6089 26446 -11094 8070 36419 10386 -57967 -31119 -36424 40844 6308 -16459 10500 31526 28098 13120 8621 238 29168 -7847 -1226 26738 -7170 -13567 -12974 -30746 -86 25227 23858 -32702 961 57640 -19793 -31915 -1089 -9434 -6024 -7560 29580 4104 -25980 55657 8247 -6695 10907 -1182 -16249 -14145 -11427 -16091 1076 -13394 -7995 -3198 -3056 6948 25572 -14036 18633 -15163 -17966 802 -4302 -33050 -15979]
```

- submission comment:

```
Hooiwagen exact HNF carry, projected tours and signed physical readout. Squared norm 158070099152. Hooiwagen repository https://github.com/sashakolpakov/hooiwagen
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
