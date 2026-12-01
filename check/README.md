# check/: exact checks of the finite inputs of the paper

Every program here needs Python 3 and its standard library only, uses exact arithmetic, prints one PASS/FAIL line per
check and exits with code 0 only if every check passes. Run them from the archive root (or from anywhere; they find
their inputs relative to their own location).

| Command | Checks | Time on one core | Paper |
| --- | --- | --- | --- |
| `python3 -I -B check/check_example.py` | the example A(1,1), B(1,1): determinant, level, theta series through q^340, nonisometry witness, exhaustive isometry search, index-three placement | under a second | §1.2, §2 |
| `python3 -I -B check/check_paper2.py` | 45 checks S1-S8 (table below) | about 3-4 minutes | §2-§9, App. A, B |
| `python3 -I -B check/check_paper2.py --quick` | a subset of S1-S8 | about 20 seconds | |
| `python3 -I -B check/check_index_two.py` | relative indices one and two at every ratio (13 checks) | a few seconds | App. C |
| `python3 -I -B check/check_genus.py` | the 90 classes of the genus at i = j = 1 (7 checks) | about ten seconds | Remark 2.1 |

Each program except `check_example.py` writes a result file next to itself (`check/RESULT_*.json`), or to the path
given with `--out`. The recorded results are in `check/expected/`. To compare a fresh result with the recorded one,
ignoring only the run time, the Python version and the Windows console handle:

    python3 -I -B check/compare_results.py check/RESULT_check_paper2.json check/expected/RESULT_check_paper2.json

Negative controls: `check_index_two.py --damaged` replaces X_B by X_A, and `check_genus.py --damaged` drops one class;
both must report failures and exit with code 1. `check_paper2.py` rejects a sign-damaged and a denominator-damaged
copy of a partial-dual basis inside check S2.

## What check_paper2.py checks

| Group | Content | Paper |
|---|---|---|
| S1 | native Grams against the input file; determinant 25137 (ij)^2 on a grid; level 1197; theta equal through q^340; two-variable counts through total norm 1200; nonisometry at j = 1, 2, 3; the norm-12/norm-20 witness; the index-three placement; glue index 7 | §2, §3 |
| S2 | the six partial-dual bases: both component identities, p-power denominators, integrality of Y T, determinant, module equality with L + d'L^# (Hermite normal form), agreement with the table of Theorem 5.1; a sign-damaged and a denominator-damaged copy are rejected | §5, App. A |
| S3 | 556 cases (Y, i, j, p) of the transport rule, 278 with p dividing i (negative valuation), 84 at p = 7: the partial dual is built from its definition, an independent short-vector search finds a basis with exactly the predicted component forms and none for the other member, and the route C^-1 T R reproduces the module | §5 |
| S4 | mixed denominator t = 11/84 -> B(1, 308) by L^# ∩ L[1/42]; upper-tail j = 3^7 flipped at 3; three full dualities t -> 1/(57t) | §5, §9 |
| S5 | the 147 cosets of the hexagonal lattice: 20 series = 20 orbits; rank 20 on exponents 0..49 and 19 on 0..48; the 20x20 minor (abs. det 24) with the recorded row representatives and with the script's own; the glue series and its 12 classes; the zero class | §6 |
| S6 | the eight index-7 sublattices of 2(5,3,9); exactly two isometric to the kernel; Aut = {+-1}; the isometries between the two projections and where they send the kernels | §3 |
| S7 | the exceptional set (67 integers, max 147) by enumeration to 21609; the recorded decisions of both programs cover it with exactly the two native classes; every exception has a flip image in [1/456, 8]; the 13 recorded tail readings | §7, §9 |
| S8 | native odd Jordan scales of A(j), B(j) for 15 sample j against the formulas of §6 | §6 |

S7 checks the 67 decisions as records. The programs that produced them are rerun from scratch by the readers in
`reproduce/` (see the top-level README).

## Inputs (literal copies of project records)

| File | Content | Used by |
|---|---|---|
| `inputs/FAM134.json` | native Grams and hexagon automorphisms | check_paper2 S1, S5, S6 |
| `inputs/FLIPS.json` | the six partial-dual bases (Table 3 of the paper) | S2, S3 |
| `inputs/FINITE.json` | an independently computed coset table (row representatives, minor degrees), glue classes, flag forms | S5, S6 |
| `inputs/EXCEPTIONS.json` | recorded decisions of program II at the 67 flip images | S7 |
| `inputs/R137_POINT_E.json` | recorded decisions of program I at the 67 integers | S7 |
| `inputs/R137_POINT_B.json` | recorded readings of program I at 13 larger integers (§9.1) | S7 |
| `inputs/GENUS.json` | the 90 classes of the genus of A(1,1) with automorphism group orders | check_genus |

## Libraries

`p2lib.py` (exact lattice utilities for check_paper2.py) and `lib/` (`lat134.py`: LLL, exact enumeration, isometry
search; `trans134.py`: the interval search of Appendix C; `gen134.py`: Kneser 2-neighbours) are part of the project's
code and covered by the MIT licence.

## What is hand argument and what is computation

* Hand arguments, in the paper: the glue identity, partial duality and its fibre bijection, the general part of the
  transport rule, the local lemmas and the deconvolution argument of §6, the tail arguments of Appendix C, the
  completeness lemma of Appendix D, and the reduction of irrational ratios in §8.
* Recomputed here: every finite table those arguments use (six bases, coset table and minor, flag table, exceptional
  set), the transport rule in 556 further cases, the finite search of Appendix C and the genus at i = j = 1 (with its
  mass taken from the mass formula).
* Rerun from scratch in `reproduce/`: both inverse programs at the 67 exceptional integers and the ten-vector systems
  of §8.
