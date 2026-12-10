# A two-parameter family of four-dimensional lattices with equal theta series and multiplicity exactly two at every ratio

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24722247.svg)](https://zenodo.org/doi/10.5281/zenodo.24722247)

Preprint and exact-arithmetic checks, final edition of 10 December 2026. This edition replaces release candidate rc2
of 1 December 2026 without changing the mathematics, the programs or their data: [what changed](CHANGES.md).
Author: bigjokker.

**Read the paper:** [paper/main.pdf](paper/main.pdf) (22 pages; LaTeX source [paper/main.tex](paper/main.tex)).
A one-page summary is [paper/SUMMARY.pdf](paper/SUMMARY.pdf).

## The result in plain language

Put

    X0 = [[14,7,0,4],[7,14,0,5],[0,0,0,0],[4,5,0,2]]
    XA = [[0,0,0,0],[0,0,0,0],[0,0,126,33],[0,0,33,10]]
    XB = [[0,0,0,0],[0,0,0,0],[0,0,126,75],[0,0,75,46]]

and, for real i, j > 0, A(i,j) = i·X0 + j·XA and B(i,j) = i·X0 + j·XB. These are Gram matrices of two lattices of
rank four. A short glue identity shows that they have the same theta series, that is, the same number of vectors of
every length, for all i and j. They are never isometric, and the least relative index of a placement of one on the
other is three.

The main theorem (Theorem 1.2) says that the multiplicity is exactly two at every ratio: for every real t = j/i > 0,
every lattice in a Euclidean space with the theta series of A(i,j) is isometric to A(i,j) or to B(i,j). Nothing is
assumed about the competitor's integrality, genus or position.

The proof combines a single-prime partial duality, which reduces every rational ratio to an integer; a reconstruction
of the lattice from its theta series at all but 67 integers; two exact inverse programs with independently written branching
logic at the 67 remaining integers; and a reduction of irrational ratios to the ratio one and ten linear conditions.

## The smallest example

At i = j = 1 the two Gram matrices are

    A(1,1) = [[14,7,0,4],[7,14,0,5],[0,0,126,33],[4,5,33,12]]
    B(1,1) = [[14,7,0,4],[7,14,0,5],[0,0,126,75],[4,5,75,48]]

Both have determinant 25,137 = 3³·7²·19 and level 1,197. Their theta series agree through q³⁴⁰, beyond the Sturm
bound 320, and they are not isometric. `check/check_example.py` checks this from the two matrices alone in under a
second. In PARI/GP, `qfrep(A,340,1) == qfrep(B,340,1)` returns 1 and `qfisom(A,B)` returns 0 (Section 1.2 of the
paper).

## Run the checks

Every program needs only Python 3 and its standard library. The commands below were tested from a fresh extraction of
this archive on Ubuntu 24.04 with CPython 3.12, with `-S` added so that no installed package could be imported.

```bash
sha256sum -c SHA256SUMS
python3 -I -B check/check_example.py
python3 -I -B check/check_index_two.py
python3 -I -B check/compare_results.py check/RESULT_index_two.json check/expected/RESULT_index_two.json
python3 -I -B check/check_genus.py
python3 -I -B check/compare_results.py check/RESULT_genus.json check/expected/RESULT_genus.json
python3 -I -B check/check_paper2.py
python3 -I -B check/compare_results.py check/RESULT_check_paper2.json check/expected/RESULT_check_paper2.json
```

The full `check_paper2.py` run performs 45 checks and takes three to four minutes on one core; `--quick` runs a subset
in about twenty seconds. `check_index_two.py` and `check_genus.py` take seconds. Each program prints one PASS or FAIL
line per check and exits with code 0 only if all pass; `compare_results.py` ignores only run times, the Python
version and the Windows console handle. The negative controls `check/check_index_two.py --damaged` and `check/check_genus.py --damaged` must fail.
On Windows, use `python` in place of `python3`. What each check covers is listed in [check/README.md](check/README.md).

## Rerun the two inverse programs and the irrational step

The folder [reproduce/p2reader141/](reproduce/p2reader141/README.md) reruns program I at the 67 exceptional integers,
program II at their 67 flip images, the flip chains, the ten-vector systems of Section 8 and the index-two branch of
Appendix D, and compares every output with the recorded one. The original programs are literal copies, executed
unchanged, in their original relative layout (`orig/`); the folder's README maps each rule of Appendix D to the code.

```bash
cd reproduce/p2reader141
python3 -I -B run_all.py
python3 -I -B run_all.py --controls
cd ../..
```

`run_all.py` takes about three minutes on one core (157 s on Linux, 217 s on Windows in our clean runs) and exits with code 0 only if every check passes and every output equals
the recorded one in `expected/`. `--controls` runs the defect controls (a damaged input, a damaged record, a missing
branch, a damaged coefficient, a wrong member) and exits with code 0 only if every defect is detected.

What this route is. It reruns the original programs that produced the recorded decisions and compares their full
branch statistics with the records; it is not a new implementation of the readers. For program I the comparison shows
faithful regeneration, because its records were produced by the same code. The independent check of the 67 integers
is program II, whose branching logic was written separately; the lattice-point enumerators of the two programs come
from the same author, so the two programs share that lineage. The ten-vector systems of the irrational step are
recomputed by a separate exact implementation (`tenvec.py`). Details are in the folder's README.

## Status, credit and attribution

- **AI assistance.** The research, the proofs, the programs and this manuscript were produced with substantial
  assistance from AI systems, which acted as researchers, programmers and internal referees. Section 12 of the paper
  describes their roles.
- **Review status.** The proofs and computations have been reviewed internally, by AI systems. An AI referee from a
  different developer re-derived the main steps with its own code. No independent human review has been completed.
- **Earlier work.** The companion preprint by the same author, *Four-dimensional lattices with a common index-two
  sublattice and equal theta series* (30 November 2026 edition, [doi:10.5281/zenodo.24702442](https://doi.org/10.5281/zenodo.24702442)),
  classifies pairs with a common sublattice of index two; the pairs here have least relative index three and lie
  outside it. The author's earlier release *Exactly three theta mates for a family of rank-four lattices*
  (version 1.0.0, [doi:10.5281/zenodo.23853936](https://doi.org/10.5281/zenodo.23853936)) treats a different family,
  with square determinants and multiplicity three; Section 11 of the paper explains why no member of either family is
  similar to a member of this one.
- **No priority claim.** Section 11 compares the family with the published four-dimensional examples that we could
  identify. Those comparisons separate the named examples; they do not exclude that this pair or family appeared
  elsewhere. We would welcome a reference.
- **Feedback.** Mathematical corrections are welcome.
- **Licence.** The code is MIT-licensed. The paper, its source, documentation, records and data are available under
  CC BY 4.0. [Licence terms and scope](LICENSE.md) · [Third-party material](THIRD_PARTY.md)
- **Cite as.** bigjokker (2026). *A two-parameter family of four-dimensional lattices with equal theta series and
  multiplicity exactly two at every ratio*. Preprint, final edition of 10 December 2026. Zenodo.
  [doi:10.5281/zenodo.24722247](https://doi.org/10.5281/zenodo.24722247). [Citation metadata](CITATION.cff)
  - Editions. Each edition is archived on Zenodo; the concept DOI resolves to the latest one:
    - all versions: [10.5281/zenodo.24722247](https://zenodo.org/doi/10.5281/zenodo.24722247);
    - final edition of 10 December 2026 (release v2026-12-10):
      [10.5281/zenodo.25068259](https://zenodo.org/doi/10.5281/zenodo.25068259);
    - release candidate rc2 of 1 December 2026 (release v2026-12-01-rc2):
      [10.5281/zenodo.24722248](https://zenodo.org/doi/10.5281/zenodo.24722248).
- **Contact.** wwwtim222@proton.me. Questions, corrections and literature references are welcome, by email or as a [GitHub issue](https://github.com/bigjokker/rank4-multiplicity-two/issues).

## Files

| Path | Content |
| --- | --- |
| [paper/main.pdf](paper/main.pdf), [paper/main.tex](paper/main.tex), `paper/tables/` | the paper, its LaTeX source and its three generated tables |
| [paper/SUMMARY.pdf](paper/SUMMARY.pdf), `paper/SUMMARY.tex` | the one-page summary |
| [check/](check/README.md) | the checks of the finite inputs, Appendix C and Remark 2.1, with literal inputs and recorded results |
| [reproduce/p2reader141/](reproduce/p2reader141/README.md) | the portable readers for the 67 exceptional integers and the irrational step: literal original programs (`orig/`), drivers, records, controls and recorded outputs |
| `SHA256SUMS` | SHA-256 of every other file in this archive |
| [CHANGES.md](CHANGES.md) | the changes between editions |
| [LICENSE.md](LICENSE.md), `LICENSES/`, [THIRD_PARTY.md](THIRD_PARTY.md), [CITATION.cff](CITATION.cff) | licences, third-party inventory, citation metadata |

To rebuild the PDF, run `tectonic -X compile main.tex` in a copy of `paper/`. With Tectonic 0.17.0 and
`SOURCE_DATE_EPOCH=1796860800`, our build from these sources reproduced `paper/main.pdf` byte for byte.
