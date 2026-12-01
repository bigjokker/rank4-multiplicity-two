# Third-party material

This archive contains no third-party source code and no third-party data files. Every program and every JSON input
or record in it was written or generated within the project, with AI assistance (see the paper, Section 12). The
exceptional-integer readers under `reproduce/` are literal copies of the project's own earlier programs; they are kept
byte for byte so that the recorded runs can be repeated unchanged.

## Included

| Material | Where | Owner and licence |
| --- | --- | --- |
| Embedded font subsets: Latin Modern (LMRoman, LMRomanCaps, LMMono) | `paper/main.pdf`, `paper/SUMMARY.pdf` | GUST e-foundry; GUST Font License |
| Embedded font subsets: Computer Modern and AMS Type 1 fonts (CMR, CMMI, CMSY, CMEX, CMSS, MSAM, MSBM, EUFM) | `paper/main.pdf`, `paper/SUMMARY.pdf` | American Mathematical Society; SIL Open Font License 1.1 |
| Licence texts | `LICENSES/MIT.txt`, `LICENSES/CC-BY-4.0.txt` | the MIT License template; the Creative Commons legal code, reproduced unmodified |
| Quoted or restated published results | `paper/main.tex`, `paper/main.pdf` | each is attributed in the text and listed in the bibliography (for example the transformation law of Rains and Sloane, Theorem 5) |

## Needed but not included

| Software | Used for | Licence |
| --- | --- | --- |
| Python 3 and its standard library | every program in `check/` and `reproduce/` | Python Software Foundation License |
| PARI/GP (optional) | the three-line check of the example in Section 1.2 of the paper | GNU GPL |
| Tectonic and the LaTeX classes and packages named in `paper/main.tex` (amsart, geometry, amsmath, amssymb, amsthm, mathtools, booktabs, array, longtable, enumitem, hyperref) | rebuilding the PDF files | MIT (Tectonic); LaTeX Project Public License (classes and packages) |
| SageMath (not needed to run anything here) | the mass of the genus quoted in Remark 2.1 of the paper | GNU GPL |

Cited works are listed in the bibliography of the paper. None of them is reproduced in this archive.
