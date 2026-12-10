# Changes between editions

## Final edition of 10 December 2026 (release v2026-12-10)

There is no mathematical change. The theorems, proofs, tables, programs, inputs and recorded outputs are those of
release candidate rc2. The changes are editorial:

- `paper/main.tex` and `paper/SUMMARY.tex`: the edition line reads "final edition of December 10, 2026"; nothing else in
  the sources changed. Both PDF files were rebuilt with Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1796860800`.
- `README.md`: the edition line, a paragraph that describes what the rerun under `reproduce/` does and does not show, the
  citation (concept DOI, list of editions), the file table and the rebuild epoch.
- `CITATION.cff`: version `2026-12-10`, the concept DOI as the citation DOI, rc2 listed as the earlier version.
- `CHANGES.md`: this file (new).
- `SHA256SUMS`: regenerated.

Unchanged byte for byte: everything under `check/` and `reproduce/`, `paper/tables/`, `LICENSE.md`, `LICENSES/` and
`THIRD_PARTY.md`.

Review status is unchanged: the proofs and computations have been reviewed internally by AI systems, and no independent
human review has been completed.

## Release candidate rc2 of 1 December 2026 (release v2026-12-01-rc2)

The first public edition, archived as [doi:10.5281/zenodo.24722248](https://doi.org/10.5281/zenodo.24722248). A later
commit on the main branch added the Zenodo DOI badge and the DOIs to `README.md` and `CITATION.cff` and updated
`SHA256SUMS`; the tagged files and the release assets were not changed. An earlier candidate, rc1, was prepared locally
and not published.
