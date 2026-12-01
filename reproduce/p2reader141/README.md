# Portable reader for the exceptional and irrational cases of Paper 2

This folder regenerates, from the theta-series data alone, the computations behind three steps of the paper
*A two-parameter family of four-dimensional lattices with equal theta series and multiplicity exactly two at every
ratio*:

1. **Program I at the 67 exceptional integers** (Lemma `lem:E`, Theorem `thm:rational`): the original scalar
   inverse reader, run at $(i,j)=(1,j)$ for every $j\in E$.
2. **Program II at the 67 flip images** (Appendix `app:E`): the independently written branching reader with the
   exact ellipsoid enumerator, run at the flip image $t^*\in[1/456,8]$ of every $j\in E$, together with an explicit
   computation of each flip chain $A(1,j)\mapsto D_{p}\cdots A(1,j)$.
3. **The irrational case** (Theorem `thm:irrational`): the two ten-vector systems, their determinants and their
   unique solutions, in the recorded reduced bases and in native coordinates.

Labels refer to the LaTeX source of the manuscript. Everything runs with the Python 3 standard library alone
(Python 3.9 or later; `math.lcm` with several arguments is used by an original file).

## Commands

Run from any directory; every path is resolved relative to this folder.

```
python -I -B run_all.py              # all checks; exit 0 iff all pass and every output equals expected/
python -I -B run_all.py --quick      # the same, programs I and II only at j = 1, 3, 49, 147
python -I -B run_all.py --controls   # all defect controls; exit 0 iff every defect is DETECTED
python -I -B run_all.py --control NAME      # one control: damaged-input, damaged-record, missing-branch,
                                            #   damaged-b, wrong-member
python -I -B route1.py | route2.py | flips.py | tenvec.py | index2.py      # one check (exit 0 = pass)
```

Option `--out DIR` (default `out/`) chooses where outputs are written. Every command first verifies
`MANIFEST.json` (SHA-256 of every file of this folder, paths relative to it). `--skip-manifest` exists only so that
the damaged-input control can show that the mathematics also rejects the damaged data.

## Layout

| Path | Content |
|---|---|
| `orig/` | Literal copies of the original programs and their data, byte for byte (see `PROVENANCE.json`). The layout mirrors the project folders because the unchanged programs locate their inputs relative to their own location (for example `inverse.py` sets `ROOT = HERE.parents[3]` and reads `ROOT/claude/r134/lead/out/FAM134.json`). Nothing in `orig/` is edited. |
| `inputs/` | Literal copies of the archived records: `R137_POINT_E.json` (program I), `EXCEPTIONS.json` (program II), `IRRATIONAL.json` (ten-vector systems), and the paper's Appendix E table. They are compared with, never used for, the decisions. |
| `common.py`, `route1.py`, `route2.py`, `flips.py`, `tenvec.py`, `index2.py`, `run_all.py`, `make_manifest.py` | New drivers and checks (Round 141). |
| `expected/` | The deterministic outputs of the recorded run; `run_all.py` compares fresh outputs with them byte for byte. |
| `PROVENANCE.json` | For each literal copy: project path, author, round, role, SHA-256, and the sealed project manifests that list the same SHA-256. |

### Original code and authors

| File | Author, round | Role here |
|---|---|---|
| `orig/bot_work/round136/astra/lead/inverse.py` | Astra, R136 | Program I (decision code, executed unchanged) |
| `orig/claude/r134/lead/eng/lat134.py`, `.../out/FAM134.json` | L-Claude, R134 | exact lattice helpers and family data, used by program I and for certificates |
| `orig/fable522/r137/r137_point.py` | Fable522, R137 | the original driver of program I; `route1.py` follows it |
| `orig/opus/r136/review/code/reader136r.py` | L-Opus, R136 | Program II branching reader (executed unchanged) |
| `orig/bot_work/round137/astra/finite.py`, `exact_shell.py`, `replay_paths.py` | Astra, R137 | Program II driver `exceptions()` and exact enumerator (executed unchanged) |
| `orig/bot_work/round136/astra/lead/irrational.py` | Astra, R136 | original ten-vector computation (SymPy); re-implemented exactly in `tenvec.py` |

**The one third-party name.** `inverse.py` contains `import sympy as sp` and never uses `sp`; `finite.py` imports
`Matrix, factorint` from SymPy and its function `exceptions()` uses only `factorint`. Before loading either file,
`common.sympy_names_reached` parses it and proves exactly this; then a stand-in module named `sympy` is installed
(always, so a SymPy installation makes no difference) whose `factorint` is exact trial division and whose other
names raise an error.

## The checks and what they rely on

### `route1.py` — program I at $(1,j)$, $j\in E$

`inverse.run(1, j)` from the literal `inverse.py`, as `r137_point.py` ran it. For every $j$ the regenerated record
`(i, j, cut, branches, counts, unresolved)` must equal the archived row of `R137_POINT_E.json` exactly (all fields
except `seconds`; `branches` is the full per-rank statistics `[states, distinct new states, kept]`). Every Gram
matrix that the reader identified with $A(j)$ or $B(j)$ gets an integral matrix $C$ with $C^{\mathsf T}NC=G$,
$|\det C|=1$, checked by exact products ($N$ the native form). The two native forms are shown non-isometric by an
exhaustive search. The exceptional set is recomputed from its definition and by enumeration of all $j\le21609$.

### `route2.py` — program II at the flip images

`exceptions()` from the literal `finite.py` chooses $t^*$ and calls `reader136r.read` with the enumerator
`exact_shell.short`. Each regenerated row must equal `EXCEPTIONS.json` (including the full branch statistics) and the
paper's Appendix E table. Each reading must return exactly the classes A and B, no unresolved Gram, no exhausted
cutoff; every A/B identification gets a certificate; the native members are non-isometric at $t^*$.

**Boundary cases.** At 16 flip images ($j=3,7,19,38,48,51,57,60,69,75,87,93,96,105,111,120$) the reader meets 48
candidates whose theta series agrees with the target through the bound $X$ but which are isometric to neither
member; it extends the comparison to $4X$ and rejects them at a recorded first difference (for $t^*=3$: norm 210,
2 vectors against 4). `route2.py` recomputes every such candidate's counts with the independent enumerator
`lat134.vectors` and confirms equality below and the recorded difference at that norm, which lies above $X$.

### `flips.py` — the 67 flip chains

Program II reads $t^*$, not $j$. The equality $m(j)=m(t^*)$ is Corollary `cor:fibre` ($D_p$ is a bijection of
theta fibres) with Theorem `thm:F2` (the action of $D_p$ on the family) and Corollary `cor:integers`. Independently
of the formula in `thm:F2`, this check computes each chain exactly: $D_pL=L+mL^\#$ with $m$ the prime-to-$p$ part of
$\det L$ (checks $[D_pL:L]=p^{v_p(\det L)}$ and $D_pL\subset L^\#$), rescales to the primitive even form, and
certifies isometry with the member $Y(i^*,j^*)$, $t^*=j^*/i^*$, where $Y=B$ exactly when the chain has an odd number
of flips at 3 and 19; it also shows non-isometry with the other member.

### `tenvec.py` — irrational ratios

The proof of `thm:irrational` reduces a competitor to a pair $(U,V)$ with $U+V\cong A(1)$ or $B(1)$ (this uses
`thm:rational` at $t=1$; $1\in E$ is read by both programs above) and then needs ten vectors on shells of $A(1)$ on
which the second form takes a single value. For each member: the reduced basis $G=T^{\mathsf T}(X_0+X_Y)T$, $T$ and
$T^{\mathsf T}X_YT$ equal `IRRATIONAL.json`; the greedy choice of `irrational.py` (shells to norm 200 in order,
singleton shells only, rank-raising vectors) reproduces the ten recorded vectors; the $10\times10$ matrix has
determinant 64 and the unique solution is the native second form. The same system in native coordinates
(`native_vectors`, $v=Tx$, rows = coefficients of $V_{11},V_{12},\dots,V_{44}$ in $V[v]$) has determinant $-64$
(member A) and $64$ (member B) and unique solution $X_Y$. Independently, every vector on the eight pivot shells
(norms 12, 14, 16, 18, 20, 26, 30, 32) is enumerated in native coordinates by `exact_shell.short`: the second form is
constant there, with the same value and shell size on both members. The rank of all singleton-shell rows through norm
30 is 9, so the shell of norm 32 is needed. $X_0,X_A,X_B$ are checked even and positive semidefinite.

### `index2.py` — positive control of the index-two step

See the section on the index-two step below.

## Completeness rules and the code that implements them

The completeness argument is Proposition `prop:complete` with Lemma `lem:step` (Appendix `app:readers`), first
written in the project note `INVERSE_SPECTRUM.md` (Round 136, section "Certified rational tests"). The drivers do not
re-prove it; they run the code that implements it and record where each rule sits.

| Rule (`lem:step`, `prop:complete`) | Program I, `inverse.py` | Program II, `reader136r.py` |
|---|---|---|
| next norm = least $n$ with $r(n)>r_L(n)$ | line 58 (half-norms $\le H$, $H=40\max(i,j)$, line 50) | lines 161-166 (norms $\le X$) |
| cutoff exhausted is an error | line 59 raises | lines 170-173, `no_next` (checked zero) |
| $\lvert B(y,b_i)\rvert\le Q[b_i]/2$ (inclusive) | line 64, `abs(k-a-b)<=b` | line 177, `range(-(Q//2), Q//2+1)` |
| norms of $y\pm b_i$ occur in $\theta$ | line 64 (half-norms of both, target known to $4H$) | lines 200-201 (when $\le X$) |
| sign of $y$ fixed ($y\mapsto-y$) | line 66, first nonzero inner product positive | none (both signs explored) |
| bordered Gram positive definite | line 69, `det > 0` | line 183, `det > 0` |
| sublattice counts never exceed $\theta$ (pruning) | lines 57 and 78 (through $H$) | line 192 (through $X$) |
| rank four: determinant $d$ or $4d$ | line 70 | line 186 |
| index two: 15 half-vector classes, keep even | `sat2`, lines 33-42, called at line 71 | `finish`, lines 212-230 (`x % 2`, `qn % 8`) |
| equivalent states | line 75: dedup by reduced Gram, unreduced chain basis kept (`following.append(g)`) | none |
| leaf theta equal to $\theta$ | line 80 (through $H$) | lines 236-239 (through $X$) |
| isometry with $A$ or $B$ | lines 87-88 (`lat134.isometric`) | line 242 (`isometric`, exhaustive) |
| other leaves | lines 89-92: theta to $4H$, else unresolved | lines 243-254: theta to $4X$, else unresolved |
| both natives must be found | line 93 raises | `ok = classes == ['A','B']` |

Notes. Line 64 also requires $k\le3H$; this loses nothing because $k\le a+2b\le3H$. The deduplication at line 75 is
sound because `lem:step`(ii) holds for every $v\in L$, not only for basis vectors, and the kept basis is the original
chain basis, so the hypothesis $Q[b_i]\le Q[y]$ of `lem:step`(iii) still holds.

**What the comparison with the records shows.** Both drivers compare the full branch statistics with the archived
runs, not only the final classes. The control `missing-branch` shows why: with the inner-product tuples whose last
entry is negative removed (program I), or with the extreme value $-Q[v]/2$ removed (program II), both readers still
return exactly $A$ and $B$, because each class is reached along several branches; only the branch statistics differ.
The records of program I were produced by the same code, so for program I this comparison proves faithful
regeneration, not completeness; the independence lies in program II, whose branching code was written separately.

## The index-two step is never used at the 67 integers, and is redundant

Both drivers count it. At all 67 integers program I never forms a bordered Gram of determinant $4d$ and program II
never reaches its index-two code (`index_two_step_total` in `ROUTE1.json`, `ROUTE2.json`: all zero).

**Lemma.** In `lem:step` at $r=3$, index $m=2$ is possible only with equality: the reduced generator $z'$ of the
saturation satisfies $Q[y]\le Q[z']\le(\tfrac34+\tfrac14)Q[y]$. Hence $Q[z']=Q[y]$, so $z'$ is itself a shortest
vector of $\Lambda\setminus L$, and $L+\mathbb{Z} z'$ is saturated. Therefore every lattice is reached along a greedy path with
$m=1$ at every step; the index-two branch of `prop:complete` is a safeguard that can be omitted.

`index2.py` still tests the code of that branch on inputs that use it: (a) `sat2` of program I, given each of the 15
index-two sublattices of the D4-type form $G_4$ (Gram of $2\mathbb{Z}^4+\mathbb{Z}(1,1,1,1)$) and of the reduced native forms at
$j=1,2,3,147$ (135 cases), always returns even overlattices of the right determinant, one of them certified isometric
to the original; (b) program II's `read`, with its family constants replaced by $G_4$ and zero second forms, takes
the index-two branch (7 index-two lattices, one accepted) and returns the single class of $G_4$; with the branch
disabled it still returns it, through a basis containing $(1,1,1,1)$, as the lemma predicts.

## Controls

`run_all.py --controls` runs each defect in a fresh process (a temporary copy of this folder where files are damaged)
and passes only if every defect is detected:

| Control | Defect | Expected detection |
|---|---|---|
| `damaged-input` | $X_B$ entry $75\to77$ in `FAM134.json` | manifest check fails; with it skipped, program I, `tenvec.py` and `flips.py` fail |
| `damaged-record` | last row ($j=147$) removed from both records | both routes refuse the record |
| `missing-branch` | see above | branch statistics differ from the records (both routes) |
| `damaged-b` | right-hand side of the norm-30 pivot of member A raised by 2 | solution is not the native second form |
| `wrong-member` | member exchange at 3 and 19 ignored | all 67 flip certificates fail |

## Outputs, determinism, run time

`out/ROUTE1.json`, `ROUTE2.json`, `FLIPS.json`, `TENVEC.json`, `INDEX2.json` and `SUMMARY.json` contain no timing,
paths or interpreter data and are byte-identical across runs; `run_all.py` compares the first five with `expected/`.
Times, peak memory and the interpreter version are in `out/*_RUNTIME.json` and `out/RUNTIME.json` (fields to ignore
when comparing: all of these files). The control records `out/CONTROL_*.json` contain exit codes and commands only.

Recorded run (see `RUNTIME_RECORDED.md`).
