# Recorded run

Recorded 2026-12-01 (UTC) on the project machine (Windows 11, run83 guard, 1 core). Command `python -I -B run_all.py`, one worker, low priority; result: ALL OK.
Interpreter: cpython 3.11.9 on win32.

| Check | Seconds | Peak memory of the process so far (MB) | Output equals expected/ |
|---|---|---|---|
| route1 | 157.1 | 26.3 | True |
| route2 | 49.2 | 59.3 | True |
| flips | 0.7 | 66.0 | True |
| tenvec | 0.0 | 66.0 | True |
| index2 | 1.7 | 76.6 | True |
| total | 208.9 | 80.2 | |

Peak memory is the peak working set (Windows) or maximum resident set (POSIX) of the single process that runs all checks in sequence.
