"""Fable522 after R136.  Direct scalar read at single ratios t = j/i with Astra's Round 136 reader, unchanged
(bot_work/round136/astra/lead/inverse.py is imported, not edited; nothing is written to her folder).

Purpose: an independent check of the deconvolution theorem at ratios that neither the certified interval [1/456, 8]
nor its images under the single-prime flips reach (for example t = 243 = 3^5, t = 457, t = 2401 = 7^4).
The reader returns every Gram with the target ordinary spectrum (to its stated cutoffs) and labels each as member A,
member B, a literal theta difference, or unresolved.

usage: r137_point.py OUT.json i/j [i/j ...]
"""
import importlib.util, json, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = ROOT / 'bot_work/round136/astra/lead/inverse.py'


def main():
    spec = importlib.util.spec_from_file_location('astra_inverse136', SRC)
    inv = importlib.util.module_from_spec(spec); spec.loader.exec_module(inv)
    out = []
    for arg in sys.argv[2:]:
        i, j = map(int, arg.split('/'))
        t0 = time.time()
        r = inv.run(i, j)
        rec = dict(i=r['i'], j=r['j'], cut=r['cut'], branches=r['branches'], counts=dict(r['counts']), unresolved=r['unresolved'],
                   seconds=round(time.time() - t0, 1))
        out.append(rec)
        print('RESULT', json.dumps(rec), flush=True)
        (HERE / sys.argv[1]).write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()
