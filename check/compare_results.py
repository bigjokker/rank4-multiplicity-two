"""Compare a fresh result file with the recorded one, ignoring only run-dependent fields.

    python -I -B compare_results.py NEW.json RECORDED.json

Ignored keys (anywhere in the JSON tree): timing_seconds, python, seconds, console_window (the Windows console
handle, None on other systems). Everything else must be equal, including
key sets, list lengths and order. Exit code 0 iff equal. Standard library only."""
import json
import sys

IGNORE = {'timing_seconds', 'python', 'seconds', 'console_window'}


def diff(x, y, path, out):
    if type(x) is not type(y):
        out.append('type differs at ' + path)
    elif isinstance(x, dict):
        for k in sorted(set(x) | set(y)):
            if k in IGNORE:
                continue
            if k not in x or k not in y:
                out.append('key %s only in %s' % (path + '/' + k, 'recorded' if k not in x else 'new'))
            else:
                diff(x[k], y[k], path + '/' + k, out)
    elif isinstance(x, list):
        if len(x) != len(y):
            out.append('length differs at %s: %d vs %d' % (path, len(x), len(y)))
        else:
            for i, (p, q) in enumerate(zip(x, y)):
                diff(p, q, '%s[%d]' % (path, i), out)
    elif x != y:
        out.append('value differs at %s: %r vs %r' % (path, x, y))


def main():
    new = json.load(open(sys.argv[1], encoding='utf-8'))
    rec = json.load(open(sys.argv[2], encoding='utf-8'))
    out = []
    diff(new, rec, '', out)
    for line in out[:50]:
        print(line)
    print('EQUAL (ignoring %s)' % ', '.join(sorted(IGNORE)) if not out else 'DIFFERENT: %d differences' % len(out))
    return 0 if not out else 1


if __name__ == '__main__':
    sys.exit(main())
