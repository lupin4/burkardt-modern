"""Every routine in src/modern against its original, statement by statement.
Run by `make test`. Also fails if a modern file calls a routine its original
defines and it does not.

Independent of scripts/modernize.py on purpose. Comments, case, spacing and continuations
are dropped (strings kept verbatim). Only these rewrites count as equal:
kind=4 -> default, real(kind=8) -> double precision, real(x,kind=8) -> dble(x),
and a RETURN directly before the routine's END.
"""
import difflib
import re
import sys
from pathlib import Path

STR = re.compile(r"'(?:[^']|'')*'|\"(?:[^\"]|\"\")*\"")


def statements(path):
    strings, out, cur = [], [], ''
    for line in path.read_text(encoding='utf-8', errors='replace').splitlines():
        buf, i = '', 0
        while i < len(line):
            c = line[i]
            if c == '!':
                break
            if c in '\'"':
                m = STR.match(line, i)
                if not m:
                    raise SystemExit(f'{path}: open string: {line}')
                strings.append(m.group())
                buf += f'\x01{len(strings) - 1}\x02'
                i = m.end()
                continue
            buf += c
            i += 1
        buf = re.sub(r'\s+', '', buf).lower()
        if not buf:
            continue
        if cur and buf[0] == '&':
            buf = buf[1:]
        cur += buf
        if cur.endswith('&'):
            cur = cur[:-1]
            continue
        out.append(cur)
        cur = ''
    return [(s, strings) for s in out]


def casts(s):
    i = 0
    while True:
        m = re.compile(r'(?<![a-z0-9_])real\(').search(s, i)
        if not m:
            return s
        depth, j = 0, m.end() - 1
        while True:
            depth += {'(': 1, ')': -1}.get(s[j], 0)
            if depth == 0:
                break
            j += 1
        inner = s[m.end():j]
        if inner.endswith(',kind=8'):
            s = s[:m.start()] + 'dble(' + inner[:-7] + ')' + s[j + 1:]
        i = m.start() + 4


def canon(s, strings):
    s = re.sub(r'integer\((kind=)?4\)', 'integer', s)
    s = re.sub(r'logical\((kind=)?4\)', 'logical', s)
    s = re.sub(r'real\((kind=)?4\)', 'real', s)
    s = re.sub(r'real\((kind=)?8\)', 'doubleprecision', s)
    s = re.sub(r'(integer|complex)\(kind=8\)', r'\1(8)', s)
    s = re.sub(r',kind=4\)', ')', s)
    s = casts(s)
    return re.sub('\x01(\\d+)\x02', lambda m: strings[int(m.group(1))], s)


HEAD = re.compile(r'(?:recursive|pure|elemental|integer|real|doubleprecision|logical|complex(?:\(8\))?|'
                  r'character(?:\([^)]*\))?)*(subroutine|function|program)([a-z]\w*)(?:\(.*\))?(?:result\(\w+\))?$')


def routines(path):
    got, name, body = {}, None, []
    for s, strings in statements(path):
        s = canon(s, strings)
        if name is None:
            m = HEAD.match(s)
            if not m:
                raise SystemExit(f'{path}: statement outside a routine: {s[:80]}')
            name, body = m.group(2), [s]
            continue
        body.append(s)
        if re.fullmatch(r'end((subroutine|function|program)\w*)?', s):
            if body[-2] == 'return':
                del body[-2]
            got.setdefault(name, []).append(body[:-1])
            name = None
    if name:
        raise SystemExit(f'{path}: {name} has no END')
    return got


# Deliberate fixes. Anything else that differs, or one of these lost, fails.
FIXED = {
    ('core/geometry.f90', 'triangle_point_dist_3d'),  # 285ae87: ignored the interior
    ('core/geometry.f90', 'triangle_point_near_3d'),  # 285ae87: new, called by the above
    # both passed an argument the writer does not take, so it read a garbage name length
    ('surface/bezier_surface.f90', 'bezier_surface_node_write'),
    ('surface/bezier_surface.f90', 'bezier_surface_rectangle_write'),
    ('triangulation/geompack.f90', 'r8tris2'),        # 111eee7: no print, no stop
    ('triangulation/triangulation.f90', 'r8tris2'),   # 111eee7: no print, no stop
}

root = Path(__file__).resolve().parent.parent / 'src'
same, differ, missing = 0, set(), 0
for mod in sorted((root / 'modern').rglob('*.f90')):
    rel = mod.relative_to(root / 'modern').as_posix()
    o, m = routines(root / 'original' / rel), routines(mod)
    for n in m:
        if m[n] == o.get(n):
            same += len(m[n])
            continue
        differ.add((rel, n))
        if (rel, n) not in FIXED:
            print(f'DIFFERS {rel} {n}')
            for line in difflib.unified_diff(sum(o.get(n, []), []), sum(m[n], []), n=0, lineterm=''):
                print('   ', line[:170])
    code = STR.sub('', ' '.join(s for bodies in m.values() for b in bodies for s in b))
    called = set(re.findall('(?<![a-z0-9_])(?:call)?([a-z][a-z0-9_]*)', code))
    for n in sorted(called & (o.keys() - m.keys())):
        print(f'MISSING {rel} calls {n}')
        missing += 1
for rel, n in sorted(FIXED - differ):
    print(f'FIX LOST {rel} {n}')
ok = differ == FIXED and not missing
print(f'SOURCE {"PASS" if ok else "FAIL"}: {same} routines match the original, '
      f'{len(differ)} differ ({len(FIXED)} expected), {missing} missing helpers')
sys.exit(not ok)
