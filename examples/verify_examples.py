"""Tables table_examples_small and table_examples_8div of Appendix app_examples.
A vector of F_2^k is an integer (binary expansion); the line a:b is {a, b, a^b}, the plane a:b:c is the 7 non-zero vectors of <a,b,c>.
Checks: the parts are pairwise disjoint, the type (numbers of planes, lines, points) is as stated, the union spans PG(k-1,2) with the
stated k, the cardinality n is as stated and the set is 4-divisible (small table; 8-divisible for 2^8 1^8) resp. 8-divisible (second table),
i.e., n minus the number of points in each hyperplane is divisible by 4 resp. 8.  Usage: python3 verify_examples.py"""
import re, os
HERE = os.path.dirname(os.path.abspath(__file__))
def ints(s): return [int(x) for x in re.findall(r'\d+', s)]
def groups(s, m):
    out = []
    for g in [x.strip() for x in s.split(',') if x.strip()]:
        v = ints(g); assert len(v) == m, g; out.append(v)
    return out
def span(vs):
    S = {0}
    for x in vs: S |= {y ^ x for y in S}
    return S
def rank(vs): return len(span(vs)).bit_length() - 1
def check(label, planes, lines, points, k, D, n=None, typ=None):
    parts = [span(p) - {0} for p in planes] + [span(l) - {0} for l in lines] + [{p} for p in points]
    assert [len(span(p)) for p in planes] == [8] * len(planes) and [len(span(l)) for l in lines] == [4] * len(lines), label
    S = set().union(*parts)
    assert sum(len(x) for x in parts) == len(S), (label, 'parts not disjoint')
    assert rank(sorted(S)) == k, (label, 'rank', rank(sorted(S)), k)
    if n is not None: assert len(S) == n, (label, len(S), n)
    if typ is not None: assert (len(planes), len(lines), len(points)) == typ, (label, 'type')
    for u in range(1, 1 << k):
        inside = sum(1 for p in S if bin(p & u).count('1') % 2 == 0)
        assert (len(S) - inside) % D == 0, (label, 'divisibility', u)
    print('ok', label, 'n =', len(S), 'k =', k, 'divisible by', D)
cnt = 0
for l in open(os.path.join(HERE, 'examples_small.tsv')):
    if l.startswith('#'): continue
    c = l.rstrip('\n').split('\t')
    typ = tuple(int(x) for x in re.findall(r'\d+', c[0]))  # 2^{b}1^{c}: exponents b, c
    t = re.findall(r'(\d)\^\{(\d+)\}', c[0]); b = int(t[0][1]); cc = int(t[1][1])
    k = int(re.search(r'PG\((\d+),2\)', c[1]).group(1)) + 1
    check('small ' + c[0], [], groups(c[4], 2), ints(c[3]), k, 8 if (b, cc) == (8, 8) else 4, typ=(0, b, cc)); cnt += 1
for l in open(os.path.join(HERE, 'examples_8div.tsv')):
    if l.startswith('#'): continue
    c = l.rstrip('\n').split('\t')
    t = {int(a): int(e) for a, e in re.findall(r'(\d)\^\{(\d+)\}', c[1])}
    check('8div n=%s %s' % (c[0], c[1]), groups(c[3], 3), groups(c[4], 2), ints(c[5]), int(c[2]), 8, n=int(c[0]),
          typ=(t.get(3, 0), t.get(2, 0), t.get(1, 0))); cnt += 1
print('rows verified:', cnt)
