"""Independent checks for the ISIT paper. CPython >=3.10, no dependencies.
Bit i of a packed word is the symbol at the field element encoded by i.
Use --export to regenerate the seven matrices.
"""
from pathlib import Path
from functools import reduce
from operator import xor
from itertools import combinations, product
from collections import Counter
import argparse

HERE = Path(__file__).resolve().parent
F = range(256)
EXP = (1, 5, 9, 17, 21, 37)
ALL = (1 << 256) - 1

# Generate GF(256) logarithms from multiplication by the indeterminate.
antilog = [1]
for _ in range(255):
    x = antilog[-1] << 1
    antilog.append(x ^ (0x11D if x >= 256 else 0))
assert set(antilog) == set(range(1, 256)) and antilog[-1] == 1
log = {v: j for j, v in enumerate(antilog[:-1])}

def mul(a, b):
    return antilog[(log[a]+log[b]) % 255] if a and b else 0

def pw(a, n):
    return antilog[log[a]*n % 255] if a else int(n == 0)

def total(a):
    return reduce(xor, a, 0)

def trace(x):
    return total(pw(x, 1 << j) for j in range(8))

TR = [trace(x) for x in F]
assert set(TR) == {0, 1}

def pack(bits):
    return sum(z << i for i, z in enumerate(bits))

def mask(points):
    return sum(1 << x for x in set(points))

def restrict(row, points):
    return pack((row >> j) & 1 for j in points)

def elimination(rows):
    """Keep a change-of-basis mask for each binary pivot."""
    table = {}
    for j, a in enumerate(rows):
        c = 1 << j
        while a:
            i = a.bit_length() - 1
            if i not in table:
                table[i] = a, c
                break
            b, t = table[i]
            a, c = a ^ b, c ^ t
    return table

def rank(rows):
    return len(elimination(rows))

def solve(table, v):
    c = 0
    while v:
        a, b = table[v.bit_length()-1]
        v, c = v ^ a, c ^ b
    return c

def word(rows, m):
    return total(a for i, a in enumerate(rows) if m >> i & 1)

def even(rows, checks):
    rows = list(rows)
    for h in checks:
        odd = [i for i, a in enumerate(rows) if (a & h).bit_count() % 2]
        if odd:
            for i in odd[1:]:
                rows[i] ^= rows[odd[0]]
            rows.pop(odd[0])
    return rows

def orbit(i):
    return {(i << j) % 255 for j in range(8)}

A = [ALL]+[pack((x >> j) & 1 for x in F) for j in range(8)]
RAW = [ALL]+[pack(TR[mul(1 << j, pw(x, s))] for x in F)
             for s in EXP for j in range(8)]
P = [RAW[m.bit_length()-1] for _, m in elimination(RAW).values()]
K = [x for x in F if pw(x, 4) == x]
W = [x for x in F if total(pw(x, 4**i) for i in range(4)) == 0]

def hermitian(x):
    return total(pw(x, 4**i + 2*4**j) for j in range(3) for i in range(j+1))

Z = {x for x in W if not hermitian(x)}
D = {129, 201, 219}
T = {0, 18, 72}
E = Z - D

def cells(d):
    p, q, r = d
    blocks = {}
    for x in sorted(Z - set(d)):
        label = min(x, x ^ p ^ q, x ^ p ^ r, x ^ q ^ r)
        blocks.setdefault(label, []).append(x)
    return list(blocks.values())

def old_to_new(x):
    return mul(6, x) ^ 31

def bits(v, n):
    return ''.join(str((v >> j) & 1) for j in range(n))

# Each row gives coefficients of x, x^5, x^9, x^17, x^21 in the absolute trace.
WITNESSES = [(91,227,103,18,11), (195,119,106,6,85), (188,106,21,18,39)]
# Number of split triples, shorten, puncture, restore x=0, witness index.
RECIPES = [
    (0,0,0,1,0), (0,0,0,0,0), (1,0,0,0,2), (0,0,1,0,0),
    (0,1,0,0,1), (1,0,1,0,2), (0,1,1,0,1)
]

def verify(export):
    assert len(P) == rank(P) == 45 and not any(a.bit_count() % 2 for a in P)
    S = {0}.union(*(orbit(i) for i in EXP))
    roots = set().union(*(orbit(i) for i in range(1,87)))
    assert len(S) == 45 and roots == set(range(255)) - {-j % 255 for j in S}
    assert all(j in S for s in S for j in range(256) if (j & s) == j)
    product_code = [a & b for a in A for b in P]
    product_exp = {(a+b) % 255 for a in S for b in {0}|orbit(1)}
    assert len(product_exp) == 143
    assert {min(orbit(u)) for u in product_exp if u.bit_count() == 4} == {23,29,39,43,45,53,85}
    assert all(u.bit_count() <= 4 for u in product_exp)
    assert rank(product_code) == 143
    assert rank([a & mask(W) for a in product_code]) == 56
    rm3 = [ALL]+[reduce(int.__and__, u) for j in (1,2,3) for u in combinations(A[1:], j)]
    assert rank(rm3) == 93 and rank(rm3 + product_code) == 143
    print('BCH generator rank 45, roots 1..86, even extension. Product rank 143, contains RM(3,8).')
    assert len(W) == 64 and len(Z) == 28 and {hermitian(x) for x in W} == {0,1}
    assert K == [0,1,214,215]
    # Compare intrinsic form and the project's coordinates.
    points = set()
    for u,v,w in product(K, repeat=3):
        x = mul(215,u) ^ mul(12,v) ^ mul(10,w)
        points.add(x)
        assert x in W and hermitian(x) == mul(u,pw(v,2)) ^ mul(v,pw(u,2)) ^ pw(w,3)
    assert points == set(W)
    assert rank([a & mask(Z) for a in P]) == 21
    assert all((a & mask(Z)).bit_count() % 2 == 0 for a in product_code)
    R = [a for a, _ in elimination([v & mask(Z) for v in A]).values()]
    assert len(R) == 7
    assert Counter(word(R,i).bit_count() for i in range(128)) == {0:1,12:63,16:63,28:1}
    # On a translate avoiding zero, the six linear evaluations have two
    # nonzero weights. Adjoining the constant also gives weight 28.
    shift = min(set(W) - Z)
    translated = mask(x ^ shift for x in Z)
    linear = [a for a, _ in elimination([v & translated for v in A[1:]]).values()]
    assert len(linear) == 6
    assert Counter(word(linear,i).bit_count() for i in range(64)) == {0:1,12:28,16:35}
    assert rank(linear + [translated]) == 7
    # Directly count distinct affine images, using scalar representatives modulo K*.
    images = {mask(mul(a,x) ^ b for x in Z)
              for a in antilog[:85] for b in F}
    assert len(images) == 21760
    assert max((mask(Z)&other).bit_count() for other in images if other != mask(Z)) <= 16
    assert all(len(Z & {x^u for x in Z}) == 12 for u in W if u)
    print('28 points, local ranks 21+7, weights 0/12/16/28 with counts 1/63/63/1. Images',len(images))
    counts = Counter()
    for d in combinations(sorted(Z), 3):
        B = cells(d)
        good = total(d) not in Z
        assert Counter(map(len,B)) == ({1:10,3:5} if good else {1:1,2:12})
        if good:
            assert len(even(P, map(mask,B))) == 34
        counts[good] += 1
    assert counts[True] == 2016 and len(images)*counts[True] == 43868160
    print('Distinct deletion sets from the construction', len(images)*counts[True])
    assert D <= Z and total(D) == 147 and 147 not in Z
    grid = []
    for label in range(16):
        a = 129 ^ word([129^b for b in (0,1,7,24)], label)
        grid.append(sorted(Z & {a,a^18,a^72,a^90}))
    assert grid == [[129,201,219],[0,18,72],[1,19,91],[128],[7,21,93],[134],[149],[92],
                    [24,66,80],[195],[208],[25],[214],[31],[12],[141,159,215]]
    blocks = cells(D)
    assert sorted(grid[1:]) == sorted(blocks)
    triples = [b for b in blocks if len(b)==3]
    assert set(triples[0]) == T and rank([a & mask(E) for a in P]) == 21
    print('Good sections', counts[True], 'out of', sum(counts.values()), 'D =', sorted(D))
    print('Triples', triples, 'singletons', [b[0] for b in blocks if len(b)==1])
    shortened = even(P, [mask(b) for b in blocks if len(b)==1])
    assert len(shortened) == 35
    assert len({pack((a & mask(b)).bit_count()%2 for a in shortened) for b in triples}) == 1
    for t in range(6):
        for split in combinations(triples,t):
            C = even(P, [mask(b) for b in blocks]+[1<<x for b in split for x in b])
            assert len(C) == 34-2*t and rank([a & mask(E) for a in C]) == 10-2*t
    print('All 32 refinements of this section have predicted dimensions and projected ranks.')
    witnesses = []
    for j, coeff in enumerate(WITNESSES):
        w = pack(TR[total(mul(c,pw(x,s)) for c,s in zip(coeff,EXP))] for x in F)
        assert w.bit_count() == 88 and rank(P+[w]) == 45
        assert all((w & mask(b)).bit_count() % 2 == 0 for b in blocks)
        weights = [restrict(w,range(i,i+64)).bit_count() for i in range(0,256,64)]
        assert weights == [[22,22,22,22],[20,24,24,20],[24,20,24,20]][j]
        assert (w & mask(E)).bit_count() == (8 if j==2 else 10)
        assert (w & mask(T)).bit_count() == (0 if j == 2 else 2)
        assert [(w>>x)&1 for x in (11,13)] == [[1,0],[0,1],[1,1]][j]
        assert [x for x in sorted(E) if w>>x&1] == [
            [7,18,19,21,24,72,80,91,141,215],
            [7,18,19,66,72,80,91,93,141,215],
            [1,7,19,66,80,93,141,159]][j]
        print('Witness', 'ABC'[j], coeff, 'quarters',weights,'bits 11,13',bits(w>>11,1)+bits(w>>13,1),
              'deleted ones', [x for x in sorted(E) if w >> x & 1])
        witnesses.append(w)
    if export:
        (HERE/'data').mkdir(exist_ok=True)
    for t, sh, pu, back, j in RECIPES:
        C = even(P, [mask(b) for b in blocks]+([1<<x for x in T] if t else [])+([1<<11] if sh else []))
        live = sorted((set(F)-E-({11} if sh else set())-({13 if sh else 11} if pu else set())) |
                      ({0} if back else set()))
        B = [restrict(a,live) for a in C]
        n,k,d = 231+back-sh-pu,34-2*t-sh,78+2*t-pu
        assert rank(B) == len(B) == k and len(live) == n
        cols = {pack((a >> x) & 1 for a in C) for x in live}
        assert 0 not in cols and len(cols)==n
        w = witnesses[j]
        assert rank(C+[w]) == k and restrict(w,live).bit_count() == d
        m = solve(elimination(B),restrict(w,live))
        assert word(B,m) == restrict(w,live)
        print(f'[{n},{k},{d}] rank {rank(B)}, witness {"ABC"[j]}, regenerated message {m}')
        target = HERE/'data'/f'G{n}_{k}.txt'
        expected = ''.join(bits(a,n)+'\n' for a in B)
        if export:
            target.write_text(expected,encoding='ascii')
        else:
            assert target.read_text(encoding='ascii') == expected, target.name
    print('PASS. Lower bounds and exhaustiveness of the support classification use the paper proofs.')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please enable assertions (omit -O).')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--export',action='store_true')
    args = ap.parse_args()
    verify(args.export)
