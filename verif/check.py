"""Verify the cone, the common parity and both nested generator matrices."""
from pathlib import Path
from functools import reduce
from operator import xor
from itertools import combinations, product
from collections import Counter

if not __debug__:
    raise SystemExit("Checks require assertions. Run Python without -O or -OO.")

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


assert len(P)==rank(P)==45
assert len(Z)==28 and len(W)==64 and total(D)==147 and 147 not in Z and D<=Z
assert Z=={mul(215,u)^mul(12,v)^mul(10,w) for u,v,w in product(K,repeat=3)
           if (mul(u,pw(v,2))^mul(v,pw(u,2))^pw(w,3))==0}
# Verify the parity moments of all 45 independent rows.
for j in range(87):
    powers=[pw(x,j) for x in F]
    for a in P:
        assert total(powers[x] for x in F if (a>>x)&1)==0
assert rank([a & mask(Z) for a in P])==21
assert rank([a & mask(Z) for a in A])==7
assert all((a & b & mask(Z)).bit_count()%2==0 for a in P for b in A)
blocks=cells(D)
triples=[b for b in blocks if len(b)==3]
assert len(triples)==5 and T in [set(b) for b in triples]
assert len(blocks)==15 and sum(len(b)==1 for b in blocks)==10
short=even(P,[mask(b) for b in blocks if len(b)==1])
assert len(short)==35
sums={pack((a&mask(b)).bit_count()%2 for a in short) for b in triples}
assert len(sums)==1 and 0 not in sums
print('Triples',triples,'singletons',[b[0] for b in blocks if len(b)==1])
for k,d,co in [(34,78,[91,227,103,18,11,0]),(32,80,[188,106,21,18,39,0])]:
    constraints=[mask(b) for b in blocks]+([1<<i for i in T] if k==32 else [])
    B=even(P,constraints)
    # Bound the loss for every word, including combinations of many rows.
    # Only the deleted part matters, so there are at most 1,024 patterns.
    tails={0}
    for row in B:
        deleted=row & mask(E)
        tails |= {t ^ deleted for t in tails}
    max_loss=max(t.bit_count() for t in tails)
    assert len(tails)==(1024 if k==34 else 256)
    assert 88-max_loss==d
    print('Deleted patterns',len(tails),'maximum weight loss',max_loss)
    live=sorted(set(F)-E)
    G=[restrict(a,live) for a in B]
    mat=(HERE/'data'/f'G231_{k}.txt').read_text(encoding='ascii').splitlines()
    assert mat==[''.join(str((a>>j)&1) for j in range(231)) for a in G]
    assert len(G)==rank(G)==k and len(live)==231
    cols={pack((a>>j)&1 for a in G) for j in range(231)}
    assert len(cols)==231 and 0 not in cols
    if k==34:
        big=G
    else:
        assert rank(big+G)==34
    a=pack(TR[total(mul(z,pw(x,s)) for z,s in zip(co,EXP))] for x in F)
    assert rank(B+[a])==k and a.bit_count()==88
    assert restrict(a,live).bit_count()==d
    print('Length 231, rank',k,'distance',d,'distinct nonzero columns',len(cols))
print('PASS. Nested codes and exact distances verified.')
