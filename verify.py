#!/usr/bin/env python3
"""Exact finite examples for continuous split-state coding.

Run with Python 3.9 or newer, with assertions enabled. All examples use
public data and standard library arithmetic. They do not test LWE hardness.
"""
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import accumulate, combinations, product
from math import ceil, factorial, isqrt
from pathlib import Path
from random import Random
from typing import NamedTuple

if not __debug__:
    raise RuntimeError("Use the default Python assertion settings.")


def field_table(q, modulus):
    """Binary polynomial basis, with the leading term in the modulus."""
    def multiply(a, b):
        out = 0
        while b:
            if b & 1:
                out ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= modulus
        return out

    table = [[multiply(a, b) for b in range(q)] for a in range(q)]
    for row in table[1:]:
        assert sorted(row) == list(range(q))
    return table


def separating_advice():
    # p=4, T=3, degree <=2 on F_64, ordered by low coefficient first.
    q = 64
    mul = field_table(q, 0b1000011)
    assert q > 4 * 3 * 4 >= q // 2
    masks = Counter()
    for diff in range(1, 1 << 16):
        c, b, a = diff & 63, (diff >> 6) & 63, diff >> 12
        hit = 0
        for x in range(q):
            if mul[mul[a][x] ^ b][x] == c:
                hit |= 1 << x
        masks[hit] += 1
    roots = [bin(mask).count("1") for mask in masks]
    assert max(roots) == 2 and sum(masks.values()) == 65535
    # Each changed word rules out at most two positions on the honest graph.
    assert 3 * max(roots) < q
    # An explicit list realizing six excluded evaluation points.
    bad = [3, 12, 48]
    assert all(key in masks for key in bad)
    assert (bad[0] | bad[1] | bad[2]) == 63
    print("advice: 65535 differences, at least 58 separating points for T=3")


def base_encryption():
    # Base cipher, m=ell=2. The nonce is the constant coefficient.
    mul = field_table(4, 0b111)
    words = list(product(range(4), repeat=3))
    keys = list(product(range(4), repeat=6))
    for msg in range(4):
        posterior = defaultdict(list)
        moment = F(0)
        means = Counter()
        for key in keys:
            a, u, v, j, h, c = key
            sx = sz = 0
            for nonce in range(4):
                text = msg ^ a ^ mul[u][nonce]
                tag = c ^ mul[h][nonce ^ mul[text][j]]
                posterior[nonce, text, tag].append(key)
                sx += (-1) ** (tag & 1)
                sz += (-1) ** (text & 1)
            means["x"] += sx
            means["z"] += sz
            # Pauli X,Z anticommute. The centered square is scalar.
            moment += F(16 * sx * sx + 9 * sz * sz, 25 * 16)
        assert len(posterior) == 64
        assert means["x"] == means["z"] == 0
        assert moment / len(keys) == F(17, 50)
        worst = 0
        for old in words:
            group = posterior[old]
            assert len(group) == 256
            assert len({(u, v, j, h) for a, u, v, j, h, c in group}) == 256
            for new in words:
                nonce, text, tag = new
                hits = sum(c ^ mul[h][nonce ^ mul[text][j]] == tag
                           for a, u, v, j, h, c in group)
                if old == new:
                    assert hits == len(group)
                else:
                    worst = max(worst, hits)
        assert F(worst, 256) == F(7, 16)
    # Check the extra tags with m=2, b=1, two indices and arbitrary unshifted rows.
    histogram = Counter()
    for x, z0, z1, shift in product(range(64), range(4), range(4), range(16)):
        a, b, c, d = [(shift >> i) & 1 for i in range(4)]
        evals = [x & 1, bin(x).count("1") & 1]
        offsets = []
        for i, z in enumerate((z0, z1)):
            left = (z & 1) ^ (a * b ** i)
            right = (z >> 1) ^ (c * d ** i)
            offsets.append(evals[left] * right)
        # Separate low-to-high bit ordering from Horner evaluation.
        reference = []
        for row, dl, dr in ((z0, a, c), (z1, a & b, c & d)):
            point, multiplier = (row % 2) ^ dl, (row // 2) ^ dr
            y = 0
            for coef in format(x, "06b"):
                y = (point & y) ^ int(coef)
            reference.append(multiplier & y)
        assert offsets == reference
        histogram[tuple(offsets)] += 1
    assert [histogram[z] for z in product(range(2), repeat=2)] == [
        9728, 2560, 2560, 1536]
    print("encryption: 4 messages, 4096 keys, 4 nonces, moment 17/50,"
          " posterior maximum 7/16, 16384 mask cases")


# Rational 2 by 2 real matrices in row-major order.
I = (1, 0, 0, 1)
ZERO = (0, 0, 0, 0)
X = (0, 1, 1, 0)
Z = (1, 0, 0, -1)


def add(*matrices):
    return tuple(sum(values) for values in zip(*matrices)) if matrices else ZERO


def scale(c, a):
    return tuple(c * entry for entry in a)


def sub(a, b):
    return add(a, scale(-1, b))


def tr(a):
    return a[0] + a[3]


def transpose(a):
    return a[0], a[2], a[1], a[3]


def times(a, b):
    e, f, g, h = a
    i, j, k, l = b
    return e*i + f*k, e*j + f*l, g*i + h*k, g*j + h*l


def congruence(a, v):
    return times(transpose(v), times(a, v))


def inverse(a):
    e, f, g, h = a
    return scale(F(1, e*h-f*g), (h, -f, -g, e))


def le(a, b):
    e, f, g, h = sub(b, a)
    return f == g and e >= 0 and h >= 0 and e*h >= f*g


def density(a):
    return F(sum(x*x for x in a), 2)


def projector(direction, sign):
    return scale(F(1, 2), add(I, scale(sign, direction)))


P = [projector(d, s) for d in (Z, X) for s in (1, -1)]
assert times(Z, X) == scale(-1, times(X, Z))


def spectral_check(m, d, theta):
    """Certify d = 1[m>theta I] without a floating point eigensolver."""
    q = sub(I, d)
    assert transpose(d) == d and times(d, d) == d
    assert times(m, d) == times(d, m)
    assert le(ZERO, m) and le(congruence(m, q), scale(theta, q))
    # This test uses a stricter lower bound on the designated high space.
    if d != ZERO:
        assert le(scale(theta + F(1, 1024), d), congruence(m, d))


def right_instrument():
    # Two C labels, two first outcomes and two final outcomes. The first
    # outcome depends on C in the direct POVM. The two-stage POVM recovers
    # that dependence after jointly selecting C with weight 2*1[C=K].
    bias = F(120, 169)
    roots = [(F(3, 5), 0, 0, F(4, 5)), (F(4, 5), 0, 0, F(3, 5))]
    means = [times(g, g) for g in roots]
    effects = {}
    for c, y, o in product(range(2), repeat=3):
        offset = scale((-1)**(c+y)*bias*F(12, 25), X)
        b = add(scale(F(1, 2), add(means[y], offset)),
                scale(F((-1)**o, 32), Z))
        assert le(ZERO, b)
        effects[c, y, o] = b
    for c in range(2):
        assert add(*(effects[c, y, o] for y, o in product(range(2), repeat=2))) == I
    for y, root in enumerate(roots):
        g = scale(F(1, 2), add(*(effects[c, y, o]
                                for c, o in product(range(2), repeat=2))))
        assert g == means[y]
        r = {(c, o): scale(F(1, 2), congruence(effects[c, y, o], inverse(root)))
             for c, o in product(range(2), repeat=2)}
        assert add(*r.values()) == I
        assert times(g, r[0, 0]) != times(r[0, 0], g)
        err1, err2 = ZERO, ZERO
        for k in range(2):
            h = scale(2, add(r[k, 0], r[k, 1]))
            sqrt_h = add(scale(F(12, 13), I), scale(F((-1)**(k+y)*5, 13), X))
            assert le(ZERO, sqrt_h) and times(sqrt_h, sqrt_h) == h
            n = [congruence(scale(2, r[k, o]), inverse(sqrt_h)) for o in range(2)]
            assert add(*n) == I
            for o in range(2):
                recovered = congruence(congruence(n[o], sqrt_h), root)
                assert recovered == effects[k, y, o]
            err1 = add(err1, times(sub(sqrt_h, I), sub(sqrt_h, I)))
            err2 = add(err2, times(sub(h, I), sub(h, I)))
        assert scale(F(1, 2), err1) == scale(F(2, 13), I)
        assert scale(F(1, 2), err2) == scale(bias*bias, I)
    # Rotate the real effect to the Pauli Y direction on Bob's side.
    # Complex matrices are pairs of rational matrices (real, imaginary).
    a = (scale(F(1, 2), I), (0, F(-1, 2), F(1, 2), 0))
    e, f, g, h = effects[0, 0, 0]
    b = ((e, 0, 0, h), (0, -f, g, 0))

    def product_entry(i):
        x, y = a[0][i], a[1][i]
        u, v = b[0][i], b[1][i]
        return x*u - y*v, x*v + y*u

    # Direct sum over bra and ket indices of (|00>+|11>)/sqrt(2).
    direct = tuple(F(sum(v), 2) for v in zip(*(product_entry(i) for i in range(4))))

    def half_trace(pair):
        x, y = pair
        return (F(tr(sub(times(x, b[0]), times(y, b[1]))), 2),
                F(tr(add(times(x, b[1]), times(y, b[0]))), 2))

    bell = half_trace(tuple(transpose(t) for t in a))
    assert bell == direct == (F(269, 6760), 0)
    assert half_trace(a) == (F(1421, 6760), 0)
    print("Bell transpose: 269/6760, untransposed control 1421/6760")
    print("right instrument: exact selected effects, square-root cost 2/13")


def tuple_measurement():
    # T=3, r=12, r1=2. There are 2048 identical fine outcomes per (u,v).
    copies = 2048
    theta = F(1, 4)
    cells = list(product(range(4), range(2)))
    base = {}
    for u, v in cells:
        p = [F(1, 2), F(1, 2), F(7, 8), F(1, 8)][u]
        p = p if v == 0 else 1-p
        off = X if u < 2 else Z
        a = add(scale(F(3, 8)*p, P[u]), scale(F(1, 16), sub(I, P[u])),
                scale(F((-1)**v, 64), off))
        assert le(ZERO, a) and le(a, scale(F(copies, 4096), I))
        base[u, v] = a
    assert add(*base.values()) == I
    # Diagonal pieces of successive operator decompositions.
    first, rest = {}, {}
    for u, d in enumerate(P):
        spectral_check(add(base[u, 0], base[u, 1]), d, theta)
        for v in range(2):
            first[u, v] = congruence(base[u, v], sub(I, d))
            rest[u, v] = congruence(base[u, v], d)
        assert le(add(first[u, 0], first[u, 1]), scale(theta, I))
    second, third = {}, {}
    for v, d in enumerate(P[2:]):
        spectral_check(add(*(rest[u, v] for u in range(4))), d, theta)
        for u in range(4):
            second[u, v] = congruence(rest[u, v], sub(I, d))
            third[u, v] = congruence(rest[u, v], d)
        assert le(add(*(second[u, v] for u in range(4))), scale(theta, I))
    last = scale(F(1, copies), add(*third.values()))
    assert le(last, scale(F(1, 256), I))
    spectral_check(last, ZERO, theta)
    assert last != ZERO
    # Check the exact ordered amplitude identity, interference and the positive order bound.
    n_interfere = 0
    branches = [base, first, second, third]
    for cell in cells:
        u, v = cell
        a, b = P[u], P[2+v]
        terms = sub(I, a), times(a, sub(I, b)), times(a, b)
        assert add(*terms) == I
        for term, branch in zip(terms, branches[1:]):
            assert congruence(base[cell], term) == branch[cell]
        split = add(*(branch[cell] for branch in branches[1:]))
        n_interfere += int(split != base[cell])
        assert le(base[cell], scale(3, split))
    assert times(P[0], P[2]) != times(P[2], P[0])
    assert n_interfere == 8
    assert add(*(add(*branch.values()) for branch in branches[1:])) == I
    # Split each cell between two C values. Weight 2 on C=0 and 0 on C=1.
    weights = [2, 0, F(513, 512), F(513, 512)]
    assert all(0 <= w <= 2 for w in weights)
    mass = add(*(scale(F(weights[u], 2), branch[u, v])
                 for branch in branches for u, v in cells))
    assert mass == (F(33, 32)**2, 0, 0, F(31, 32)**2)
    common = (F(32, 33), 0, 0, F(32, 31))
    normal = []
    for cell in cells:
        row = [congruence(scale(F(weights[cell[0]], 2), b[cell]), common)
               for b in branches]
        assert le(row[0], scale(3, add(*row[1:])))
        normal.extend(row)
    assert add(*normal) == I
    print("tuple POVM: 16384 outcomes, %d/8 aggregate cells with interference,"
          " zero last projection, common normalization" % n_interfere)


def inverse_sqrt_bounds(a):
    """Certify R <= A^(-1/2) <= R + delta I for a positive 2 by 2 matrix."""
    grid = 1 << 32

    def root_floor(x):
        return F(isqrt(x.numerator * grid**2 // x.denominator), grid)

    # For t = sqrt(det A), A^(-1/2) = sqrt(tr A + 2t) (A + tI)^(-1).
    # Round the scalar down and the shift up, then verify both bounds
    # by squaring in the common eigenbasis. All tests use exact fractions.
    t = root_floor(determinant(a))
    r = scale(root_floor(tr(a) + 2*t), inverse(add(a, scale(t + F(1, grid), I))))
    delta = F(1, 1 << 20)
    assert le(ZERO, r) and times(a, r) == times(r, a)
    assert le(congruence(a, r), I)
    assert le(I, congruence(a, add(r, scale(delta, I))))
    return r, delta


def hash_control():
    # Four tuple labels and all 8 by 2 binary linear hashes.
    # The bucket at j is j XOR ker(f), so group the maps by kernel.
    kernels = Counter()
    for a, b in product(range(256), repeat=2):
        kernels[tuple(i for i, x in enumerate((0, a, b, a ^ b)) if x == 0)] += 1
    assert kernels == {(0,): 64770, (0, 1): 255, (0, 2): 255,
                       (0, 3): 255, (0, 1, 2, 3): 1}
    tau = F(1, 16)
    for j in range(4):
        moment = ZERO
        labeled_upper = ZERO
        collision = ZERO
        for kernel, count in kernels.items():
            s = add(*(P[j ^ i] for i in kernel))
            prob = F(count, 65536)
            collision = add(collision, scale(prob, sub(s, P[j])))
            a = add(s, scale(tau, I))
            m = times(s, inverse(a))
            assert le(scale(1/(1+tau), P[j]), m) and le(m, I)
            diff = sub(m, P[j])
            moment = add(moment, scale(prob, times(diff, diff)))
            # For B = A^(-1/2), the labeled error Gram matrix is
            # M + P_j - P_j B - B P_j. Each cross term costs at most delta.
            r, delta = inverse_sqrt_bounds(a)
            cross = times(P[j], r)
            upper = sub(add(m, P[j], scale(2*delta, I)), add(cross, transpose(cross)))
            labeled_upper = add(labeled_upper, scale(prob, upper))
        assert collision == scale(F(1, 256), sub(scale(2, I), P[j]))
        assert le(moment, scale(F(1, 64), I))
        assert le(labeled_upper, scale(F(1, 64), I))
    print("hash: 65536 maps, four labels, labeled and unlabeled mean squares <= I/64")


SAME, BOT, END = "S", "!", "."
ALPHABET = (SAME, "a", "b", BOT)


def stop(word, first):
    for j, label in enumerate(word):
        if label == BOT or (first and label != SAME):
            fill = BOT if label == BOT else END
            return word[:j+1] + (fill,) * (len(word)-1-j)
    return word


def stopped_atoms(word, first):
    # Expand the prefix formulas into a signed sum of record point masses.
    out = Counter()
    h = len(word)
    if first:
        reach = 1
        for j, label in enumerate(word):
            accepted = reach * int(label != BOT)
            copy = reach * int(label == SAME)
            out[(SAME,)*j + (BOT,)*(h-j)] += reach - accepted
            if accepted and not copy:
                out[(SAME,)*j + (label,) + (END,)*(h-j-1)] += 1
            reach = copy
        out[(SAME,)*h] += reach
    else:
        for j in range(h):
            prefix = word[:j] + (BOT,)*(h-j)
            out[prefix] += int(BOT not in word[:j])
            out[prefix] -= int(BOT not in word[:j+1])
        out[word] += int(BOT not in word)
    return {key: value for key, value in out.items() if value}


def prefix_tests():
    count = 0
    for h in range(1, 7):
        for word in product(ALPHABET, repeat=h):
            for first in (False, True):
                assert stopped_atoms(word, first) == {stop(word, first): 1}
                count += 1
    assert stop(("a", "b", BOT), False) == ("a", "b", BOT)
    assert stop(("a", "b", BOT), True) == ("a", END, END)
    assert stop((SAME, "b", BOT), True) == (SAME, "b", END)
    print("prefix identities: %d full point-mass comparisons" % count)


def basis(a, b, c):
    assert a*a + b*b == c*c
    rank_one = scale(F(1, c*c), (a*a, a*b, a*b, b*b))
    assert times(rank_one, rank_one) == rank_one
    return rank_one, sub(I, rank_one)


BASES = (basis(1, 0, 1), basis(3, 4, 5), basis(5, 12, 13),
         basis(8, 15, 17), basis(7, 24, 25))


def instrument(side, history):
    # Depend on the private local history, even for a fixed live signal.
    h = len(history)
    return BASES[(side + 2*h + sum(history) + 2*sum(history[::2])) % len(BASES)]


def decode(left, right):
    # This is a record alphabet test. Literal "a" may match the plaintext.
    return {(0, 0): SAME, (1, 0): "a", (0, 1): "b", (1, 1): BOT}[left, right]


def branch(side, history, instrument):
    a = I
    for j, bit in enumerate(history):
        a = times(instrument(side, history[:j])[bit], a)
    return a


def full_rank(side, history):
    triples = ((1, 0, 1), (3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25))
    idx = (side + 2*len(history) + sum(history) + 2*sum(history[::2])) % 5
    u, v, w = triples[idx]
    rot = scale(F(1, 5*w), (u, -v, v, u))
    pair = times((3, 0, 0, 4), rot), times((4, 0, 0, 3), rot)
    assert add(*(congruence(I, k) for k in pair)) == I
    return pair


def determinant(a):
    return a[0]*a[3] - a[1]*a[2]


def quantum_histories(instrument, entangled):

    h = 4
    eager = Counter()
    for left, right in product(product(range(2), repeat=h), repeat=2):
        a, b = branch(0, left, instrument), branch(1, right, instrument)
        p = density(times(a, transpose(b)))
        eager[tuple(map(decode, left, right))] += p
    assert sum(eager.values()) == 1
    if entangled:
        assert sum(p > 0 for p in eager.values()) == 256
        assert eager[(SAME,)*h] == F(285416725475950598304, 98396885395050048828125)
    else:
        assert sum(p for w, p in eager.items() if w[0] == SAME) == F(9, 50)
        assert sum(p for w, p in eager.items() if w[:2] == (SAME, SAME)) != (
            F(9, 50) * density(times(instrument(0, (0,))[0],
                                     transpose(instrument(1, (0,))[0]))))
    sizes = []
    for first in (False, True):
        direct = Counter()

        def walk(left, right, state, labels):
            if len(labels) == h:
                direct[labels] += density(state)
                return
            subtotal = 0
            for u, a in enumerate(instrument(0, left)):
                for v, b in enumerate(instrument(1, right)):
                    y = times(times(a, state), transpose(b))
                    expected = F(12, 25)**(2*(len(labels)+1)) if entangled else 0
                    assert determinant(y) == expected
                    subtotal += density(y)
                    label = decode(u, v)
                    prefix = labels + (label,)
                    if label == BOT or (first and label != SAME):
                        suffix = BOT if label == BOT else END
                        direct[prefix + (suffix,)*(h-len(prefix))] += density(y)
                    else:
                        walk(left+(u,), right+(v,), y, prefix)
            assert subtotal == density(state)

        walk((), (), I, ())
        from_histories = Counter()
        for word, p in eager.items():
            from_histories[stop(word, first)] += p
        assert sum(direct.values()) == 1
        assert {k: v for k, v in direct.items() if v} == {
            k: v for k, v in from_histories.items() if v}
        if not entangled:
            assert direct[("a",) + (END,)*3] == (F(8, 25) if first else 0)
        sizes.append(sum(p > 0 for p in direct.values()))
    assert sizes == ([121, 13] if entangled else [49, 13])
    print("Bell histories (%s): 256 pairs, positive stopped records %s"
          % ("full rank" if entangled else "rank one", sizes))


def check_parameter_source():
    """Check the printed hypotheses independently of the numerical margins."""
    path = Path(__file__).with_name("main.tex")
    lines = path.read_text(encoding="utf-8").splitlines()
    source = " ".join(" ".join(line.partition("%")[0] for line in lines).split())
    # Line numbers identify the audited displays. Allow reflow, but require
    # each formula in the manuscript itself, outside comments.
    formulas = (
        (576, r"\(n_X=Tn\), \(\ell=\lceil(1-2\xi)n\rceil\)"),
        (579, r"\gamma&=2^{-14-\lceil\log T\rceil},& \alpha&=\xi/100,& d_0&=\alpha/8,\\"),
        (580, r"\kappa&=d_0\gamma^{16},& \eta_0&=\kappa^4,& L&=\lceil 2/\kappa\rceil ."),
        (584, r"\(N=100(L+3)\) and let \(P\) be the least power of two satisfying \(P^N\ge n\)."),
        (587, r"m=P^{100},\quad b=P^4,\quad r=m/128,\quad d=P^{52},"),
        (588, r"n_0=\lceil n/m^L\rceil m^L ."),
        (590, r"\(r_1=\lfloor r/(2T)\rfloor\)"),
        (591, r"\((P/2)^N<n\le P^N\)"),
        (592, r"\(m^L/n<2^NP^{-300}\), and \(n_0/m^L>2^{-N}P^{300}\)"),
        (692, r"\(q\ge 8(s_*+1)\gamma^{-40}\)"),
        (694, r"\(q'\ge 8(1+\log q)\gamma^{-40}\)"),
        (696, r"\(q(q')^2\) entries"),
        (914, r"k=\ell+7m+Db,\quad \ell_C=\ell+2m+Db,"),
        (1074, r"\(Q=(T-1)k+\lfloor\xi n\rfloor\)"),
        (1078, r"\le\ein=2^{-P^3}."),
        (1107, r"Fixed \(T\) & \(Tn,d\) & \(Tn,n,N\)"),
        (1108, r"Growing \(T\) & \(Tn,d\) & \(Tn,n,130\)"),
        (1113, r"\(p=P^4,\ t=p^4,\ s=p^9,\ \rowlen=(T+3)s\)"),
        (1121, r"\(g<2t,\ (2t)^{g+1}\ge j_*\)"),
        (1131, r"\(4t^2\,2^g(1+\lceil\log j_*\rceil)\le s\)"),
        (1140, r"at least \(j+t\) against \(B\)"),
        (1142, r"\(j_*\sqrt{2(A_*+1)2^{-t}}\)"),
        (1143, r"\(2^{-t/3}\), equivalently \(3\log(2(A_*+1)j_*^2)\le t\)"),
        (1287, r"\(p\le s,\ t\le s,\ \rowlen=(T+3)s\)"),
        (1288, r"\(\max(n_X,d,\rowlen)\le A_*\), \(\max(k,\rowlen)\le j_*\)"),
        (1295, r"least power of two \(q>4Tp\)"),
        (1297, r"\(1\le i\le D_g=q^2\)"),
        (1325, r"\(q_0=2T+4p(T+1)\)"),
        (1326, r"\(C_*=2q_0+p+8(D_g+2)(T+1)\rowlen\)"),
        (1330, r"assume \(q_0+p+1\le t/12\)"),
        (1332, r"\min(n_X,d)\ge C_*+\rowlen+t,\qquad n_X\ge C_*+Q+k+t ."),
        (1338, r"T(n_X+d)2^{-p}+2^{-p}+7\cdot40^{D_g}2^{-t/8}."),
        (1436, r"\(D_g=O_T(p^2)\), so \(C_*=O_T(p+p^2s)=o(d)=o(m)\)"),
        (1438, r"\(q_0+p+1\le t/12\) eventually. The final surplus"),
        (1440, r"n_X-Q-k=T(n-k)-\lfloor\xi n\rfloor\ge (2T-1)\xi n-o(n)."),
        (1444, r"T(n_X+d)2^{-p}+2^{-p}+7\cdot40^{D_g}2^{-t/8}\le 2^{-P^3},"),
        (1446, r"\(D_g=O_T(P^8)\), \(t=P^{16}\)"),
        (1872, r"b_0=(T-1)k+\alpha n ."),
        (1887, r"2^{Db-\alpha n}I/q_0\le 2^{-d_0n_0}I/q_0 ."),
        (1901, r"After at most \(P\) steps"),
        (1904, r"\etail=2^{-P}+(1-\eta_0^{L+1})^P=2^{-\Omega(P)}"),
        (1907, r"at most \((D+1)^P\) such"),
        (1920, r"\(h_0=(T-1)k+\lceil4\alpha n\rceil\)"),
        (1996, r"2Tm+h_0+P(m+b)\le Q"),
        (2153, r"This increases \(q_0\) by one bit"),
        (2192, r"\(T^{10}\le n\) choose the least power of two \(P\) with \(P^{130}\ge n\)"),
        (2196, r"n_X&=Tn,& p&=P,& t&=P^{29},&s&=P^{59},\\"),
        (2197, r"\rowlen&=(T+3)s,&d&=P^{114},&m&=P^{128},\\"),
        (2198, r"\ell&=\lfloor Tn/(T+1)\rfloor-6m,& k&=\ell+5m,&\ell_C&=\ell+2m ."),
        (2202, r"\(\Phi=\Lin,\ g=130\)"),
        (2204, r"\(n>(P/2)^{130}\)"),
        (2207, r"\(T\le P^{13}\), \(n_X\le P^{143}\), \((2t)^{131}\ge n_X\)"),
        (2208, r"\(O(2^{130}(1+\log n)t^2)=o(s)\)"),
        (2209, r"\(3\log(2(n_X+1)n^2)\le t\) eventually. Since \(q/2\le4Tp<q\)"),
        (2210, r"\(D_g\le64P^{28}\), \(q_0=O(P^{14})\) and \(q_0+p+1\le t/12\)"),
        (2211, r"\(C_*=O(P^{28+26+59})=O(P^{113})=o(d)\)"),
        (2212, r"\(\rowlen-(T+1)s=2s\ge s+t\), and with \(Q=Tk\)"),
        (2214, r"n_X-(T+1)k=(T+1)m+(Tn\bmod(T+1))."),
        (2220, r"T(n_X+d)2^{-P}+2^{-P}+7\cdot40^{D_g}2^{-P^{29}/8} \le 2^{-P/2}"),
        (2223, r"\(T(n_X+d)\le2P^{156}\) and \(\log(40^{D_g})=O(P^{28})\)"),
    )
    for line, formula in formulas:
        check(source.count(formula) == 1,
              f"{path} (R{line}): expected exactly one occurrence of {formula}")
    print("manuscript: %d parameter formulas matched" % len(formulas))


def transmission_cost(T, p, s, Dg, extra_flag=0):
    # R1113, R1325-1326. Use the same expression for both horizons.
    row = (T+3)*s
    q0 = 2*T + 4*p*(T+1) + extra_flag
    C_star = 2*q0 + p + 8*(Dg+2)*(T+1)*row
    return row, q0, C_star


class _Powers:
    """Nonnegative sums of c*P**i, with exact coefficients and signed degrees."""
    def __init__(self, *terms):
        self.terms = terms

    @staticmethod
    def terms_of(x):
        return x.terms if isinstance(x, _Powers) else ((x, 0),)

    def __add__(self, other):
        return _Powers(*self.terms, *self.terms_of(other))

    def __mul__(self, other):
        return _Powers(*((a*b, i+j) for a, i in self.terms
                         for b, j in self.terms_of(other)))

    __radd__ = __add__
    __rmul__ = __mul__

    def __pow__(self, exponent):
        # Only pure powers are raised to potentially enormous exponents.
        (a, i), = self.terms
        assert a == 1
        return _Powers((1, i*exponent))


def fixed_bounds(T, xi):
    """Check a sufficient range of R574-595 without allocating P or n."""
    gamma_bits = 14 + lg(T)
    gamma, alpha = F(1, 1 << gamma_bits), xi/100
    d0 = alpha/8
    kappa = d0 * gamma**16
    eta0, L = kappa**4, ceil(2/kappa)
    N = 100*(L+3)
    # P = 2**z for any z >= z_min. In particular 2**N <= P,
    # ceil(log n) <= N*z <= z**2 <= P and eta0**(L+1) >= P**(-1/4).
    z_min = max(4096, 2*N, 4*(L+1)*lg(ceil(1/eta0)))
    P = _Powers((1, 1))

    def below(lhs, rhs):
        # Divide by P**j. Each lower degree contributes at most c/2**z_min.
        # Compare bit lengths instead of constructing that denominator.
        (cap, j), = _Powers.terms_of(rhs)
        terms = _Powers.terms_of(lhs)
        assert all(c >= 0 and i <= j for c, i in terms)
        slack = cap - sum(c for c, i in terms if i == j)
        rest = sum(c for c, i in terms if i < j)
        return slack > 0 and (not rest or lg(ceil(F(rest, slack))) < z_min)

    # The least-power bracket (P/2)**N < n <= P**N gives 1/n < P**(1-N).
    # Hence n0 < n + m**L <= 2n, and even a leaf has length > P**299.
    inv_n = P**(1-N)
    m, b, d, steps = P**100, P**4, P**52, P
    r = F(1, 128)*m
    n0_per_n = 1 + m**L * inv_n
    assert below(n0_per_n, 2) and N-1-100*L == 299
    assert d0 + L*kappa >= 2 and below(3*P, kappa*P**299)
    assert below(3*P, (gamma/4)*m) and 8*gamma**8 + 12*gamma**4 <= gamma/4

    # R691-715. For child length u, q <= 32*u*gamma**-40 and
    # q' <= 16*(1+log q)*gamma**-40, with 1+log q <= 2P.
    # Sum q*(q')**2 using sum(u) = L*n0/m. All ratios are upper bounds.
    assert below(6 + 40*gamma_bits, P)
    q_per_bit = 32 * gamma**-40
    q_prime = 16 * (2*P) * gamma**-40
    rows_per_n = L * n0_per_n * m**-1 * q_per_bit * q_prime * q_prime
    masks_per_n = rows_per_n * b
    assert below(rows_per_n, 1)
    assert below(masks_per_n + d0*n0_per_n, alpha)        # R1887
    ell_per_n = 1 - 2*xi + inv_n
    k_per_n = ell_per_n + 7*m*inv_n + masks_per_n
    Q_per_n = (T-1)*k_per_n + xi
    assert below(ell_per_n + (d+2*m)*inv_n + masks_per_n, 1)
    assert below(k_per_n, 1) and below(d*inv_n, 1)
    # Cancel (T-1)k from h0 and Q. Pay one bit each for ceil and floor.
    assert below(4*alpha + (2*T*m + steps*(m+b) + 2)*inv_n, xi)
    assert below(inv_n, alpha)                            # 1+b0-h0+alpha*n < -alpha*n
    # r1 = floor(r/(2T)) loses less than one bit. Bound both tag terms.
    assert below(2*gamma*m + 4*b + 1, F(1, 2*T)*r)
    assert below(gamma*m + F(3, 2)*b + P, F(1, 4)*m)

    # R1107-1144. g_design=N, A_*=Tn, j_*=n. Use log n <= P
    # and 2*(Tn+1)*n**2 <= 4*T*n**3 for the seeded-error test.
    p = P**4
    t, s = p**4, p**9
    assert below(p, s) and below(t, s) and below(N, 2*t)
    assert below(T*P**N, t**(N+1))
    assert below(4*t*t*P*(1+P), s)
    assert below(3*(2 + lg(T) + 3*P), t)

    # p is a power of two, so the strict next power above 4Tp factors.
    factor = power(4*T+1)
    assert factor//2 <= 4*T < factor
    q = factor*p
    Dg = q*q
    for flag in range(1 + int(T == 1)):  # also check R2152-2154
        row, q0, C_star = transmission_cost(T, p, s, Dg, flag)
        assert below(row*inv_n, 1) and below(12*(q0+p+1), t)
        # R1332. d < Tn, and the second inequality is divided by n.
        assert below(C_star + row + t, d)
        assert below((C_star + t)*inv_n + Q_per_n + k_per_n, T)
        # R1683, R1790 and R2011. C_star also covers the seed protocol.
        assert below(C_star + s + r + 2*T*d + 2, F(1, 32)*m)
        assert below(F(3, 2)*r + 2*T*d + 3 + 2*T + s, F(1, 32)*m)
    assert below(4 + P, F(1, 6)*m)
    assert below(steps*(1+P) + 2, F(1, 2)*P**3)          # D <= n
    # R1444. Give half of 2**(-P**3) to each term, using d <= n.
    assert below(lg(T*T+T+1) + P + 1 + P**3, p)
    assert below(8*(lg(7) + lg(40)*Dg + 1 + P**3), t)


def parameters():
    tested = 0
    for T, xi in product(range(1, 65), (F(1, 32), F(1, 16), F(1, 8))):
        fixed_bounds(T, xi)
        tested += 1
    assert tested == 192
    print("fixed horizons: %d coupled symbolic bounds (C_* coefficient 8)" % tested)


def synthetic_parameters():
    # Original synthetic fixtures with independent lengths and four steps.
    tested = 0
    for t in range(1, 65):
        n = 1 << 30
        m, b, steps, masks = 1 << 20, 16, 4, 1 << 15
        r, r1 = m // 128, m // (256*t)
        gamma = F(1, 1 << (14+(t-1).bit_length()))
        assert t*r1 <= r//2 and gamma*m < F(r1-2*b, 2)
        for loss in (F(1, 32), F(1, 16), F(1, 8)):
            # Increase the length to account for the tuple of shifts.
            size = n*t
            alpha = loss / 100
            ell = size - int(2*loss*size)
            k = ell + 7*m + masks
            q = (t-1)*k + int(loss*size)
            h0 = (t-1)*k + ceil(4*alpha*size)
            assert 2*t*m + h0 + steps*(m+b) <= q
            assert t*size-q > k
            assert 1 + (t-1)*k + 2*alpha*size-h0 < -1000
            assert masks-alpha*size <= -alpha*(2*size)/8
            tested += 1
    assert tested == 192
    print("synthetic fixed-scale ledgers: %d" % tested)


def conservative_growing_check(T, p, q0, Dg, row, C_star, short_budget, final_budget):
    """Separate stress test using the original, larger coefficient."""
    loss32 = 2*q0 + p + 32*(Dg+2)*(T+1)*row
    assert loss32 - C_star == 24*(Dg+2)*(T+1)*row > 0
    assert loss32 < short_budget and loss32 < final_budget


def growing_parameters():
    # Check the growing-horizon powers with integer arithmetic.
    count = conservative = 0
    for power in (160, 165, 180, 192, 256, 271):
        p = 1 << power
        t, s, d, m = (p**i for i in (29, 59, 114, 128))
        for root, offset in ((p//2, 1), (3*p//4, 0), (p, -1), (p, 0)):
            n = root**130 + offset
            assert (p//2)**130 < n <= p**130
            top = root**13 - int(offset < 0)
            assert top**10 <= n < (top+1)**10
            for horizon in (1, 2, 3, 7, 17, 259, p**4, top//2, top-1, top):
                nx = horizon * n
                ell = nx // (horizon + 1) - 6*m
                k = ell + 5*m
                assert 0 < ell and d + ell + 2*m < n
                assert horizon <= p**13 and nx <= p**143
                assert 130 < 2*t and (2*t)**131 >= nx
                assert 4*t*t*(1 << 130)*(1+lg(n)) <= s
                # R1143, R2209. Compare ceil(log2(argument**3)) with integer t.
                assert lg((2*(nx+1)*n**2)**3) <= t
                q = 1 << (4*horizon*p).bit_length()
                assert q > 0 and (q & (q-1)) == 0
                assert q//2 <= 4*horizon*p < q
                Dg = q*q
                assert Dg <= 64*p**28
                row, q0, C_star = transmission_cost(horizon, p, s, Dg)
                assert max(d, row) <= nx and max(k, row) <= n
                assert 12*(q0+p+1) <= t and row - (horizon+1)*s == 2*s >= s+t
                Q = horizon*k
                assert nx-Q-k == (horizon+1)*m + nx % (horizon+1)
                assert min(nx, d) >= C_star + row + t
                assert nx >= C_star + Q + k + t
                assert 2*horizon*d < m//100
                # R2220. Each summand is below half the target 2**(-p/2).
                assert horizon*(nx+d) <= 2*p**156
                assert (horizon*(nx+d)).bit_length() + 3 < p//2
                assert t//8 > 6*Dg + 8 + p
                assert F(ell,n) > F(horizon,horizon+1)-F(1,2**100)
                count += 1
                conservative_growing_check(horizon, p, q0, Dg, row, C_star,
                                           d-row-t, nx-(horizon+1)*k-t)
                conservative += 1
    assert count == 240
    assert conservative == 240
    print("growing horizons: %d integer schedules (C_* coefficient 8)" % count)
    print("conservative growing checks: %d (coefficient 32)" % conservative)


def grid_counts():
    fixtures = ((2, 3, 1, 3), (3, 2, 2, 1), (2, 3, 3, 2), (3, 3, 2, 2))
    for nl, nr, u, v in fixtures:
        cells = Counter()
        for f, g in product(product(range(u), repeat=nl), product(range(v), repeat=nr)):
            for i, j in product(range(nl), range(nr)):
                others = sum((i, j) != (x, y) and f[i] == f[x] and g[j] == g[y]
                             for x, y in product(range(nl), range(nr)))
                cells[i, j] += others
        prediction = F(nl-1, u) + F(nr-1, v) + F((nl-1)*(nr-1), u*v)
        assert all(F(cells[key], u**nl * v**nr) == prediction
                   for key in product(range(nl), range(nr)))
    print("converse: four product grids including singleton bin alphabets")


def check(condition, reason):
    if not condition:
        raise AssertionError(reason)


def params(lam):
    r = (lam - 1).bit_length()
    v = 1 << r
    B = v * v
    w = 8 * r
    q = 1 << w
    h = lam * w
    c = (lam + 1) * w
    M = c + 4 * lam
    a = 3 * h
    d = 2 * a + 4 * lam
    D = d + a - 1
    H = 4 * h**2 + 2 * h * D * c + D + h * D * M
    return r, v, B, w, q, h, c, M, a, d, D, H


def check_lengths():
    # Reference lengths from the field counts on both sides of width changes.
    fixtures = {
        16: (512, 544, 608, 1536, 3136, 4671, 4057125439),
        17: (680, 720, 788, 2040, 4148, 6187, 9375408267),
        32: (1280, 1320, 1448, 3840, 7808, 11647, 60951123327),
        33: (1584, 1632, 1764, 4752, 9636, 14387, 114593182835),
        1025: (90200, 90288, 94388, 270600, 545300, 815899, 20235757852743099),
    }
    lengths = set(range(16, 513))
    for j in range(4, 21):
        lengths.update(i for i in (2**j - 1, 2**j, 2**j + 1) if i >= 16)
    for lam in sorted(lengths):
        r, v, B, w, q, h, c, M, a, d, D, H = params(lam)
        check(v // 2 < lam <= v and q == v**8, "polynomial modulus")
        check(4 * lam <= 2 * h and M <= 2 * h, "sample projection")
        check(4 * M * B < q and 2 * h * B <= 16 * v**4, "noise budget")
        check(4 * (4 * h * B + 1) < q, "uniform column probability")
        # Certify 2 h rho < 1/4, without materializing very large powers.
        check((8 * h).bit_length() <= B // 2 - 1, "two-sided tail")
        p_M = M * (2 * r + 2) + 2 * lam
        # A rational upper bound for log2(2B+1) is 2r + 3/2.
        check((2*B+1)**2 < 2**(4*r+3), "product alphabet bound")
        check(2*p_M - M*(4*r+3) > 4*lam, "setup grid margin")
        check(4*h - 4*lam*(4*r+3) > 16*(r-1)*lam, "pad grid margin")
        check(B // 2 - 1 >= 4 * lam, "truncation below rounding bound")
        check((2 * h * (2 * B + 2)).bit_length() <= 2 * lam,
              "product sampling error bound")
        # Each of the two statistical costs is below 2^(-lambda/2) on
        # this grid, using T = h*D as a concrete horizon for the second.
        squared_bits = ((h * D)**2).bit_length()
        check(squared_bits <= M - c - lam, "array error after all entries")
        check(squared_bits <= d - 2*a - lam, "prefix error after h*D steps")
        # Count source bits by actual row widths and binary opening lengths.
        cols = (lam+1)*w
        hash_images = 2*h*lam*w
        signature = h*(2*h)
        array_and_local = h*(d+a-1)*(2*cols+M)
        serialized = hash_images + signature + array_and_local + (d+a-1)
        check(H == serialized, "serialized length")
        if lam in fixtures:
            check((h,c,M,a,d,D,H) == fixtures[lam], "parameter transition fixture")
        crs = 2 * h**2 + 4 * lam * h + 2 * h * M * c
        check(crs <= 2 * H, "public string length")
        # Count encoded fields before computing the limiting-family rate.
        k = lam * H
        check(F(k, 2*(k+serialized)) == F(1, 2) - F(1, 2*(lam+1)),
              "rate on serialized shares")
        for xi in (F(1, 3), F(1, 10), F(3, 128), F(1, 1000)):
            threshold = (1 - 2 * xi) * H / (2 * xi)
            kmin = -(-threshold.numerator // threshold.denominator)
            check(F(kmin, 2 * (kmin + H)) >= F(1, 2) - xi, "fixed slack")
            check(F(kmin - 1, 2 * (kmin - 1 + H)) < F(1, 2) - xi,
                  "smallest integer threshold")
    print("PASS parameters and exact rates for", len(lengths), "values of lambda")


def make_weights(lam):
    _, _, B, *_ = params(lam)
    L = 4 * B
    weights = []
    for z in range(B + 1):
        num = den = 1
        for j in range(L, 0, -1):
            den *= j * 2 * B
            num = den - z * z * num
        check(num >= 0, "Taylor upper polynomial")
        weights.append((num << (4 * lam)) // den)
    check(den == (2 * B)**L * factorial(L), "Taylor denominator")
    check(weights[0] == 1 << (4 * lam), "central mass")
    check(all(x >= y for x, y in zip(weights, weights[1:])), "weight order")
    check((B**(2 * (L + 1)) << (4 * lam)) <
          (2 * B)**(L + 1) * factorial(L + 1), "Taylor remainder")
    return tuple(reversed(weights[1:])) + tuple(weights)


def sample(weights, count, p, u):
    """Lexicographic inverse CDF, returning zero-based alphabet indices."""
    cumulative = tuple(accumulate(weights))
    total = cumulative[-1]
    check(total > 0 and 0 <= u < (1 << p), "sampler domain")
    suffix = total**count
    index = (u * suffix) >> p
    result = []
    for _ in range(count):
        suffix //= total
        digit = bisect_right(cumulative, index // suffix)
        before = cumulative[digit] - weights[digit]
        check(weights[digit] > 0, "selected a zero mass")
        index = (index - before * suffix) // weights[digit]
        check(0 <= index < suffix, "conditional index")
        result.append(digit)
    return tuple(result)


def check_grid():
    weights = (1, 0, 3, 2)
    words = tuple(product(range(len(weights)), repeat=3))
    true = {t: F(weights[t[0]] * weights[t[1]] * weights[t[2]], sum(weights)**3)
            for t in words}
    cumulative = tuple(accumulate(true.values()))
    for p in (3, 7, 12):
        counts = Counter()
        for u in range(1 << p):
            word = sample(weights, 3, p, u)
            check(word == words[bisect_right(cumulative, F(u, 1 << p))],
                  "product inverse CDF")
            counts[word] += 1
        tv = sum(abs(F(counts[t], 1 << p) - true[t]) for t in words) / 2
        targets = {3: F(125,216), 7: F(5,128), 12: F(121,110592)}
        check(tv == targets[p], "exact grid discrepancy")
        for word, prob in true.items():
            check(abs(counts[word] - prob*(1 << p)) < 1, "individual interval")
    print("PASS inverse CDF including zero weights and boundary points")


def dot(u, v):
    check(len(u) == len(v), "dot product dimensions")
    return sum(i * j for i, j in zip(u, v))


def bits(z, length):
    return tuple((z >> (length - 1 - j)) & 1 for j in range(length))


def pack(values, width):
    word = 0
    for x in values:
        check(0 <= x < (1 << width), "canonical residue")
        word = (word << width) | x
    return word


def uniform_matrix(rng, rows, columns, q):
    return tuple(tuple(rng.randrange(q) for _ in range(columns)) for _ in range(rows))


def binding(A, s, e, q):
    check(len(A) == len(e), "error vector length")
    return tuple(row + ((dot(row, s) + err) % q,) for row, err in zip(A, e))


def commit(P, u, coins, q):
    image = [dot(col, coins) % q for col in zip(*P)]
    image[-1] = (image[-1] + u * (q // 2)) % q
    return tuple(image)


def extract(commitment, s, q):
    value = (commitment[-1] - dot(commitment[:-1], s)) % q
    return int(abs(value - q // 2) < min(value, q - value))


def stretch(G, w, weights, seed):
    lam = len(G[0])
    h = lam * w
    q = 1 << w
    check(0 <= seed < 1 << (3 * h), "seed length")
    s = tuple((seed >> (2 * h + (lam - 1 - i) * w)) % q for i in range(lam))
    grid = sample(weights, 4 * lam, 2 * h, seed % (1 << (2 * h)))
    center = len(weights) // 2
    return pack(((dot(row, s) + x - center) % q for row, x in zip(G, grid)), w)


def pad(G, w, weights, seed, k):
    h = w * len(G[0])
    length = 0
    output = 0
    while length < k:
        value = stretch(G, w, weights, seed)
        seed, block = divmod(value, 1 << h)
        output = (output << h) | block
        length += h
    return output >> (length - k)


def check_real_arithmetic():
    rng = Random(658)
    lam = 16
    r, _, B, w, q, h, c, M, _, _, _, H = params(lam)
    weights = make_weights(lam)
    p = M * (2 * r + 2) + 2 * lam
    random_index = rng.getrandbits(p)
    sampled = tuple(x - B for x in sample(weights, M, p, random_index))
    check(-B <= min(sampled) < 0 < max(sampled) <= B, "signed bounded sample")
    # Direct product interval using integer prefix ranks, independent of
    # inverse-CDF digit selection, including the large 608-coordinate case.
    low, multiplicity, total = 0, 1, sum(weights)
    for z in sampled:
        low = low*total + multiplicity*sum(weights[:z+B])
        multiplicity *= weights[z+B]
    replay = random_index * total**M
    check(low << p <= replay < (low+multiplicity) << p, "sample interval")
    A = uniform_matrix(rng, M, lam, q)
    s = tuple(rng.randrange(q) for _ in range(lam))
    for e in (sampled, (B,) * M, (-B,) * M, (B, -B) * (M // 2)):
        P = binding(A, s, e, q)
        for coins in [(0,) * M, (1,) * M] + [bits(rng.getrandbits(M), M) for _ in range(12)]:
            noise = dot(e, coins)
            check(abs(noise) <= M * B, "noise addition")
            for u in (0, 1):
                entry = commit(P, u, coins, q)
                check(len(entry) * w == c, "commitment length")
                check((entry[-1] - dot(entry[:-1], s)) % q ==
                      (u * (q // 2) + noise) % q, "trapdoor identity")
                check(extract(entry, s, q) == u, "rounding to correct bit")
    G = uniform_matrix(rng, 4 * lam, lam, q)
    seed = rng.getrandbits(3 * h)
    k = 2 * h + 11
    mask = pad(G, w, weights, seed, k)
    out = stretch(G, w, weights, seed)
    check(mask >> (k - h) == out % (1 << h), "first pad block")
    check(mask % (1 << (k - h)) == pad(G, w, weights, out >> h, k - h),
          "pad iteration")
    check(pad(G, w, weights, seed, k - 3) == mask >> 3, "pad truncation")
    print("PASS lambda=16 sampler, pad and trapdoor with noise up to",
          M * B, "below q/4 =", q // 4)
    print("PASS lambda=16 overhead H =", H, "bits per share, k=lambda H rate =",
          F(lam, 2 * (lam + 1)))


def check_hiding():
    # One output residue. Exhaust both the statistical and the lifted laws.
    q, M = 4, 5
    coins = tuple(product((0, 1), repeat=M))
    total = len(coins)
    keys = 0
    tv_sum = collision_sum = 0
    for column in product(range(q), repeat=M):
        keys += 1
        images = [dot(column, l) % q for l in coins]
        count = Counter(images)
        collision_sum += F(sum(num**2 for num in count.values()), total**2)
        tv = sum(abs(F(count[v], total) - F(1, q)) for v in range(q)) / 2
        tv_sum += tv
        for u in (0, 1):
            # Enumerate the forward law and the new joint law on (entry, coins).
            forward, lifted = Counter(), Counter()
            for l in coins:
                value = (sum(i*j for i,j in zip(column, l)) + u*(q//2)) % q
                forward[value,l] += F(1, total)
            for t in range(q):
                fiber = [l for l in coins if (dot(column,l)+u*(q//2)) % q == t]
                if not fiber:
                    fiber = [(0,)*M]
                for l in fiber:
                    lifted[t,l] += F(1, q*len(fiber))
            check(sum(lifted.values()) == 1, "lifted normalization")
            for t in range(q):
                if count[(t-u*(q//2)) % q] == 0:
                    check(lifted[t, (0,)*M] == F(1,q), "empty fiber convention")
            joint = sum(abs(forward[z]-lifted[z]) for z in forward.keys() | lifted.keys())/2
            check(joint == tv, "opening lift including empty fibers")
    check((tv_sum / keys, collision_sum / keys) == (F(261,4096), F(35,128)),
          "mean distance and collision probability")
    check(collision_sum / keys == F(1, total) + (1 - F(1, total)) / q,
          "unit difference collision identity")
    check(4 * (tv_sum / keys)**2 <= F(q, total), "hiding bound")
    print("PASS", keys, "toy keys, lifted joint laws, mean TV 261/4096,"
          " mean collision probability 35/128")


def shifted_key(x, y, a, d):
    return tuple(sum(x[i] * y[i+j] for i in range(d)) % 2 for j in range(a))


def polynomial_product(x, v):
    result = 0
    while v:
        if v & 1:
            result ^= x
        x <<= 1
        v >>= 1
    return result


def check_shifts():
    cases = 0
    for a in range(1, 5):
        for d in range(1, 9):
            D = d + a - 1
            for v in range(1, 1 << a):
                images = {polynomial_product(x, v) for x in range(1 << d)}
                check(len(images) == 1 << d and max(images) < 1 << D,
                      "rank of a nonzero combination of shifts")
                cases += 1
    for x in product((0, 1), repeat=4):
        for y in product((0, 1), repeat=4):
            K = shifted_key(x, y, 2, 3)
            for v in product((0, 1), repeat=2):
                L = polynomial_product(pack(x[:3][::-1], 1), pack(v[::-1], 1))
                check(dot(K, v) % 2 == dot(y, bits(L, 4)[::-1]) % 2,
                      "binary character representation")
    print("PASS", cases, "full-rank shift maps and the phase identity")


class Header(NamedTuple):
    vk: tuple
    ciphertext: int
    left: tuple
    right: tuple
    signature: tuple


class Share(NamedTuple):
    header: Header
    vector: tuple
    coins: tuple


def check_toy_code():
    # Reduced dimensions for control flow. No security claim at these sizes.
    rng = Random(804)
    w = h = 6
    q = 1 << w
    M, d, a, k = 4, 4, 3 * h, 11
    D = d + a - 1
    U = uniform_matrix(rng, 2 * h, 1, q)
    G = uniform_matrix(rng, 4, 1, q)
    weights = (1, 3, 4, 3, 1)

    def compress(z):
        return dot(tuple(row[0] for row in U), bits(z, 2 * h)) % q

    def digest(data):
        padded = data + (0,) * (-len(data) % h)
        state = 0
        for offset in range(0, len(padded), h):
            state = compress((state << h) + pack(padded[offset:offset+h], 1))
        return bits(state, h)

    def make_signer():
        sk = tuple(rng.getrandbits(2 * h) for _ in range(2 * h))
        vk = tuple(compress(z) for z in sk)
        return sk, vk

    def tag(vk):
        return digest(bits(pack(vk, h), 2 * h * h))

    def digest_word(header):
        data = bits(header.ciphertext, k)
        for array in (header.left, header.right):
            data += tuple(b for entry in array for value in entry for b in bits(value, w))
        return digest(data)

    def mask(x, y):
        return pad(G, w, weights, pack(shifted_key(x, y, a, d), 1), k)

    def make_array(x, tau, coins):
        return tuple(commit(public[i, tau[i]], x[j], coins[i * D + j], q)
                     for i in range(h) for j in range(D))

    def encode(message, signer):
        sk, vk = signer
        tau = tag(vk)
        x, y = (bits(rng.getrandbits(D), D) for _ in range(2))
        lx, ly = (tuple(bits(rng.getrandbits(M), M) for _ in range(h * D))
                  for _ in range(2))
        header = Header(vk, message ^ mask(x, y), make_array(x, tau, lx),
                        make_array(y, tau, ly), ())
        sig = tuple(sk[2*i + b] for i, b in enumerate(digest_word(header)))
        header = header._replace(signature=sig)
        return Share(header, x, lx), Share(header, y, ly)

    def original_tag_decision(verified, stored):
        # Input contract: all public and opening checks have already passed.
        return "SAME" if verified[:-1] == stored[:-1] else "BOT"

    def step(pair, use_template):
        left, right = pair
        head = left.header
        if head != right.header or len(head.signature) != h:
            return "BOT"
        tau = tag(head.vk)
        if any(compress(head.signature[i]) != head.vk[2*i+b]
               for i, b in enumerate(digest_word(head))):
            return "BOT"
        if (make_array(left.vector, tau, left.coins) != head.left or
                make_array(right.vector, tau, right.coins) != head.right):
            return "BOT"
        if use_template and tau == tau0:
            return original_tag_decision(head, original[0].header)
        return head.ciphertext ^ mask(left.vector, right.vector)

    def run(pairs, use_template):
        output = []
        for pair in pairs:
            if output and output[-1] == "BOT":
                output.append("BOT")
            else:
                output.append(step(pair, use_template))
        return output

    def read_other_tag(header):
        tau = tag(header.vk)
        row = next(i for i in range(h) if tau[i] != tau0[i])
        secret = trap[row, tau[row]]
        return tuple(tuple(extract(entry, secret, q)
                           for entry in arr[row * D:(row + 1) * D])
                     for arr in (header.left, header.right))

    for hidden in (False, True):
        signer = make_signer()
        tau0 = tag(signer[1])
        public, trap = {}, {}
        for i, b in product(range(h), range(2)):
            if hidden and b == tau0[i]:
                public[i, b] = uniform_matrix(rng, M, 2, q)
            else:
                A = uniform_matrix(rng, M, 1, q)
                trap[i, b] = (rng.randrange(q),)
                errors = tuple(rng.randrange(-2, 3) for _ in range(M))
                public[i, b] = binding(A, trap[i, b], errors, q)
        for tau in product((0, 1), repeat=h):
            if tau == tau0:
                continue
            i = next(i for i in range(h) if tau[i] != tau0[i])
            key = i, tau[i]
            check(key in trap, "binding row at first differing position")
            for coins in product((0, 1), repeat=M):
                for bit in (0, 1):
                    entry = commit(public[key], bit, coins, q)
                    check(extract(entry, trap[key], q) == bit, "all changed tags")
        m = 991
        original = encode(m, signer)
        other = make_signer()
        check(tag(other[1]) != tau0, "distinct test tags")
        replacement = encode(0, other)
        read_x, read_y = read_other_tag(replacement[0].header)
        check((read_x, read_y) == (replacement[0].vector, replacement[1].vector),
              "extraction from common header under changed tag")
        check(replacement[0].header.ciphertext ^ mask(read_x, read_y) == 0,
              "extracted zero plaintext")
        l, r = original
        broken = l._replace(vector=(1 - l.vector[0],) + l.vector[1:])
        check(step((broken, r), False) == "BOT", "opening failure")
        check(step((l, replacement[1]), False) == "BOT", "header mismatch")
        bad_head = l.header._replace(signature=l.header.signature[:-1])
        check(step((l._replace(header=bad_head), r._replace(header=bad_head)), False)
              == "BOT", "signature length failure")
        path = (original, replacement, replacement, original, (broken, r),
                original, replacement)
        actual = run(path, False)
        template = run(path, True)
        check(actual == [m, 0, 0, m, "BOT", "BOT", "BOT"], "absorbing death")
        check(template == ["SAME", 0, 0, "SAME", "BOT", "BOT", "BOT"],
              "copies and literals")
        check([m if z == "SAME" else z for z in template] == actual,
              "template expansion")
        # Isolate each field at the classifier boundary. These artificial
        # inputs are tested only after abstracting the verification predicates.
        head = l.header
        for field in ("vk", "left", "right", "ciphertext"):
            change = head.ciphertext ^ 1 if field == "ciphertext" else ()
            altered = head._replace(**{field: change})
            check(original_tag_decision(altered, head) == "BOT", field)
        check(original_tag_decision(head._replace(signature=()), head) == "SAME",
              "only the unsigned pair determines the original-tag action")
        # Both copies change together. Format, digest and openings are intact.
        for index in range(h):
            values = list(l.header.signature)
            values[index] ^= 1
            bad = l.header._replace(signature=tuple(values))
            pair = l._replace(header=bad), r._replace(header=bad)
            check(step(pair, False) == step(pair, True) == "BOT", "signature value")
        # A second honest signing in an isolated decision fixture. This is
        # not part of the one-use experiment in the security theorem.
        new_pair = encode(17, signer)
        check(step(new_pair, False) == 17 and step(new_pair, True) == "BOT",
              "verified same-tag pair with a different signed word")
        wrong_r = r._replace(vector=r.vector[:-1]+(1-r.vector[-1],))
        check(step((l,wrong_r), True) == "BOT", "right opening before copy")
        literal = encode(m, make_signer())
        check(step(literal, True) == m, "literal may equal expanded message")
        dummy = 121
        original = encode(dummy, signer)
        check(step(original, False) == dummy, "dummy decoding")

        def interaction(expansion):
            # The next successful pair depends on the expanded answer.
            tokens, answers = [], []
            for _ in range(3):
                pair = original if not answers else (
                    literal if answers[-1] == m else replacement)
                z = step(pair, True)
                tokens.append(z)
                answers.append(expansion if z == "SAME" else z)
            return tokens, answers

        check(interaction(m) == (["SAME",m,m], [m,m,m]), "expanded feedback")
        check(interaction(dummy) == (["SAME",0,0], [dummy,0,0]), "changed feedback")
    print("PASS toy signed headers: 63 other tags per mode, signature values,"
          " unsigned pairs, feedback, literals, copies and death")


def matmul(a, b):
    i, j, k, l = a
    m, n, o, p = b
    return i*m+j*o, i*n+j*p, k*m+l*o, k*n+l*p


def projection(basis, label):
    # Integer numerators of projectors with common denominator 25.
    x, y = ((5, 0), (3, 4))[basis]
    if label:
        x, y = -y, x
    return x*x, x*y, x*y, y*y


def local_paths(value, side, u, T):
    result = {}
    level = {(): ((1, 0, 0, 1), True)}
    for t in range(1, T+1):
        children = {}
        sums = [0, 0, 0]
        for p, (op, valid) in level.items():
            basis = ((value >> (t + side - 1)) ^ t ^ side ^ u ^ sum(p)) & 1
            for bit in (0, 1):
                child = p + (bit,)
                ok = valid and (value + 3*bit + 2*side + t + u + sum(p)) % 7 != 0
                next_op = matmul(projection(basis, bit), op)
                a, b, c, d = next_op
                ef = (a*a+c*c, a*b+c*d, b*b+d*d)
                children[child] = (next_op, ok)
                result[child] = (ef, ok, next_op)
                sums = [x+y for x, y in zip(sums, ef)]
        check(sums == [25**(2*t), 0, 25**(2*t)], "instrument completeness")
        level = children
    return result


def ghz_branch(left, right):
    # Initial state (|000>+|111>)/sqrt(2). The third qubit is the reference.
    # The symmetric reduced 2 by 2 matrix has denominator 2*25^(4*t).
    return (left[0]*right[0], left[1]*right[1], left[2]*right[2])


def evolve_ghz(left_op, right_op):
    # Independent amplitude calculation for direct stopping, followed by
    # a partial trace over both local output qubits.
    a = b = c = 0
    for i in (0, 2):
        for j in (0, 2):
            amp0 = left_op[i] * right_op[j]
            amp1 = left_op[i+1] * right_op[j+1]
            a += amp0**2
            b += amp0 * amp1
            c += amp1**2
    return a, b, c


def trace_product(state, effect):
    return state[0]*effect[0] + 2*state[1]*effect[1] + state[2]*effect[2]


def check_prefixes():
    T, d = 3, 6
    N = 1 << d
    den = 2 * 25**(4*T+1)
    scale = [25**(4*(T-t)) for t in range(T+1)]
    prefix_sets = [tuple(product((0, 1), repeat=t)) for t in range(T+1)]
    children = tuple(product((0, 1), repeat=2))
    joint, independent = 0, 0
    exposed_coherence = False
    noncommuting = projection(0, 0), projection(1, 0)
    check(matmul(*noncommuting) != matmul(*reversed(noncommuting)),
          "noncommuting fixture")
    for u in (0, 1):
        tables = [[local_paths(x, side, u, T) for x in range(N)] for side in (0, 1)]
        effects = {}
        for level in prefix_sets:
            for p in level:
                # Two denotes an expanded copy. Three denotes the BOT suffix.
                z = tuple(2 if bit == u else ((i + sum(p[:i])) & 1)
                          for i, bit in enumerate(p)) + (3,) * (T-len(p))
                word = sum((b+1) * 5**j for j, b in enumerate(z))
                pr = projection((word // 3) % 2, (word // 7) % 2)
                effects[p] = (pr[0], pr[1], pr[3])
        delta = {p: tuple(a-b for a, b in zip(ef, effects[p[:-1]]))
                 for p, ef in effects.items() if p}
        base = (effects[()][0] + effects[()][2]) * scale[0]
        signed = [0] * T
        for x, left in enumerate(tables[0]):
            for y, right in enumerate(tables[1]):
                # Direct stopping law. Sum all failing pairs and all final paths.
                mass, value = 0, 0
                live = [()]
                for t in range(1, T+1):
                    next_live = []
                    for p in live:
                        for i, j in children:
                            pl, pr = p+(i,), p+(j,)
                            _, ok_A, op_A = left[pl]
                            _, ok_B, op_B = right[pr]
                            passed = i == j and ok_A and ok_B
                            if passed and t < T:
                                next_live.append(pl)
                                continue
                            state = evolve_ghz(op_A, op_B)
                            ef = effects[pl if passed else p]
                            mass += (state[0]+state[2]) * scale[t] * 25
                            value += trace_product(state, ef) * scale[t]
                            if state[1] * ef[1]:
                                exposed_coherence = True
                    live = next_live
                check(mass == den and 0 <= value <= den, "stopping probabilities")

                # Separate sum over all equal public prefixes, never over failures.
                parity = bin(x & y).count("1") % 2
                telescoped = base
                for t in range(1, T+1):
                    term = 0
                    for p in prefix_sets[t]:
                        A, ok_A, _ = left[p]
                        B, ok_B, _ = right[p]
                        if ok_A and ok_B:
                            term += trace_product(ghz_branch(A, B), delta[p]) * scale[t]
                    telescoped += term
                    signed[t-1] += term if parity == u else -term
                check(telescoped == value, "full record telescoping")
                independent += value
                if parity == u:
                    joint += value
        for numerator in signed:
            check(numerator**2 * 2**d <= (den * N**2)**2,
                  "one-character bound on each prefix term")
    check(exposed_coherence, "test sees a reference off-diagonal")
    gap = F(abs(2*joint-independent), 2*den*N*N)
    check(0 < gap and gap**2 * 2**d <= T**2, "nontrivial joint gap bound")
    check(gap == F(188521274563, 100000000000000), "reference gap fixture")
    print("PASS", 2*N*N, "three-round GHZ experiments, exact joint gap =", gap)


# Balanced statistical bounds and the plain-model construction.


def ceil_div(x, y):
    return -(-x // y)


def lg(x):
    assert x > 0
    return (x - 1).bit_length()


def power(x):
    return 1 << lg(x)


def signed_cells():
    # One nonuniform law per label. The central cell of the table is unused.
    grid = ((0, 1, 2), (0, -1, 2), (2, 0, 1))
    points = [(i, j) for i in range(3) for j in range(3) if grid[i][j] >= 0]
    labels = {z: grid[z[0]][z[1]] for z in points}
    weights = {z: 1 + (5*z[0] + 7*z[1]) % 9 for z in points}
    totals = [sum(weights[z] for z in points if labels[z] == i) for i in range(3)]
    signs = list(product((-1, 1), repeat=3))
    bins = list(product(range(2), repeat=3))
    checked = 0
    for i, j in combinations(range(3), 2):
        supp = [z for z in points if labels[z] in (i, j)]
        denom = totals[i] * totals[j]
        d = {z: weights[z] * (totals[j] if labels[z] == i else -totals[i])
             for z in supp}
        assert sum(d.values()) == 0 and sum(map(abs, d.values())) == 2*denom
        for lbin, rbin in product(bins, repeat=2):
            cells = defaultdict(list)
            for a, b in supp:
                cells[lbin[a], rbin[b]].append((a, b))
            for cell in cells.values():
                S = sum(d[z]**2 for z in cell)
                assert sum(abs(d[z]) for z in cell)**2 <= len(cell)*S
                m1 = m2 = m4 = 0
                for sl, sr in product(signs, repeat=2):
                    parts = defaultdict(int)
                    for a, b in cell:
                        parts[sl[a], sr[b]] += d[a, b]
                    val = abs(sum(s*t*u for (s, t), u in parts.items()))
                    assert val <= sum(abs(u) for u in parts.values())
                    m1 += val
                    m2 += val**2
                    m4 += val**4
                count = len(signs)**2
                assert m2 == count*S and m4 <= 9*count*S*S
                assert 9*m1*m1 >= count**2*S
                checked += 1
        for U, V in ((1, 2), (2, 1), (2, 2), (3, 2), (2, 3)):
            sums = Counter()
            for lb in product(range(U), repeat=3):
                for rb in product(range(V), repeat=3):
                    freq = Counter((lb[a], rb[b]) for a, b in supp)
                    for a, b in supp:
                        sums[a, b] += freq[lb[a], rb[b]]
            for a, b in supp:
                A = sum(x == a for x, _ in supp)
                B = sum(y == b for _, y in supp)
                expect = 1 + F(A-1, V) + F(B-1, U) + F(len(supp)-A-B+1, U*V)
                assert F(sums[a, b], (U*V)**3) == expect
    # The positive-part line estimate for arbitrary supports, including empty lines.
    vectors = 0
    for N in (2, 3, 4, 6):
        for K in range(2, 6):
            for vec in product(range(N+1), repeat=K):
                if sum(vec) > N:
                    continue
                val = sum(max(0, x+y-1) for x, y in combinations(vec, 2))
                assert val <= (K-1)*(N-1)
                vectors += 1
    print("signed cells", checked, "line-count vectors", vectors)


def best_m(n, T, K, eps):
    N = 1 << n
    raw = (1-2*eps)*(K-1)
    r = ceil_div(raw.numerator, raw.denominator)-2
    if r < 2:
        return None
    choices = []
    for a in range(1, T):
        U, V = r**a//2, r**(T-a)//2
        M = 1 + F(2, K)*(F(N-1, U)+F(N-1, V)+F((N-1)**2, U*V))
        M2 = 1 + F(2*((N-1)*(U+V-2) + N*N-1), K*U*V)
        assert M == M2
        if K >= 16 and eps <= F(1, 8) and a == T//2:
            assert 2*r >= K and 3*U >= r**a and 3*V >= r**(T-a)
            D = 1+6*(2**a+2**(T-a))+18*2**T
            assert M <= D*(1+F(N*N, K**(T+1)))
        choices.append(M)
    return min(choices)


def cap_compatible(n, T, K, eps):
    # Fast cross-multiplied form. Check the rational implementation at the boundary.
    a, b = eps.numerator, eps.denominator
    r = ceil_div((b-2*a)*(K-1), b)-2
    if r < 2:
        return True
    width = (1 << n)-1
    for i in range(1, T//2+1):
        U, V = r**i//2, r**(T-i)//2
        denom = K*U*V
        if 100*a*a*(denom+2*width*(U+V+width)) < b*b*denom:
            return False
    return True


def cap_ceiling(n, T, eps):
    lo, hi = 1, (1 << (2*n))+1
    while hi-lo > 1:
        mid = (hi+lo)//2
        if cap_compatible(n, T, mid, eps):
            lo = mid
        else:
            hi = mid
    assert cap_compatible(n, T, lo, eps)
    for K in (lo, hi):
        M = best_m(n, T, K, eps)
        assert cap_compatible(n, T, K, eps) == (M is None or 100*eps**2*M >= 1)
    if hi <= (1 << (2*n)):
        assert not cap_compatible(n, T, hi, eps)
    D = 1+6*(2**(T//2)+2**(T-T//2))+18*2**T
    if lo >= 16 and eps <= F(1, 8) and 200*D*eps**2 <= 1:
        assert lo**(T+1) <= 200*D*eps**2*2**(2*n)
    return lo


def capacity():
    cnt = 0
    for n, T, j in product((3, 4, 9, 31, 96, 224), range(2, 13), (4, 8, 16, 32)):
        eps = F(1, 2**j)
        K = cap_ceiling(n, T, eps)
        if n <= 4:
            ok = [x for x in range(1, 2**(2*n)+1) if cap_compatible(n, T, x, eps)]
            assert ok == list(range(1, K+1))
        cnt += 1
    print("finite ceiling cases", cnt)
    print("n=96, error=2^-16, (T, max integer message bits allowed by the balanced converse)")
    ceilings = [(T, cap_ceiling(96, T, F(1, 65536)).bit_length()-1) for T in range(2, 9)]
    # Blackthorn, section 17.5, at zero communication and error 2^-16.
    for T, m in ceilings:
        assert m + 1 == 1 + (2*96 + 8 - 2*16)//(T+1)
    print(ceilings)


def plain_parameters():
    tests = 0
    for lam in (*range(16, 81), 127, 128, 129, 256, 1023, 1024, 4097):
        r = lg(lam)
        V = 2**r
        w = 8*r
        h = lam*w
        B = V**2
        assert 4*lam <= 2*h
        assert 2*B+1 <= 2**(2*r+2)
        assert 2*h-4*lam*(2*r+2) == 8*(r-1)*lam
        assert B//2-1 >= 4*lam
        assert lg(4*lam*(2*B+2)) <= 2*lam
        b = 4*lam**2*w+3*h+2*V
        for L in (1, 2, 3, 9, lam, lam**2, lam**5, lam**11):
            p = power(max(4096, 128*(L+1)*(b+1)))
            N = p**24
            t, s = p**6, p**14
            H = (L+3)*s
            Q = power(4*L*p+1)
            D = Q**2
            q0 = 2*L+4*p*(L+1)
            assert 4*L*p < Q <= 8*L*p and D <= 64*p**4
            assert H <= 2*p**15 and b <= H < N <= (2*t)**5
            assert 64*t*t*(1+lg(H)) <= s
            assert 12*(q0+p+1) <= t and H-(L+1)*s == 2*s >= s+t
            budget = 2*q0+p+8*(D+2)*(L+1)*H+L*(b+p)+H+t
            assert budget < 4096*p**20 <= N
            # Integer exponents suffice. No enormous powers of two are allocated.
            assert 3*lg(2*(N+1)*H*H) <= t
            assert lg(2*L*N+1) <= p//2-1 and 3+6*D+p//2+1 <= t//8
            assert (L+1)*b+lg(L)+2 <= p//4    # bound the prefix comparison by 2^(-p/4)
            k = lam*(N+V)
            n = k+N+V
            assert F(k, 2*n) == F(lam, 2*(lam+1))
            assert ceil_div(k, h)*h >= k > (ceil_div(k, h)-1)*h
            assert ceil_div(k, V)*V >= k
            if lam == 16 and L == 2:
                print("length example", dict(b=b, p=p, share_length_bit_length=n.bit_length(), rate=str(F(k, 2*n))))
            tests += 1
    print("plain-model parameter cases", tests)


def sample_index(weights, count, index):
    word = []
    S = sum(weights)
    for j in reversed(range(count)):
        step = S**j
        for digit, weight in enumerate(weights):
            if index < weight*step:
                word.append(digit)
                index //= weight
                break
            index -= weight*step
        else:
            raise AssertionError("index out of range")
    return tuple(word)


def sampling():
    for weights in ((2, 0, 3), (1, 3, 1), (4, 1, 2)):
        S = sum(weights)
        for m in range(1, 5):
            pos = 0
            for word in product(range(len(weights)), repeat=m):
                width = 1
                for d in word:
                    width *= weights[d]
                for i in range(pos, pos+width):
                    assert sample_index(weights, m, i) == word
                pos += width
            assert pos == S**m
            for bits in (4, 9):
                grid = 1 << bits
                counts = Counter(sample_index(weights, m, u*S**m//grid) for u in range(grid))
                for word in product(range(len(weights)), repeat=m):
                    width = 1
                    for d in word:
                        width *= weights[d]
                    assert abs(F(counts[word], grid)-F(width, S**m)) <= F(1, grid)
    # Actual even Taylor sum at the smallest parameter via integer Horner evaluation.
    lam, B = 16, 256
    k = 4*B
    den = (2*B)**k * factorial(k)
    assert 2**(4*lam)*B**(k+1) < 2**(k+1)*factorial(k+1)
    W = []
    for z in range(B+1):
        num, d = 1, 1
        for j in range(k, 0, -1):
            d *= 2*B*j
            num = d-z*z*num
        assert d == den and num >= 0
        W.append((num << (4*lam))//d)
    assert W[0] == 2**64 and W == sorted(W, reverse=True) and W[-1] == 0
    print("sampler checked, positive weights at lambda=16", 2*sum(x > 0 for x in W)-1)


def mul(a, b, mod):
    v = 0
    top = 1 << (mod.bit_length()-1)
    while b:
        if b & 1:
            v ^= a
        a <<= 1
        if a & top:
            a ^= mod
        b >>= 1
    return v


def poly(blocks, x, mod):
    out = 0
    for c in blocks[::-1]:
        out = mul(out, x, mod) ^ c
    return out


def finite_fields():
    # Any fixed isomorphic field suffices for the degree bounds. Moduli x^4+x+1
    # and x^6+x+1 are also checked directly by the nonzero multiplication tables.
    for size, mod in ((16, 19), (64, 67)):
        for a in range(1, size):
            assert len({mul(a, b, mod) for b in range(size)}) == size
    advice = (0, 1, 63, 64, 65, 16383, 19277, 65535)
    rows = {z: [poly([(z >> (6*i)) & 63 for i in range(3)], x, 67)
                for x in range(64)] for z in advice}
    triples = 0
    for z, a, b in product(advice, repeat=3):
        if z not in (a, b):
            assert sum(x not in (y, w) for x, y, w in
                       zip(rows[z], rows[a], rows[b])) >= 64-2*2
            triples += 1
    # Check the graph overlap budget using several actual small batches.
    for j in (1, 3, 17, 64, 777):
        remain = j
        while remain:
            batch = ceil_div(remain, 16)
            old = []
            for val in range(batch):
                coeffs = [(val >> (4*i)) & 15 for i in range(5)]
                graph = {(x, poly(coeffs, x, 19)) for x in range(16)}
                assert all(len(graph & g) <= 4 for g in old)
                assert (j-remain)+sum(2**len(graph & g) for g in old) < j
                old.append(graph)
            remain -= batch
    # Test every nonzero difference of two 12-bit ciphertexts (three symbols).
    # The mask cancels. The leading zero below is the constant coefficient.
    for v in range(1, 16**3):
        diff = [0, v & 15, (v >> 4) & 15, v >> 8]
        cnt = Counter(poly(diff, a, 19) for a in range(16))
        assert max(cnt.values()) <= 3
    print("advice separation triples", triples, "MAC differences", 16**3-1)


def partition_sharpness():
    cases = 0
    for n, T in product((256, 512, 1024, 2048), range(2, 13)):
        ell = (2*n - 2*lg(n) - 4)//(T+1)
        K, N = 2**ell, 2**n
        assert N*N > 3*K*n*n*(1+(2*T+T*N+1)*ell + K**T)
        cases += 1
    # Exact Gram matrix of the full density-difference operator.
    # Averaging over (y,v) gives 1[x=x'](K 1[u=u']-1).
    gram_cases = 0
    for s, mod in ((1, 3), (2, 7), (3, 11)):
        for ell in range(1, s+1):
            K, S = 2**ell, 2**s
            words = list(product(range(S), range(K)))
            for m in range(K):
                table = [[K*int((u ^ v ^ (mul(x, y, mod) % K)) == m)-1
                          for y, v in words] for x, u in words]
                assert all(sum(row) == 0 for row in table)
                assert all(sum(col) == 0 for col in zip(*table))
                for (x, u), row in zip(words, table):
                    for (z, w), other in zip(words, table):
                        assert sum(i*j for i, j in zip(row, other)) == (
                            S*K*(x == z)*(K*(u == w)-1))
                gram_cases += 1
    # A pair of local measurements of a Bell state. Each two-dimensional basis
    # is an exact rotation. Verify all four label probabilities and the TV bound.
    state_cases = 0
    rotations = ((1, 0, 1), (3, 4, 5), (5, 12, 13), (8, 15, 17))
    s, K, mod = 4, 4, 19
    S = 1 << s
    for m, shift in product(range(K), range(4)):
        counts = Counter()
        for x, y, u, v in product(range(S), range(S), range(K), range(K)):
            a, b, c = rotations[(x+u+shift) % 4]
            d, e, f = rotations[(y+v+shift*v) % 4]
            match = F((a*d+b*e)**2, (c*f)**2)
            delta = K*int(u ^ v ^ (mul(x, y, mod) % K) == m)-1
            counts[0, 0] += delta*match
            counts[1, 1] += delta*match
            counts[1, 0] += delta*(1-match)
            counts[0, 1] += delta*(1-match)
        assert sum(counts.values()) == 0
        tv = sum(abs(v) for v in counts.values())/(4*(S*K)**2)
        assert tv**2 <= F(2, S)
        state_cases += 1
    for T in range(2, 33):
        t = T//2
        assert 2*(t+1) == T+1+(T % 2 == 0)
    print("partition sufficient bounds", cases, "Gram tables", gram_cases,
          "Bell partitions", state_cases)


def mm(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)


def rank_floor(num, den):
    """Return floor(2**(num/den)) by descending integer Newton iteration."""
    target = 1 << num
    d = 1 << ceil_div(num, den)
    while True:
        candidate = ((den-1)*d + target//d**(den-1))//den
        if candidate >= d:
            break
        d = candidate
    assert d**den <= target < (d+1)**den
    return d


def check_rank_budget(T, n, K, d):
    # Take u = 1/n and round both logarithms up in the sufficient condition.
    N = 1 << n
    q1 = 2*T+1
    r1 = 64*d*n*n+d
    W = 2*d*d*lg(1+24*n)+2*N*(T*r1*n+2*r1*d*lg(1+24*n))
    assert N*N > 12*q1*q1*K*n*n*(lg(4*q1*K*K*n)+(K+1)**T+W)


def rank_checks():
    scales = 0
    for T, n in product(range(2, 13), (256, 512, 1024, 2048)):
        ell = (2*n-4*lg(n))//(T+1)
        K = 1 << ell
        c = F(T-1, 4*(T+1))
        num, den = n*c.numerator, c.denominator
        rounded = 1 << (num//den)
        exact = rank_floor(num, den)
        assert rounded <= exact < 2*rounded
        check_rank_budget(T, n, K, rounded)
        check_rank_budget(T, n, K, exact)
        assert 1+2*c < F(2*T, T+1)
        scales += 1

    endpoint = 0
    for T, n in product(range(2, 13), (1024, 2048, 4096)):
        K = 1 << (2*n//(T+1)-7*lg(n))
        check_rank_budget(T, n, K, rank_floor(n*(T-1), 2*(T+1)))
        endpoint += 1

    # Check conditional centering for a graph with repeated and self submissions.
    # Exhaust all choices of two ordered targets at each of three vertices.
    graphs = 0
    for targets in product(range(3), repeat=6):
        edges = [targets[2*z:2*z+2] for z in range(3)]
        nbr = [set() for _ in range(3)]
        for z, row in enumerate(edges):
            for v in row:
                if z != v:
                    nbr[z].add(v)
                    nbr[v].add(z)
        remaining = set(range(3))
        order = []
        while remaining:
            x = min(remaining, key=lambda v: len(nbr[v] & remaining))
            assert len(nbr[x] & remaining) <= 4
            remaining.remove(x)
            order.append(x)
        colors = {}
        for v in order[::-1]:
            colors[v] = min(set(range(5))-{colors[w] for w in nbr[v] if w in colors})
        for cls in set(colors.values()):
            outside = [v for v in range(3) if colors[v] != cls]
            seen, centered = {}, Counter()
            for table in product(range(2), repeat=3):
                key = tuple(table[v] for v in outside)
                records = tuple(tuple(2 if y == z else table[y] for y in row)
                                for z, row in enumerate(edges) if colors[z] == cls)
                assert seen.setdefault(key, records) == records
                for z, row in enumerate(edges):
                    if colors[z] == cls:
                        record = tuple(2 if y == z else table[y] for y in row)
                        centered[key, record] += 1-2*table[z]
            assert all(val == 0 for val in centered.values())
        graphs += 1

    # Exact POVM frame with four directions and weights 1/2 in dimension 2.
    # The samples are not all commuting, and some sums are singular.
    frame = ((1, 0, 1), (0, 1, 1), (3, 4, 5), (4, -3, 5))
    ps = [(F(a*a, c*c), F(a*b, c*c), F(a*b, c*c), F(b*b, c*c))
          for a, b, c in frame]
    assert all(mm(P, P) == P for P in ps)
    assert mm(ps[0], ps[2]) != mm(ps[2], ps[0])
    for size in range(1, 5):
        sums, squares = [0]*4, [0]*4
        for draws in product(ps, repeat=size):
            R = tuple(F(2, size)*sum(vals) for vals in zip(*draws))
            diff = tuple(x-y for x, y in zip(R, I))
            diff2 = mm(diff, diff)
            for j in range(4):
                sums[j] += R[j]
                squares[j] += diff2[j]
        assert tuple(a/4**size for a in sums) == I
        assert tuple(a*size/4**size for a in squares) == I
    print("interior scales (rounded exponent and exact root)", scales, "rank endpoints", endpoint,
          "dependency graphs", graphs, "POVM sizes", 4)


def feedback_instrument(v, outcome):
    # Each of the two integer Kraus matrices is scaled by 1/25.
    a, b = ((3, 4) if outcome else (4, 3))
    rotation = (3, -4, 4, 3) if v else (4, 3, -3, 4)
    return mm((a, 0, 0, b), rotation)


def gram(A):
    a, b, c, d = A
    return a*a+c*c, a*b+c*d, b*b+d*d


def toy_key(x, y):
    return ((x*y) ^ (x >> 1) ^ y) & 1


def toy_header(msg, key):
    cipher = msg ^ key
    return 2*cipher + (cipher ^ key)


def read_header(head, key):
    return (head >> 1) ^ key if (head & 1) == ((head >> 1) ^ key) else None


def local(side, x, head, hist, replies, choice, mode):
    feedback = sum((j+1)*u for j, u in enumerate(replies))
    flag = (feedback+x+side+mode+sum(hist)+len(hist)) & 1
    mat = feedback_instrument(flag, choice)
    route = (mode+len(hist)+feedback+choice*(2+side)+(x & 1)) % 6
    if route <= 1:
        val, h = x, head
    elif route == 2:
        val, h = x, head ^ 3
    elif route == 3:
        val, h = x ^ 1, head
    else:
        val = (mode+feedback+side) % 4
        h = toy_header(mode & 1, toy_key((mode+feedback) % 4, (mode+feedback+1) % 4))
    return val, h, mat


def trial_path(side, x, head, picks, effective, mode):
    A, repl, history = I, (), []
    for j, key in enumerate(effective):
        val, h, op = local(side, x, head, picks[:j], repl, picks[j], mode)
        A = mm(op, A)
        out = read_header(h, key)
        history.append((val, h, out))
        repl += (0 if out is None else out,)
    return history, A


def ref(A, B):
    # Twice the unnormalized GHZ reference, with common denominators omitted.
    return tuple(a*b for a, b in zip(gram(A), gram(B)))


def direct_ref(A, B):
    # Separate partial trace by explicit GHZ amplitudes.
    return tuple(sum(A[2*i+u]*B[2*j+u]*A[2*i+v]*B[2*j+v]
                     for i, j in product(range(2), repeat=2))
                 for u, v in ((0, 0), (0, 1), (1, 1)))


def compare_prefixes(x, y, d, m, mode, T):
    head = toy_header(m, d)
    direct, telescope = Counter(), Counter()

    def contribute(table, z, A, B, step, sign=1):
        # z is the successful part. The length-T completion has absorbing death.
        for idx, a in enumerate(ref(A, B)):
            table[z, idx] += sign*a*25**(4*(T-step))

    def live(A, B, hx, hy, z):
        j = len(z)
        if j == T:
            contribute(direct, z, A, B, j)
            return
        for a, b in product(range(2), repeat=2):
            u, h, op = local(0, x, head, hx, z, a, mode)
            v, g, oq = local(1, y, head, hy, z, b, mode)
            W, Z = mm(op, A), mm(oq, B)
            assert ref(W, Z) == direct_ref(W, Z)
            key = d if (u, v) == (x, y) else toy_key(u, v)
            ans = read_header(h, key) if h == g else None
            if ans is None:
                contribute(direct, z, W, Z, j+1)
            else:
                live(W, Z, hx+(a,), hy+(b,), z+(ans,))

    live(I, I, (), (), ())
    contribute(telescope, (), I, I, 0)
    for t in range(1, T+1):
        for keys in product((0, 1), repeat=t):
            paths = list(product((0, 1), repeat=t))
            left = [trial_path(0, x, head, a, keys, mode) for a in paths]
            right = [trial_path(1, y, head, b, keys, mode) for b in paths]
            for (lh, A), (rh, B) in product(left, right):
                for (u, h, ans), (v, g, _), key in zip(lh, rh, keys):
                    if (h != g or ans is None or
                            key != (d if (u, v) == (x, y) else toy_key(u, v))):
                        break
                else:
                    z = tuple(entry[2] for entry in rh)
                    contribute(telescope, z, A, B, t)
                    contribute(telescope, z[:-1], A, B, t, -1)
    for z in set(direct) | set(telescope):
        assert direct[z] == telescope[z]
    assert tuple(sum(a for (_, j), a in direct.items() if j == i) for i in range(3)) == (
        25**(4*T), 0, 25**(4*T))
    return (any(idx == 1 and a for (_, idx), a in direct.items()),
            any(len(z) == T and a for (z, _), a in direct.items()))


def feedback():
    for f in (0, 1):
        assert tuple(sum(g[i] for g in [gram(feedback_instrument(f, b)) for b in (0, 1)])
                     for i in range(3)) == (625, 0, 625)
    counts = [0, 0]
    tested = 0
    for x, y, d, m, mode in product(range(4), range(4), range(2), range(2), range(6)):
        result = compare_prefixes(x, y, d, m, mode, 3)
        for i in range(2):
            counts[i] += int(result[i])
        tested += 1
    assert min(counts) > 0
    # Count one-row zeros and check the independent two-row product count
    # against all ordered pairs, including identical rows.
    for diff in range(1, 64):
        parity = [bin(a & diff).count('1') % 2 for a in range(64)]
        zero_pairs = sum(x == y == 0 for x, y in product(parity, repeat=2))
        assert zero_pairs == parity.count(0)**2 == 64**2//4
    print("feedback/reference cases", tested, "nonzero off-diagonal", counts[0],
          "with full success", counts[1])


def check_statistical_and_crs():
    check_parameter_source()
    grid_counts()
    separating_advice()
    base_encryption()
    right_instrument()
    tuple_measurement()
    hash_control()
    prefix_tests()
    quantum_histories(instrument, False)
    quantum_histories(full_rank, True)
    parameters()
    synthetic_parameters()
    growing_parameters()
    check_lengths()
    check_grid()
    check_real_arithmetic()
    check_hiding()
    check_shifts()
    check_toy_code()
    check_prefixes()


def check_balanced_and_plain():
    signed_cells()
    capacity()
    plain_parameters()
    sampling()
    finite_fields()
    partition_sharpness()
    rank_checks()
    feedback()


def main():
    print("Statistical codes and public CRS")
    check_statistical_and_crs()
    print("Balanced bounds and plain model")
    check_balanced_and_plain()
    print("PASS (exact finite checks only)")


if __name__ == "__main__":
    main()
