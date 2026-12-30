"""Finite certificates for the monomer-dimer coefficients in Theorems 1 and 2.

Run with assertions enabled. There are no input files, randomized steps or
numerical tolerances. Series lists start at degree zero. The only nonintegral
scalars are rational numbers.
"""

from fractions import Fraction as F


def choose(n, k):
    c = 1
    for j in range(1, k + 1):
        c = c * (n + 1 - j) // j
    return c


def factorial(n):
    f = 1
    for j in range(2, n + 1):
        f *= j
    return f


# Matrices act on columns. The last coordinate in affine matrices is 1.
def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def mm(a, b, mod=None):
    cols = tuple(zip(*b))
    prod = tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in cols)
                 for row in a)
    if mod is None:
        return prod
    return tuple(tuple(x % mod for x in row) for row in prod)


def mpow(a, k, mod=None):
    b = eye(len(a))
    while k:
        if k & 1:
            b = mm(b, a, mod)
        a = mm(a, a, mod)
        k //= 2
    return b


def scale(c, matrix):
    return tuple(tuple(c*x for x in row) for row in matrix)


def permutation(pi):
    return tuple(tuple(int(i == j) for j in pi) for i in range(len(pi)))


def affine(pi, sign=1, steps=0, axis=0):
    return tuple(tuple(sign*x for x in row) + (steps*int(i == axis),)
                 for i, row in enumerate(permutation(pi))) + ((0,)*len(pi) + (1,),)


def transvections():
    """Check every transition and every possible scalar in the run induction."""
    length, prime, truncation = 2*45+1, 97, 92
    assert length == 91 < truncation <= prime
    assert all(prime % k for k in range(2, prime))
    indices = range(4)
    zero = scale(0, eye(4))

    def block(a, b):
        return tuple(tuple(int(i == a and j != b) for j in indices) for i in indices)

    for a in indices:
        for b in indices:
            assert block(a, b) != zero
            for c in indices:
                assert mm(block(a, b), block(c, c)) == (
                    zero if b == c else block(a, c))
    for k in range(-length, length+1):
        if k:
            assert all((v*k) % prime for v in range(1, prime))
    # The intervening binomial coefficients vanish, and t^97 vanishes too.
    assert all(choose(prime, j) % prime == 0 for j in range(1, prime))
    # Store the linear coefficients of I + t M for the signed generators.
    matrices = {sign*(i+1): scale(sign, block(i, i))
                for i in indices for sign in (1, -1)}
    assert len(set(matrices.values())) == 8 and zero not in matrices.values()
    for s in matrices:
        assert matrices[-s] == scale(-1, matrices[s])
        assert mm(matrices[s], matrices[-s]) == zero
    return matrices, prime


def reflections():
    """Verify the expansion of letters, strict growth and modular power."""
    length = 2*35+1
    modulus = pow(13, 143)
    assert length == 71 and pow(13, 2*length) < modulus
    indices = range(7)
    unit = eye(7)
    b = []
    for i in indices:
        rows = list(unit)
        rows[i] = tuple(-1 if k == i else 2 for k in indices)
        assert mm(rows, rows) == unit
        assert max(sum(abs(x) for x in row) for row in rows) == 13
        for j in indices:
            if j != i:
                # Difference from a previous maximum x_j.
                assert tuple(rows[i][k] - unit[j][k] for k in indices) == tuple(
                    unit[j][k] - unit[i][k] + 2*int(k not in (i, j)) for k in indices)
        b.append(tuple(rows))
    pairs = {s: ((s, 0) if s > 0 else (0, -s)) for s in range(-6, 7) if s}
    for s, (i, j) in pairs.items():
        for t, (a, c) in pairs.items():
            if t != -s:
                assert i != j and a != c
                if j == a:
                    assert j == 0 and i != c
    f = {s: mm(b[i], b[j]) for s, (i, j) in pairs.items()}
    assert all(mm(f[s], f[-s]) == unit for s in f)
    images = {mm(x, unit, modulus) for x in f.values()}
    assert len(images) == 12 and unit not in images
    u = mm(f[1], f[-4])
    assert u == mm(b[1], b[4])
    delta = tuple(tuple(x-y for x, y in zip(row, ref)) for row, ref in zip(u, unit))
    assert mpow(delta, 3) == scale(0, unit)
    assert choose(modulus, 2) % modulus == 0
    assert mpow(u, modulus, modulus) == unit
    return f, modulus, b[0]


def geometry(size, d, f, power, b0=None):
    """Index signed steps by +/-1,...,+/-size, with 0 the internal step.

    Port 1 here is label 0 in Theorem 1 and label 1 in Theorem 2.
    The side bit is 0 for R, 1 for L.
    """
    axes = tuple(range(d))
    ports = tuple(range(1, size+1))
    shift = tuple((j+1) % d for j in axes)
    back = tuple((j-1) % d for j in axes)
    reverse = tuple((-1-j) % d for j in axes)
    eps = {i: 1 if i <= size//2 else -1 for i in ports}
    moves = {i: affine(shift, steps=eps[i]) for i in ports}
    moves.update({-i: affine(back, steps=-eps[i], axis=d-1) for i in ports})
    assert moves.keys() == f.keys()
    assert all(mm(moves[s], moves[-s]) == eye(d+1) for s in moves)
    assert mpow(permutation(shift), d) == eye(d)
    # The preceding finite-coordinate checks kill the same power.
    delta = mm(moves[1], moves[-(1+size//2)])
    assert delta == affine(axes, steps=2)
    period = mpow(delta, power)
    for j in axes:
        assert period == affine(axes, steps=2*power, axis=j)
        period = mm(mm(moves[1], period), moves[-1])
    assert period == affine(axes, steps=2*power)

    sites = {(side, i) for side in (0, 1) for i in ports}
    arcs = {((0, i), 0, (1, j)) for i in ports for j in ports}
    arcs.update(((0, i), i, (1, i)) for i in ports)
    arcs |= {(v, -s, u) for u, s, v in arcs}
    assert len(arcs) == 2*size*(size+1)
    assert {s for _, s, _ in arcs} == set(moves) | {0}
    assert all(u[0] != v[0] for u, _, v in arcs)
    for u in sites:
        adjacent = {(s, v) for a, s, v in arcs if a == u}
        assert len(adjacent) == size+1 and sum(s != 0 for s, _ in adjacent) == 1
    inside = {(0, 1)}
    for _ in range(2):
        inside |= {v for u, s, v in arcs if not s and u in inside}
    assert inside == sites

    identity = tuple(range(size+1))
    symmetries = []
    if size == 4:
        for mask in range(4):
            pi = (0,) + tuple(1+((i-1) ^ mask) for i in ports)
            c = permutation(tuple(i ^ mask for i in range(4)))
            symmetries.append((pi, 0, c, affine(axes, eps[mask+1])))
        symmetries.append((identity, 1, eye(4), affine(reverse, -1)))
    else:
        assert size == 6 and b0 is not None
        cycle, swap = (0, 2, 3, 1, 5, 6, 4), (0, 4, 5, 6, 1, 2, 3)
        symmetries.extend([(cycle, 0, permutation(cycle), eye(d+1)),
                           (swap, 0, permutation(swap), affine(axes, -1)),
                           (identity, 1, b0, affine(reverse, -1))])
    actions = []
    for pi, flip, c, e in symmetries:
        sign = 1 - 2*flip
        letter = {0: 0}
        for i in ports:
            letter[i], letter[-i] = sign*pi[i], -sign*pi[i]
        for s in moves:
            t = letter[s]
            # For the transvections the flip additionally substitutes -t for t.
            value = scale(sign, f[s]) if size == 4 else f[s]
            assert mm(c, value) == mm(f[t], c)
            assert mm(e, moves[s]) == mm(moves[t], e)
        action = {(a, i): (a ^ flip, pi[i]) for a, i in sites}
        assert {(action[u], letter[s], action[v]) for u, s, v in arcs} == arcs
        actions.append(action)
    orbit = {(0, 1)}
    while True:
        enlarged = orbit | {action[x] for action in actions for x in orbit}
        if enlarged == orbit:
            break
        orbit = enlarged
    assert orbit == sites


# Truncated arithmetic. The bound n is the last degree retained.
def mul(a, b, n):
    out = [0]*(n+1)
    for i, x in enumerate(a[:n+1]):
        if x:
            for j, y in enumerate(b[:n+1-i]):
                if y:
                    out[i+j] += x*y
    return out


def divide(a, b, n):
    assert b[0]
    out = []
    for k in range(n+1):
        x = a[k] if k < len(a) else 0
        x -= sum(b[j]*out[k-j] for j in range(1, min(k+1, len(b))))
        out.append(x if b[0] == 1 else F(x)/b[0])
    return out


def coeff(a, b, k):
    return sum(a[j]*b[k-j] for j in range(k+1))


def log_derivative(unit):
    deriv = [i*unit[i] for i in range(1, len(unit))]
    return divide(deriv, unit, len(deriv)-1)


def expand_in(p, target):
    """Solve target = sum c[k] p^k using the lowest remaining coefficient."""
    n = len(p)-1
    assert p[0] == 0 and p[1] > 0
    assert len(target) == n+1 and target[0] == 0
    rem = list(map(F, target))
    m, power = [F(0)], [1]
    for k in range(1, n+1):
        power = mul(power, p, n)
        assert power[k] == pow(p[1], k)
        m.append(rem[k]/power[k])
        rem = [x-m[k]*y for x, y in zip(rem, power)]
    assert not any(rem)
    return m


def triangular(p):
    """Integrate the covered fraction, then recover m and use duality."""
    n = len(p)-1
    m = expand_in(p, [0] + [F(p[k], 2*k) for k in range(1, n+1)])
    a = [F(0), F(0)] + [(F(1, k)-m[k])/(k-1) for k in range(2, n+1)]
    return m, a


def deletion_density(s, n):
    """Apply vertex deletion in a tree of complete bipartite cells."""
    h = [1]
    d = {(a, b): [1] for a in range(1, s+1) for b in range(s+1)}
    for k in range(1, n+1):
        h.append(-s*coeff(h, d[s, s-1], k-1))
        for (a, b), row in d.items():
            term = coeff(row, h, k-1)
            if b:
                term += b*coeff(row, d[b, a-1], k-1)
            row.append(-term)
    return [0] + [-x for x in d[s, s][1:]]


def matchings(left, right):
    """Enumerate partial injections independently of the binomial formula."""
    counts = [0]*(min(left, right)+1)

    def visit(i, available, used):
        if i == left:
            counts[used] += 1
            return
        visit(i+1, available, used)
        for j in available:
            visit(i+1, available - {j}, used+1)

    visit(0, set(range(right)), 0)
    assert counts == [choose(left, j)*choose(right, j)*factorial(j)
                      for j in range(len(counts))]
    return counts


def cell_inversion(s, n):
    """Whole-cell count in w, then Lagrange inversion for m and a separately."""
    full, removed = matchings(s, s), matchings(s-1, s)
    u = divide(removed, full, n)
    g = [0] + mul(u, u, n-1)
    edge = [0]
    for k in range(1, n+1):
        edge.append(g[k] + sum(edge[j]*edge[k-j] for j in range(1, k)))
    p_hat = [0] + [edge[k]-u[k] for k in range(1, n+1)]
    vacant = [1] + [-v for v in p_hat[1:]]
    z = divide(g, mul(vacant, vacant, n), n)
    assert z[:2] == [0, 1] and p_hat[:2] == [0, s+1]
    # C = w z'/z, B = (log(r g/p_hat))', D = w/p_hat.
    c = [1] + log_derivative(z[1:])
    b = [x-y for x, y in zip(log_derivative(g[1:]), log_derivative(p_hat[1:]))]
    d = divide([1], p_hat[1:], n-1)
    power = [F(1)] + [F(0)]*(n-1)
    m, a = [F(0)], [F(0), F(0)]
    for k in range(1, n+1):
        m.append(coeff(c, power, k-1)/(2*k))
        if k >= 2:
            a.append(-coeff(b, power, k-2)/(2*k*(k-1)))
        power = mul(power, d, n-1)
    if s == 4:
        # Re-expand g in p_hat and form log(r g/p_hat) coefficient by coefficient.
        unit = [(s+1)*x for x in expand_in(p_hat, g)[1:]]
        assert unit[0] == 1
        logf = [F(0)]
        for j in range(1, n):
            logf.append(unit[j] - sum(i*logf[i]*unit[j-i] for i in range(1, j))/F(j))
            assert a[j+1] == -logf[j]/(2*(j+1))
    return z, p_hat, m, a


def labelled_density(s, n):
    """Enumerate all internal edge subsets, tracking one free endpoint."""
    edges = [(1 << i) | (1 << (s+j)) for i in range(s) for j in range(s)]
    terms = {}
    for mask in range(1 << len(edges)):
        used = count = 0
        while mask:
            bit = mask & -mask
            edge = edges[bit.bit_length()-1]
            if used & edge:
                break
            used |= edge
            count += 1
            mask ^= bit
        else:
            key = count, int(not (used & 1))
            terms[key] = terms.get(key, 0) + 1
    for k in range(s+1):
        assert sum(terms.get((k, i), 0) for i in (0, 1)) == (
            choose(s, k)*choose(s, k)*factorial(k))
        assert terms.get((k, 1), 0) == choose(s-1, k)*choose(s, k)*factorial(k)

    def step(h):
        y = [1] + h[:n]
        powers = [[1] + [0]*n]
        for _ in range(2*s):
            powers.append(mul(powers[-1], y, n))
        num, branch, root = ([0]*(n+1) for _ in range(3))
        for (k, free), count in terms.items():
            vacant = 2*s - 2*k
            for j in range(n+1-k):
                weight = count*powers[vacant-free][j]
                branch[j+k] += weight
                if free:
                    num[j+k] += weight
                root[j+k] += count*powers[vacant][j]
        return divide(num, branch, n), divide(num, root, n)

    h = [1] + [0]*n
    for _ in range(n):
        h, _ = step(h)
    fixed, q = step(h)
    assert fixed == h and mul(q, [1]+mul(h, h, n-1), n) == h
    return [0] + [-x for x in q[1:]]


def activity_inversion(p):
    """Compute the negative powers of p(z)/z by differentiating them."""
    m = [F(0)]
    for k in range(1, len(p)):
        h = k-1
        g = [F(1, pow(p[1], h))]
        for j in range(1, k):
            total = sum((j-i+h*i)*p[i+1]*g[j-i] for i in range(1, j+1))
            g.append(-total/(j*p[1]))
        m.append(g[h]/(2*k))
    return m


def tree_series(s, n):
    p = deletion_density(s, n)
    m, a = triangular(p)
    z, p_hat, m_cell, a_cell = cell_inversion(s, n)
    composition = [0]
    for value in reversed(p):
        composition = mul(composition, z, n)
        composition[0] += value
    assert composition == p_hat and (m, a) == (m_cell, a_cell)
    if s <= 4:
        labelled = labelled_density(s, n)
        assert labelled == p and activity_inversion(labelled) == m
        assert triangular(labelled) == (m, a)
    assert all(type(x) is int for x in p)
    assert all(isinstance(x, F) for x in m + a + m_cell + a_cell)
    assert m[1] == F(1, 2) and m[2] == F(2*s+1, 4*(s+1))
    for k in range(2, n+1):
        assert m[k] + (k-1)*a[k] == F(1, k)
    return p, m, a


def strip_ring(length, n):
    """Take the trace of a four-state transfer matrix on a cyclic strip."""
    edges = [(i, 2+j) for i in range(2) for j in range(2)] + [(2, 4), (3, 5)]
    tiles = []
    for start in range(4):
        for mask in range(64):
            used = start
            cost = 0
            for i, (a, b) in enumerate(edges):
                if mask & (1 << i):
                    ends = (1 << a) | (1 << b)
                    if used & ends:
                        break
                    used |= ends
                    cost += 1
            else:
                tiles.append((start, used >> 4, cost))
    assert length > 2*n+1
    z = [0]*(n+1)
    for first in range(4):
        row = [[0]*(n+1) for _ in range(4)]
        row[first][0] = 1
        for _ in range(length):
            new = [[0]*(n+1) for _ in range(4)]
            for start, end, cost in tiles:
                for i in range(n+1-cost):
                    new[end][i+cost] += row[start][i]
            row = new
        z = [x+y for x, y in zip(z, row[first])]
    assert z[:3] == [1, 6*length, choose(6*length, 2)-12*length]
    assert z == strip_by_deletion(length, n)
    p = [0] + [F(x, 2*length) for x in log_derivative(z)]
    assert p[1] == 3
    return triangular(p)


def strip_by_deletion(length, n):
    adj = [0]*(4*length)
    for i in range(length):
        for a in range(2):
            r = 4*i + 2 + a
            for left in (4*i, 4*i+1, 4*((i+1) % length)+a):
                adj[r] |= 1 << left
                adj[left] |= 1 << r
    assert all(bin(x).count("1") == 3 for x in adj)
    memo = {0: [1]+[0]*n}

    def count(mask):
        if mask in memo:
            return memo[mask]
        bit = mask & -mask
        rest = mask ^ bit
        pairs = adj[bit.bit_length()-1] & rest
        total = count(rest)[:]
        while pairs:
            mate = pairs & -pairs
            pairs ^= mate
            smaller = count(rest ^ mate)
            for i in range(n):
                total[i+1] += smaller[i]
        memo[mask] = total
        return total

    return count((1 << len(adj))-1)


def split_density(n):
    """Vertex deletion on the two-axis lattice. Recenter every call at R_0."""
    root = (0, 0, 0, 0)

    def neighbors(v):
        x, y, side, i = v
        step = 1 - 2*side
        return ((x, y, 1-side, 0), (x, y, 1-side, 1),
                (x+step*(i == 0), y+step*(i == 1), 1-side, i))

    # Number the rooted n-ball in breadth-first order.
    distance = {root: 0}
    queue = [root]
    for v in queue:
        if distance[v] < n:
            for u in neighbors(v):
                if u not in distance:
                    distance[u] = distance[v]+1
                    queue.append(u)
    number = {v: i for i, v in enumerate(queue)}
    adj = [tuple(number[u] for u in neighbors(v) if u in number) for v in queue]
    radius = [distance[v] for v in queue] + [n+1]
    # Map each neighbor to the root by translation and side reversal.
    # If needed exchange the two axes and labels too.
    transforms = {}
    for step in adj[0]:
        dx, dy, _, i = queue[step]
        table = []
        for x, y, side, j in queue:
            a, b = dx-x, dy-y
            u = (b, a, 1-side, j ^ 1) if i else (a, b, 1-side, j)
            table.append(number.get(u, len(queue)))
        assert table[step] == 0
        transforms[step] = table

    def visible(deleted, k):
        # A path in the remaining k-ball can encounter only the first
        # deleted vertex on that path. Forget deletions hidden behind it.
        blocked, seen = set(deleted), {0}
        front, boundary = [0], []
        for _ in range(k):
            layer = []
            for v in front:
                for u in adj[v]:
                    if u not in seen:
                        seen.add(u)
                        if u in blocked:
                            boundary.append(u)
                        else:
                            layer.append(u)
            front = layer
            if not front or len(boundary) == len(blocked):
                break
        return tuple(sorted(boundary))

    memo = [{} for _ in range(n+1)]

    def ratio(deleted, k):
        if not k:
            return [1]
        if deleted in memo[k]:
            return memo[k][deleted]
        if len(deleted) > 2:
            deleted = visible(deleted, k)
            if deleted in memo[k]:
                return memo[k][deleted]
        total = [0]*k
        for edge, table in transforms.items():
            if edge not in deleted:
                sub = tuple(sorted(table[i] for i in (0,)+deleted if radius[table[i]] < k))
                row = ratio(sub, k-1)
                for j, value in enumerate(row):
                    total[j] += value
        q = [1]
        for j in range(k):
            q.append(-coeff(q, total, j))
        # Limit storage. Uncached entries are simply recomputed.
        if len(memo[k]) < 40000:
            memo[k][deleted] = q
        return q

    return [0] + [-x for x in ratio((), n)[1:]]


def controls():
    strip_m, strip_a = strip_ring(62, 30)
    assert (strip_m, strip_a) == strip_ring(63, 30)
    _, tree_m, tree_a = tree_series(2, 45)
    split_m, split_a = triangular(split_density(30))
    assert strip_m[:6] == tree_m[:6] == split_m[:6]
    assert (strip_m[6], tree_m[6]) == (F(415, 2916), F(145, 972))
    assert split_m[:10] == tree_m[:10] and split_m[10] == F(67547, 708588)
    assert all(x > 0 for x in strip_m[1:30] + strip_a[2:10])
    assert all(x > 0 for x in tree_m[1:] + tree_a[2:])
    for label, m, a, u, v in (
        ("strip", strip_m, strip_a, -6661, -200524307103378107),
        ("tree", tree_m, tree_a, 16019, 455876408751582277),
        ("two axes", split_m, split_a, 16559, 457972147922734549),
    ):
        assert a[10] == F(u, 31886460) and m[30] == F(v, 16210220612075905068)
        print("K(2,2)", label, "| a_10 =", a[10], "| m_30 =", m[30])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions by running without -O")
    f, prime = transvections()
    for d in (2, 3):
        geometry(4, d, f, prime)
    print("Degree 5 | length 91 run induction | periods and site actions in ranks 2, 3")
    p, m, a = tree_series(4, 45)
    assert p[1:7] == [5, -45, 485, -5689, 70005, -888093]
    assert m[1:5] == [F(1, 2), F(9, 20), F(49, 150), F(1137, 5000)]
    assert m[25] == F(1962675303405894670249, 46566128730773925781250)
    assert all(x > 0 for x in a[2:25] + m[1:45])
    assert min(k*m[k] for k in range(1, 45)) > F(17, 100)
    assert max(k*m[k] for k in range(2, 25)) == F(49, 50)
    assert a[25] == F(-100030154174937638999, 1117587089538574218750000) < 0
    assert m[45] == F(-366673228833112290417756099231458718431,
                      124900090270330110797658562660217285156250) < 0
    print("K(4,4) | deletion, cell inversion and labelled subsets agree through 45")
    print("a_2..a_24 > 0 | a_25 =", a[25])
    print("m_1..m_44 > 0 | m_45 =", m[45])

    f, modulus, b0 = reflections()
    for d in (2, 3, 7):
        geometry(6, d, f, modulus, b0)
    print("Degree 7 | length 71 reflection bound | periods and site actions in ranks 2, 3, 7")
    p, m, a = tree_series(6, 35)
    assert p[1:7] == [7, -91, 1435, -24805, 451747, -8503339]
    assert p[18] == -40164086267655067177435
    assert p[35] == 1420212941826870713816226839602843741720429627
    assert m[1:5] == [F(1, 2), F(13, 28), F(97, 294), F(4345, 19208)]
    assert m[18] == F(1191950344675441063, 20107651106998224252)
    assert all(x > 0 for x in a[2:18] + m[1:35])
    assert min(k*m[k] for k in range(1, 35)) > F(1, 20)
    assert max(k*m[k] for k in range(2, 18)) < F(249, 250)
    assert [k for k, c in enumerate(a) if c < 0] == [18, 25, 29, 33, 34]
    assert a[18] == F(-74858616508873049, 341830068818969812284) < 0
    assert m[35] == F(-6841833905912359102614674771408641247,
                      1070069044235980333563563003849377848070) < 0
    print("K(6,6) | deletion and cell inversion agree through 35")
    print("a_2..a_17 > 0 | a_18 =", a[18])
    print("m_1..m_34 > 0 | m_35 =", m[35])
    controls()
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
