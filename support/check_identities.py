"""Elementary checks for the integral and local calculations in Watkins.tex.

All calculations use integers, polynomials over Z, or finite vector spaces.
Run with Python 3.9 or later. No files or network access are needed.
"""
from itertools import product


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def matrix_product(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def determinant(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**i * x * determinant(tuple(row[:i]+row[i+1:]
                                                for row in a[1:]))
               for i, x in enumerate(a[0]))


def gram_check():
    # Each entry is an integer polynomial in q and A. The q-degree is
    # at most 6 and the A-degree at most 6 in the determinant identity,
    # and at most 4 in the cleared inverse. A 7 x 7 grid suffices.
    for q, a in product(range(7), repeat=2):
        l = (q+1)**2-a*a
        x, y, z = q*(q+1), q*a, a*a-q-1
        gram = ((x,y,z), (y,x,y), (z,y,x))
        adj = ((q*q,-q*a,q), (-q*a,q*q-1+a*a,-q*a), (q,-q*a,q*q))
        check(determinant(gram) == q*(q-1)*l*l, (q, a, "determinant"))
        scaled = q*(q-1)*l
        check(matrix_product(gram, adj) ==
              ((scaled,0,0),(0,scaled,0),(0,0,scaled)), (q, a, "inverse"))
    print("Auxiliary Gram matrix: both polynomial identities verified.")


def boundary_check():
    # In Sym^2 with coinvariants the coordinates of q_0 are (1,1,1).
    # The first-order error for 1 + 2Z is (p, trace Z, r) modulo 2.
    for l, p, r, s in product(range(2), repeat=4):
        a, b, c, d = 1+2*l, 2*p, 2*r, 1+2*s
        image = (a*a+a*b+b*b, 2*a*c+a*d+b*c+2*b*d, c*c+c*d+d*d)
        error = tuple(((x-1)//2) % 2 for x in image)
        check(error == (p, l ^ s, r), (l, p, r, s, "boundary"))
    # Check the two involutory integral lifts before allowing perturbations.
    for a,b,c,d in [(0,1,1,0),(1,-1,0,-1)]:
        check((a*a+a*b+b*b, 2*a*c+a*d+b*c+2*b*d, c*c+c*d+d*d)
              == (1,1,1) and a*d-b*c == -1, "lift")
    print("Symmetric square: integral generators and all 16 perturbations verified.")


def basis(vectors):
    """Canonical reduced basis of binary row vectors encoded by integers."""
    pivots = {}
    for x in vectors:
        for p in sorted(pivots, reverse=True):
            if x & (1 << p):
                x ^= pivots[p]
        if x:
            p = x.bit_length() - 1
            for q, y in pivots.items():
                if y & (1 << p):
                    pivots[q] = y ^ x
            pivots[p] = x
    return tuple(pivots[p] for p in sorted(pivots, reverse=True))


def extensions(initial, ncols, target):
    """Enumerate all target-dimensional subspaces containing initial."""
    systems = {initial}
    for rank in range(len(initial), target):
        larger = set()
        for b in systems:
            pivots = sum(1 << (x.bit_length()-1) for x in b)
            for v in range(1, 1 << ncols):
                if not v & pivots:
                    larger.add(basis(b + (v,)))
        systems = larger
    return sorted(systems)


def hilbert(a, b):
    # Square classes in the ordered basis [-1], [5], [2].
    return ((a & b & 1) ^ ((a >> 1) & (b >> 2) & 1)
            ^ ((a >> 2) & (b >> 1) & 1))


def evaluate(a, x):
    return bin(a & x).count("1") % 2


def columns(row):
    return row & 7, (row >> 3) & 7, (row >> 6) & 7


def tangent_check():
    # The triple (l,p,r) encodes the matrix (l p; r l) of characters.
    # Check the exceptional case in the weight-zero basis argument.
    # No choice of the diagonal character of Z is needed.
    total = admissible = trace_cases = 0
    for s, t in product(range(8), repeat=2):
        if hilbert(t, s):
            continue
        # Divided changes of frame from E12, E21 and E11.
        initial = basis((t | (1 << 3), s | (1 << 6), s << 3 | t << 6))
        for m in extensions(initial, 9, 4):
            total += 1
            # Any scalar in M must lift to an additive character mod 4.
            # Its cup square therefore vanishes.
            if any(hilbert(x,x) and len(basis(m+(x,))) == 4
                   for x in range(1,8)):
                continue
            admissible += 1
            k = len(basis(v >> 3 for v in m))
            z = len(basis(l ^ p ^ r for l,p,r in map(columns, m)))
            check(k == 4 or z >= 2, (s,t,m,"balanced basis"))
            # At exponent five, s has odd valuation and t = -1 or -5.
            # A cost of three implies the projection is four-dimensional
            # and some lower entry has nonzero pairing with [5].
            if not (s & 4 and t in (1,3) and k == 4):
                continue
            if not any(hilbert(2,r) for l,p,r in map(columns,m)):
                continue
            trace_cases += 1
            check(any((evaluate(l,x)*evaluate(1,x)
                       ^ evaluate(p,x)*evaluate(t,x)
                       ^ evaluate(r,x)*evaluate(s,x))
                      for l,p,r in map(columns,m) for x in range(8)),
                  (s,t,m,"half-trace"))
    counts = total, admissible, trace_cases
    check(counts == (10080, 9210, 128), ("Unexpected enumeration", counts))
    print("Local linear algebra: %d triples (s,t,M), %d after the scalar test, "
          "%d in the half-trace test." % counts)


def conductor_check():
    # Compare each gain with the corresponding Kummer cost.
    rows = [(3,2,2), (3,3,3), (5,2,2), (5,3,3),
            (6,2,2), (7,2,2), (8,2,2)]
    rows.extend((4, a, 4-a+2*(a == 3)) for a in (2,3))
    rows.extend((6, 2, 5-a+(a >= 3)) for a in (2,3,4))
    rows.extend((6, 3, 7-a+(a >= 3)) for a in (2,3,4,5))
    for a,c,g in rows:
        check(g >= c, ("conductor comparison", a,c,g))
    # Twists of semistable representations, using the weakest allowed
    # valuation of the area quotient. b=1 for multiplicative reduction.
    for e, (b, d, v) in product((2,3), ((0,0,2),(0,2,-1),(1,2,2))):
        check(2*e-1+1-v >= 1+d-b, ("semistable twist", e,b,d,v))
    print("Conductor table: %d entries and 6 semistable twists verified."
          % len(rows))


if __name__ == "__main__":
    boundary_check()
    gram_check()
    tangent_check()
    conductor_check()
