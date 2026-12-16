"""A full-column-rank certificate for the carried shell problem, over F_1000003.

Only integers are used. Run with ordinary Python 3, no optimization flags.
"""
from itertools import combinations_with_replacement
from math import isqrt

P = 1_000_003
H = 360


def assert_prime(p):
    assert p > 2 and all(p % j for j in range(2, isqrt(p)+1))


def carry_columns(h):
    # First count each Gaussian pair modulo 25. Then combine the two pairs.
    a = [[0]*(h+1) for i in range(25)]
    rmax = isqrt(h)
    for r in range(-rmax, rmax+1):
        for s in range(-rmax, rmax+1):
            d = r*r + s*s
            if d <= h:
                a[(r+2*s) % 25][d] += 1
    support = [[(j,x) for j,x in enumerate(v) if x] for v in a]
    v = [[0]*(h+1) for i in range(25)]
    for i, a0 in enumerate(support):
        for j, a1 in enumerate(support):
            out = v[(i+5*j) % 25]
            for k, c in a0:
                for l, d in a1:
                    if k+l > h:
                        break
                    out[k+l] += c*d
    assert all(v[z] == v[-z] for z in range(25))
    # Confirm the advertised old shell identity fails in exactly the stated way.
    assert [3*x[0] - 45*x[2] + x[66] for x in v] == [
        47,1,47,-37,5,-5,6,2,4,2,-11,1,-1,-1,1,-11,2,4,2,6,-5,5,-37,47,1]
    return v[:13]


def convolution(a, b):
    out = [0]*len(a)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:len(a)-i]):
                out[i+j] += x*y
    return [v % P for v in out]


def rank_certificate():
    assert_prime(P)
    v = carry_columns(H)
    pivots = {}
    det = 1
    order = []
    for count, (a, b, c) in enumerate(combinations_with_replacement(range(13), 3), 1):
        row = convolution(convolution(v[a], v[b]), v[c]) + [1]
        for j in range(H+2):
            x = row[j]
            if not x:
                continue
            if j in pivots:
                short = pivots[j]
                row[j:] = [(y-x*z) % P for y,z in zip(row[j:], short)]
            else:
                order.append(j)
                det = det * x % P
                inv = pow(x, -1, P)
                pivots[j] = [(y*inv) % P for y in row[j:]]
                break
        if len(pivots) == H+2:
            break
    assert set(pivots) == set(range(H+2))
    inversions = sum(i > j for t,i in enumerate(order) for j in order[t+1:])
    det = (-1)**inversions * det % P
    assert det != 0
    print("Radix 5, three carried pairs, shells 0 through", H)
    print("Lexicographic rows scanned", count)
    print("Rank including the all-ones column", len(pivots), "modulo", P)
    print("Determinant of the first independent rows, in scan order, modulo", P, "=", det)
    print("No rational weights on this prefix. First possible last index >=", H+1)


if __name__ == "__main__":
    rank_certificate()
