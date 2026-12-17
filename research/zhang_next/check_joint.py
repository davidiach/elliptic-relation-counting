"""Exact finite checks of the signed cone, joint radix split and clock."""
from fractions import Fraction as Q
from math import isqrt


def interval(n):
    return range(-n, n+1)


def check(b, root):
    K = root**2
    W = 3*b*root
    R = isqrt(W-1)+1
    old, new = {}, {}
    for l in interval(6*root):
        for n in interval(3*root):
            parity = 1 if (l+n) % 2 == 0 else -1
            for k in interval(W):
                w = b*l+k
                q2 = 2*w - 2*b*b*n - b
                e = l*(l-1)//2 + n*(n+1)//2 + n*k
                assert (8*b*b*e == (2*w-b)**2 + 4*k*k + 4*b*b*n*(n+1)
                        - b*b - 4*q2*k)
                s = parity*((q2 < 0) - (k < 0))
                if s and e <= K:
                    assert 0 <= e and abs(w) <= W
                    old[l,n,k] = (s,e,w)
            for h in interval(R):
                for r in range(R):
                    w = R*h+r
                    k = w-b*l
                    eta2 = 2*(R*h+r-b*l)+1
                    q2 = 2*(R*h+r)-2*b*b*n-b
                    s = parity*((q2 < 0) - (eta2 < 0))
                    e2 = l*l-l+n*n+n+2*n*(R*h+r-b*l)
                    assert e2 % 2 == 0
                    if s and e2 <= 2*K:
                        assert (l,n,k) not in new
                        assert divmod(b*l+k, R) == (h,r)
                        assert abs(k) <= W and abs(w) <= W
                        for x in interval(4):
                            assert (b*l+k)*x == R*(h*x)+r*x
                            assert max(abs(h*x),abs(r*x)) <= 4*R
                        new[l,n,k] = (s,e2//2,w)
    assert old == new
    return len(old), sum(w < 0 for s,e,w in old.values())


def clock():
    u, v, c2 = Q(3), Q(6), Q(21)
    k, j = 2+2*u, 1+(1+2*u)/2
    A = (k+j)+2*j+(k+2)
    assert (k,j,A) == (8,Q(9,2),Q(63,2))
    assert 7*k == 56 < A+(1+v/u)*c2/2 == 3*c2
    # Compare squares. All quantities are positive.
    assert 0 < 9*c2-24-80 == 85
    assert (9*c2-24-80)**2 < 4*24*80
    print("K, J and analytic powers", k, j, A)
    print("56 < 63 and 3 sqrt(21) < sqrt(24) + sqrt(80)")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run Python without -O so assertions are checked.")
    counts = [check(b, root) for b in (1,3,5,7,9) for root in (1,2,3)]
    total, neg = map(sum,zip(*counts))
    assert 0 < neg < total
    print(len(counts), "toy cones,", total, "signed terms,", neg, "negative w")
    clock()
