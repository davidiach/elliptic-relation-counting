"""Outer cutoff and extrapolation inequalities for unbounded-grid.md."""
from math import isqrt, prod


def log_up(t):
    return (t-1).bit_length()


def group_count(ratio, a, lengths):
    def terms(l):
        x = 2*a*l
        c = 1
        while x > 1:
            x = (x+ratio-1)//ratio
            c += 2
        return c
    return prod(terms(l) for l in lengths)


def run(lengths, m, b):
    d = len(lengths)
    t = m+b+d+32
    c = isqrt(t)
    a = 1 << ((log_up(4*t)+1)//2)
    assert c**3 >= t
    n2, nc, nt = [group_count(r, a, lengths) for r in (2, c, t)]
    assert nt <= nc <= n2 and nc <= 3**d * nt
    lam = m+b+5*d+log_up(n2)+32
    p = 16*1024*lam
    r = p+b+20*d+32
    den = 8*r
    j = den*r
    assert den**2 >= 16*c*c*r and j >= den*r
    lp = 8*(p+b+log_up((8*j)**d)+32)
    log_weight = lp * log_up(2*(64*j+5*lp))
    log_mass = b + log_up(d) + log_up(2+2*den) + (d-1)*log_up(2+den)
    # e^(-pi*r^2) < 2^(-r^2).
    assert log_weight + log_mass + p + 12 < r**2
    ell = 0
    z = log_up(2*(64*j+4*lp))
    while 3**ell*z > 5**ell:
        ell += 1
    assert nt*2**d * 3**(d*ell) > nc
    return nt, nc, ell


if __name__ == '__main__':
    count = 0
    for d in (1, 2, 8, 32, 128):
        for bits in (0, 1, 4, 8, 17, 127, 256, 320, 511):
            for m in (1, 65, 144, 1024, 65536):
                run([2**bits]*d, m, d+1)
                count += 1
    print(count, "tail and count checks passed")
    print("synthetic 8-axis illustration with M=144, b=4 and lengths 2^127")
    nt,nc,ell=run([2**127]*8,144,4)
    print("groups before and after extending j",nt,nc)
    print("short-box layers",ell,"rank savings",16*ell)
    print("unpruned Gaussian call ratio at least",nt*2**8*3**(8*ell)//nc)
