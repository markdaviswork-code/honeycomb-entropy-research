"""Honeycomb monomer-dimer entropy. Python 3.12 + NumPy, one process.
Exact matching counts and rational error bounds. See README.md.
"""
from fractions import Fraction
import json
import numpy as np


def step(v, W, p, q, y, side, remove, first):
    """Consume one row. side=-1 sweeps down; side=1 sweeps up."""
    h = 0*v  # counts with a horizontal edge entering from the left
    for x in range(W):
        s = (x+y+p) % 2
        incoming = (s == int(side == -1))
        missing = (x == 0 and (y < 0 or (y == 0 and remove)))
        # Every added outer leaf gives one extra option for a free vertex.
        weight = 1 + int(x == W-1 and s == q) + int(first and incoming and s == q)
        if incoming:
            # Pop the oldest vertical bit. h1 is forbidden (two incident edges).
            v0, v1 = v.reshape(2, -1)
            h0, h1 = h.reshape(2, -1)
            if missing:
                v, h = v0, 0*v0
            else:
                v, h = (v0 if weight == 1 else weight*v0) + v1 + h0, v0
        else:
            # Append the new vertical bit in the least significant position.
            z = 0*v
            if missing:
                v, h = np.stack([v,z],1).ravel(), np.stack([z,z],1).ravel()
            else:
                free = v if weight == 1 else weight*v
                v, h = np.stack([free+h,v],1).ravel(), np.stack([v,z],1).ravel()
    return v  # no horizontal bond can leave the row


def half(W, H, p, q, side):
    v = np.zeros(1 << (W//2), dtype=object)  # Python integers, no word limit
    v[0] = 1
    for j in range(H, 0, -1):
        v = step(v, W, p, q, side*j, side, False, j == H)
    return v


def ratio(W, H, p, q):
    """Z(patch without origin)/Z(patch)."""
    assert W >= 2 and W % 2 == 0 and H >= 1
    a = half(W,H,p,q,-1)
    b = half(W,H,p,q,1)

    def count(remove):
        row = step(a, W, p, q, 0, -1, remove, False)
        return int(row @ b)  # agree on every bond crossing rows 0 and 1

    return Fraction(count(True), count(False))


def log_bounds(product):
    # -log(product)/2 = atanh(t). Truncate after 64 positive terms.
    t = (1-product)/(1+product)
    assert 0 < t < Fraction(3,5)
    S = 10**32
    a, b = t.numerator, t.denominator
    u, v = a, b
    total = 0
    for j in range(64):
        total += (S*u)//((2*j+1)*v)
        u *= a*a
        v *= b*b
    tail = Fraction(3,5)**129 / (129*(1-Fraction(3,5)**2))
    return Fraction(total,S), Fraction(total+64,S)+tail


def enclosure(W=34, H=24):
    # Excluding vertices of the root color makes its monomer probability
    # smaller, giving an upper bound on the entropy. Other color: reverse.
    low_product = ratio(W,H,0,0)*ratio(W,H,1,1)
    high_product = ratio(W,H,0,1)*ratio(W,H,1,0)
    assert low_product <= high_product
    lo = log_bounds(high_product)[0]
    hi = log_bounds(low_product)[1]
    D = 10**23
    return Fraction(int(lo*D), D), Fraction(-((-hi*D)//1), D)


if __name__ == '__main__':
    print(json.dumps({'interval': [str(x) for x in enclosure()]}))
