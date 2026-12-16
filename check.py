"""Exact-trace counts for Gaussian outer products of trace 1, 2^k or 5^k.

Run python3 check.py --limit 128. Only the last column is rounded.
The packing algorithm can also accept a list of reduced generating steps.
"""
import argparse
import csv
import sys
from collections import defaultdict
from math import isqrt, sqrt


def heights(limit):
    values = {1} if limit >= 1 else set()
    for p in (2, 5):
        m = p
        while m <= limit:
            values.add(m)
            m *= p
    return sorted(values)


def steps(limit):
    """All distinct permitted nonzero steps up to a trace bound."""
    by_norm = defaultdict(list)
    r = isqrt(limit)
    for a in range(-r, r+1):
        for b in range(-r, r+1):
            s = a*a + b*b
            if s <= limit:
                by_norm[s].append((a, b))
    out = set()
    for t in heights(limit):
        for A in range(t+1):
            B = t-A
            for a, b in by_norm[A]:
                for c, d in by_norm[B]:
                    out.add((A, B, a*c+b*d, b*c-a*d))
    return sorted(out, key=lambda h: (h[0]+h[1], h))


def packed(limit, moves=None):
    """Return bit sets keyed by (A,B). Bit (x+r)*width+(y+r) encodes x,y.

    Every intermediate step has nonnegative diagonal increments. Intermediate
    points are PSD, hence |x|, |y| <= floor(limit/2). Translation via bit shifts
    can never wrap a row or leave the grid. Increasing trace is a topological
    order, including for axis steps with one vanishing diagonal.
    """
    r = limit//2
    width = 2*r+1
    if moves is None:
        moves = steps(limit)
    moves = sorted(((a,b,x*width+y) for a,b,x,y in moves), key=lambda z: z[0]+z[1])
    result = {(0,0): 1 << (r*width+r)}
    for t in range(1,limit+1):
        for A in range(t+1):
            B = t-A
            bits = 0
            for a,b,s in moves:
                if a+b > t:
                    break
                if a <= A and b <= B:
                    prev = result[A-a, B-b]
                    bits |= (prev << s) if s >= 0 else (prev >> -s)
            result[A,B] = bits
    return result


def disk(radius_squared, r):
    width = 2*r+1
    bits = 0
    for x in range(-isqrt(radius_squared), isqrt(radius_squared)+1):
        ymax = isqrt(radius_squared-x*x)
        bits |= ((1 << (2*ymax+1))-1) << ((r+x)*width+r-ymax)
    return bits


def rows(limit):
    """Yield counts and a deepest hole witness for each trace."""
    states = packed(limit)
    r = limit//2
    width = 2*r+1
    mask = (1<<width)-1
    for t in range(1, limit+1):
        best = None
        total = hit = 0
        for a in range(t+1):
            b = t-a
            target = disk(a*b,r)
            reached = states[a,b]
            if reached & ~target:
                raise ArithmeticError((a, b, "step left the PSD cone"))
            total += target.bit_count()
            hit += reached.bit_count()
            misses = target & ~reached
            if not misses:
                continue
            # The step set is invariant under independent sign flips of x,y.
            # At fixed a,b,x and y>=0, the smallest missing y minimizes R^2.
            for x in range(r+1):
                ybits = ((misses >> ((r+x)*width)) & mask) >> r
                if ybits:
                    y = (ybits & -ybits).bit_length()-1
                    candidate = ((a-b)**2 + 4*(x*x+y*y), a,b,x,y)
                    if best is None or candidate < best:
                        best = candidate
        if best is None:
            yield (t,total,hit,total-hit)+("",)*6
        else:
            rr,a,b,x,y = best
            yield t,total,hit,total-hit,a,b,x,y,rr,f"{t-sqrt(rr):.6f}"


HEADER = ("trace","total","reached","holes","A","B","x","y","R_squared","depth_approx")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit",type=int,default=128)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("Use a positive trace limit")
    writer = csv.writer(sys.stdout,lineterminator=chr(10))
    writer.writerow(HEADER)
    writer.writerows(rows(args.limit))
