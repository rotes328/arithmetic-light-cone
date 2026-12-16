"""Finite exact checks of Sections 4–7 and the change of coordinates."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import unittest

from check import steps, packed
from test_check import unpack


def directions():
    # Costs are multiplied by the integral length. No floating point is used.
    for e in product(range(-4, 5), repeat=3):
        length2 = sum(c*c for c in e)
        if length2 in (1, 9, 25):
            yield e, isqrt(length2)


def cost(h, e, length):
    a,b,x,y = h
    return (a+b)*length - (2*x*e[0] + 2*y*e[1] + (a-b)*e[2])


def relaxed_levels(n, e, length, moves):
    table = []
    m = 1
    while m <= n:
        horizontal = m*(length-max(abs(e[0]), abs(e[1])))
        best = min(cost(h,e,length) for h in moves if sum(h[:2]) == m)
        table.append(min(best, horizontal))
        m *= 5
    return table


def digit_cost(t, levels):
    total = 0
    for value in levels:
        t, d = divmod(t, 5)
        total += d*value
    if t:
        raise ValueError("insufficient levels")
    return total


class TestReductions(unittest.TestCase):
    def test_projection_and_cosets(self):
        n = 28
        moves = steps(n)
        states = list(unpack(packed(n), n))
        for e, length in directions():
            levels = relaxed_levels(n, e, length, moves)
            h = [digit_cost(t, levels) for t in range(n+1)]
            best = [10**9]*(n+1)
            for a,b,x,y in states:
                t = a+b
                p = cost((a,b,x,y), e, length)
                best[t] = min(best[t], p)
                r = t - 2*(x % 2 + y % 2)
                if r < 0 or p < h[r]:
                    self.fail((e, a, b, x, y, p, r))
            for t in range(n+1):
                self.assertLessEqual(h[t], best[t])
                self.assertLessEqual(best[t], h[t]+length)

    def test_long_carry(self):
        for k in range(1,101):
            for r in range(4):
                t = 5**k+r-4
                self.assertEqual(t % 5, r+1)
                for _ in range(1,k):
                    t //= 5
                    self.assertEqual(t % 5, 4)
                self.assertLess(t, 5)

    def test_parity(self):
        for a,b,x,y in steps(625):
            if (a+b) % 2:
                self.assertEqual((x % 2, y % 2), (0,0))
            if a+b == 2 and a == b:
                self.assertEqual(abs(x)+abs(y), 1)

    def test_boost_and_planar_example(self):
        rows = ((3,2,2,0),(2,2,1,0),(2,1,2,0),(0,0,0,1))
        metric = (1,-1,-1,-1)
        for i,j in product(range(4), repeat=2):
            self.assertEqual(sum(metric[k]*rows[k][i]*rows[k][j] for k in range(4)),
                             metric[i] if i == j else 0)
        self.assertEqual(tuple(2*r[0] for r in rows), (6,4,4,0))
        reached = {(a+b, 2*x, 2*y, a-b) for a,b,x,y in unpack(packed(6),6)}
        self.assertIn((2,0,0,0), reached)
        self.assertNotIn((6,4,4,0), reached)
        counts = [0,0]
        for x,y in product(range(-6,7,2),repeat=2):
            if x*x + y*y <= 36:
                hit = (6,x,y,0) in reached
                self.assertEqual(hit, abs(x)+abs(y) <= 6)
                counts[hit] += 1
        self.assertEqual(counts, [4,25])

    def test_jensen_constant(self):
        # Rational interval endpoints for pi and log 5 as in Section 4.
        lo, hi = F(314159,100000), F(314160,100000)
        loglo, loghi = F(160943,100000), F(160944,100000)
        b = F(11,8)
        jlo, jhi = 2*lo**2/15, 2*hi**2/15
        zeta_upper = sum(F(1,n**3) for n in range(1,21)) + F(1,800)
        self.assertLess(zeta_upper, F(1203,1000))
        ilo = 4*b*jlo/(4*b+F(24,25)*F(1203,1000)/jlo)**2
        self.assertGreater((1-jhi/loglo/b+ilo/loghi)/b, F(3,8))


if __name__ == "__main__":
    unittest.main()
