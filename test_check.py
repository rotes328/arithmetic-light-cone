"""Cross-checks that do not depend on numerical linear algebra."""
import unittest
from collections import Counter, deque
from math import gcd, isqrt
from itertools import product
from check import packed, steps, rows, heights, HEADER
import csv
from pathlib import Path


def lattice(cap):
    for t in range(1,cap+1):
        for a in range(t+1):
            b = t-a
            r = isqrt(a*b)
            for x in range(-r,r+1):
                s = isqrt(a*b-x*x)
                for y in range(-s,s+1):
                    yield a,b,x,y


def brute(n, traces):
    # Enumerate Gaussian pairs independently by a direct loop over four integers.
    g = set()
    for a,b,c,d in product(range(-isqrt(n),isqrt(n)+1),repeat=4):
        if a*a+b*b+c*c+d*d in traces:
            g.add((a*a+b*b,c*c+d*d,a*c+b*d,b*c-a*d))
    start=(0,0,0,0)
    q=deque([start])
    seen={start}
    while q:
        a,b,x,y=q.popleft()
        for u,v,r,s in g:
            if a+b+u+v > n:
                continue
            z=a+u,b+v,x+r,y+s
            if z not in seen:
                seen.add(z)
                q.append(z)
    return seen


def unpack(states,n):
    r=n//2
    for (a,b),bits in states.items():
        while bits:
            lowest = bits & -bits
            x,y=divmod(lowest.bit_length()-1,2*r+1)
            yield a,b,x-r,y-r
            bits ^= lowest


class TestCone(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n = 20
        cls.direct = brute(cls.n, {1,2,4,5,8,16})

    def test_every_small_point(self):
        self.assertEqual(self.direct, set(unpack(packed(self.n), self.n)))
        # Check the odd-trace packing separately.
        self.assertEqual({h for h in self.direct if sum(h[:2])<=17},
                         set(unpack(packed(17),17)))

    def test_counts_and_depths(self):
        points = set(lattice(self.n))
        for t,total,reached,missing,a,b,x,y,rr,_ in rows(self.n):
            section = {h for h in points if sum(h[:2])==t}
            holes = section - self.direct
            self.assertEqual((total,reached,missing),
                             (len(section),len(section & self.direct),len(holes)))
            if holes:
                self.assertIn((a,b,x,y),holes)
                self.assertEqual(rr,min((u-v)**2+4*(s*s+t0*t0) for u,v,s,t0 in holes))
            else:
                self.assertEqual(rr,'')

    def test_hand_example(self):
        self.assertNotIn((3,5,2,2),self.direct)
        self.assertEqual(list(rows(8))[-1], (8,257,161,96,3,5,2,2,36,'2.000000'))

    def test_full_generated_list(self):
        self.assertEqual(heights(128),[1,2,4,5,8,16,25,32,64,125,128])
        for a,b,x,y in steps(128):
            self.assertEqual(x*x+y*y,a*b)
            self.assertIn(a+b,heights(128))

    def test_primitive_counts(self):
        # Count by the gcd of matrix coordinates, independently of Jacobi.
        counts = Counter(a+b for a,b,x,y in steps(625) if gcd(a,b,x,y)==1)
        self.assertEqual(counts,{1:2,2:4,5:8,25:40,125:200,625:1000})

    def test_remove_redundant_steps(self):
        g = [h for h in steps(64) if gcd(*h)==1]
        self.assertEqual(packed(64,g),packed(64))

    def test_published_csv(self):
        with Path(__file__).with_name('slices.csv').open(newline='') as f:
            data = list(csv.reader(f))
        self.assertEqual(tuple(data[0]),HEADER)
        self.assertEqual(data[1:],[list(map(str,row)) for row in rows(128)])


if __name__=='__main__':
    unittest.main()
