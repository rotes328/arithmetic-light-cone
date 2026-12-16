"""Cross-check the trace-shell generator and mean support calculation."""
import csv
import math
from pathlib import Path
import unittest

import numpy as np
from scipy.spatial import cKDTree

import angular
from check import steps


def octants(limit):
    points = np.array([[0, 0, 1]], dtype=np.int64)
    for k in range(1, limit + 1):
        points = angular.next_octant(points)
        yield 5**k, points


def fibonacci_estimate(points, m, n=262144):
    """Direct equal-weight nearest-distance quadrature, no hull or edge angles."""
    i = np.arange(n)
    z = 1 - (2*i + 1) / n
    phase = (math.pi * (3 - math.sqrt(5))) * i
    r = np.sqrt(1 - z*z)
    query = np.column_stack((r*np.cos(phase), r*np.sin(phase), z))
    # By reflection symmetry a nearest site to a nonnegative vector can
    # always be taken in the nonnegative octant.
    dist, _ = cKDTree(points / m).query(np.abs(query))
    return 0.5 * m * np.mean(dist * dist)


class TestAngular(unittest.TestCase):
    def test_against_gaussian_pairs(self):
        for m, points in octants(4):
            direct = {(abs(2*x), abs(2*y), abs(a-b))
                      for a, b, x, y in steps(m) if a+b == m}
            self.assertEqual(set(map(tuple, points)), direct)
            self.assertEqual(angular.check_octant(points, m), 2*m)

    def test_hand_computed_first_shell(self):
        # Two poles and two rings of four points at heights +/-3/5.
        # Edge classes are pole-to-ring, ring, and vertical, respectively.
        edge_sum = (8 * math.sqrt(0.8) * math.acos(2/3)
                    + 8 * math.sqrt(1.28) * math.acos(1/math.sqrt(3))
                    + 4 * 1.2 * (math.pi/2))
        exact = 5 * (1 - edge_sum / (8*math.pi))
        m, points = next(octants(1))
        self.assertAlmostEqual(angular.support_deficit(points, m), exact, places=12)

    def test_against_unreduced_hulls(self):
        for m, points in octants(6):
            reduced = angular.support_deficit(points, m)
            full = angular.support_deficit(points, m, reduced=False)
            self.assertAlmostEqual(reduced, full, delta=1e-9)

    def test_against_direct_spherical_quadrature(self):
        for m, points in octants(5):
            computed = angular.support_deficit(points, m)
            estimate = fibonacci_estimate(points, m)
            self.assertAlmostEqual(computed, estimate, delta=0.002)

    def test_csv(self):
        with Path(__file__).with_name('angles.csv').open(newline='') as handle:
            reader = csv.reader(handle)
            self.assertEqual(tuple(next(reader)), angular.HEADER)
            data = list(reader)
        self.assertGreaterEqual(len(data), 8)
        series = []
        for k, record in enumerate(data, start=1):
            self.assertEqual(tuple(map(int, record[:3])), (k, 5**k, 2 * 5**k))
            series.append(float(record[3]))
            self.assertGreaterEqual(series[-1], 0.5)
            self.assertAlmostEqual(float(record[4]), math.fsum(series)/k, delta=1.1e-8)
        # Quick regression check. A complete rerun requires more memory.
        for saved, fresh in zip(data, angular.rows(6)):
            self.assertAlmostEqual(float(saved[3]), float(fresh[3]), delta=2e-8)


if __name__ == '__main__':
    unittest.main()
