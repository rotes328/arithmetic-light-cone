"""Compute the spherical mean support deficit of the trace-5**k directions.

Run python3 angular.py --max-k 9 > angles-local.csv. Requires NumPy and SciPy.
Generation uses integers. Integration uses floating-point convex hulls.
The final column is a running arithmetic mean over k = 1, ..., K.
"""
import argparse
import csv
import math
import sys

import numpy as np
from scipy.spatial import ConvexHull


def next_octant(previous):
    """Trace m to 5m using the six LPS rotations, keeping absolute coordinates.

    Rows are unnormalized vectors of length m. Each output row has length 5m.
    The rotations permute under conjugation by coordinate sign changes. The
    images are permitted by the Gaussian quaternion formula. We check the
    orbit count later to certify completeness at the requested finite scales.
    """
    block = np.empty((6, len(previous), 3), dtype=np.int64)
    for i in range(3):
        j, h = (i + 1) % 3, (i + 2) % 3
        for sign in (1, -1):
            out = block[2 * i + (sign == -1)]
            out[:, i] = 5 * previous[:, i]
            out[:, j] = -3 * previous[:, j] - sign * 4 * previous[:, h]
            out[:, h] = sign * 4 * previous[:, j] - 3 * previous[:, h]
    np.abs(block, out=block)
    return np.unique(block.reshape(-1, 3), axis=0)


def check_octant(points, m):
    """Check the norm, parity and number of distinct signed directions."""
    if not np.all(np.einsum("ij,ij->i", points, points) == m * m):
        raise ArithmeticError("a numerator has the wrong length")
    if np.any(points < 0) or np.any(points[:, :2] % 2):
        raise ArithmeticError("unexpected sign or parity")
    count = int(np.sum(1 << np.count_nonzero(points, axis=1)))
    if count != 2 * m:
        raise ArithmeticError(f"expected {2*m} directions, got {count}")
    return count


def edge_weights(a, b):
    """Multiplicity for one representative per sign orbit of genuine edges.

    Include pairs with both ends nonnegative and pairs reflected across a
    single coordinate plane from a nonnegative end. All other weights vanish.
    See ANGLES.md for the normal-cone argument.
    """
    pos_a = np.all(a >= 0, axis=1)
    pos_b = np.all(b >= 0, axis=1)
    interior = pos_a & pos_b
    mirrored = (pos_a ^ pos_b) & np.all(np.abs(a) == np.abs(b), axis=1)
    # Coordinates with zero midpoint are fixed by reflection as unordered pairs.
    return (interior | mirrored) * (1 << np.count_nonzero(a + b, axis=1))


def support_deficit(points, m, *, reduced=True):
    """m times (1 - mean support), using exterior angles in radians.

    Input: distinct first-octant integer numerators of length m, m >= 5.
    Set reduced=False to use every edge of the entire signed hull directly.
    """
    check_octant(points, m)
    if reduced:
        images = [points]
        for axis in range(3):
            image = points[points[:, axis] > 0].copy()
            image[:, axis] *= -1
            images.append(image)
        signed = np.concatenate(images)
    else:
        signed = points
        for axis in range(3):
            image = signed[signed[:, axis] > 0].copy()
            image[:, axis] *= -1
            signed = np.concatenate((signed, image))
    # Scaling by m is postponed until edge lengths are computed.
    hull = ConvexHull(signed)
    if len(hull.vertices) != len(signed):
        raise ArithmeticError("Qhull omitted at least one direction")
    normals = hull.equations[:, :3]
    totals = []
    # Across slot j the opposite triangle shares vertices j+1 and j+2.
    # Count the edge once, cutting large arrays into chunks for peak memory.
    for start in range(0, len(hull.simplices), 65536):
        stop = min(start + 65536, len(hull.simplices))
        for j in range(3):
            indices = np.arange(start, stop)
            neighbors = hull.neighbors[start:stop, j]
            take = indices < neighbors
            ix, iy = indices[take], neighbors[take]
            a = signed[hull.simplices[ix, (j + 1) % 3]]
            b = signed[hull.simplices[ix, (j + 2) % 3]]
            if reduced:
                weights = edge_weights(a, b)
                keep = weights > 0
                a, b = a[keep], b[keep]
                ix, iy = ix[keep], iy[keep]
                weights = weights[keep]
            else:
                weights = 1
            lengths = np.linalg.norm(a - b, axis=1) / m
            n, v = normals[ix], normals[iy]
            angles = np.arctan2(np.linalg.norm(np.cross(n, v), axis=1),
                                np.einsum("ij,ij->i", n, v))
            # Qhull triangulates polygonal faces. Coplanar diagonals have
            # zero exterior angle up to floating-point roundoff.
            totals.append(math.fsum(weights * lengths * angles))
    return m * (1 - math.fsum(totals) / (8 * math.pi))


def rows(max_k):
    points = np.array([[0, 0, 1]], dtype=np.int64)
    values = []
    for k in range(1, max_k + 1):
        m = 5**k
        points = next_octant(points)
        value = support_deficit(points, m)
        values.append(value)
        yield k, m, 2 * m, f"{value:.8f}", f"{math.fsum(values)/k:.8f}"


HEADER = ("k", "m", "directions", "A_k", "mean_A_through_k")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-k", type=int, choices=range(1, 10), default=8)
    arguments = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for row in rows(arguments.max_k):
        writer.writerow(row)
        sys.stdout.flush()
