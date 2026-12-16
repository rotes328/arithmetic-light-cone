# Directional means

For $m=5^k$, the site set $F_m$ contains every unit direction of an allowed step of trace exactly $m$, including directions obtained by scaling a smaller column. The four additional horizontal axes are excluded. The calculation uses spherical probability measure $\sigma$ and Euclidean chord distance. It estimates

$$
A_k = m \int_{S^2}\big(1-\max_{p\in F_m}p\cdot e\big)\,d\sigma(e)
=\frac{m}{2}\int_{S^2}\operatorname{dist}(e,F_m)^2\,d\sigma(e).
$$

The last column of [angles.csv](angles.csv) is the arithmetic mean of $A_1,\ldots,A_k$. A finite set of values cannot settle an asymptotic bound.

## Run the calculation

[angular.py](angular.py) uses NumPy and SciPy. The archived run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Generating all nine rows took about 33 seconds and 1.54 GiB of peak resident memory on the test machine. The default limit is eight for a smaller run.

~~~sh
python3 angular.py --max-k 9 > angles-local.csv
python3 -m unittest -v test_angular
~~~

The numerator coordinates and sign counts are integers. The hull and trigonometric functions use double precision. The displayed decimals facilitate comparison across implementations. They are not certified error bounds. The subtraction of the mean support from one loses accuracy as $m$ grows. Small discrepancies across systems are possible.

## Construct the sites

Start with the two poles at trace one. In cyclic coordinates the six rotations of Lubotzky, Phillips and Sarnak send $(x,y,z)$ to

$$
(5x,-3y\mp4z,\pm4y-3z)/5.
$$

Use cyclic permutations to choose the fixed axis. These are rotations of cosine $-3/5$ and sine $\pm4/5$. Their quaternion numerators have squared norm five. The Gaussian column construction in the paper shows that the images of allowed sites are allowed at five times the trace. See [Lubotzky, Phillips and Sarnak, 1987, §2](https://doi.org/10.1002/cpa.3160400402).

Independent sign changes permute this rotation family by conjugation. They also preserve $F_m$. We keep distinct absolute numerator triples and check their lengths, parity and total sign count. A triple with $r$ nonzero coordinates represents $2^r$ sites. The sum must equal $2m$, the full cardinality obtained in the paper by counting primitive columns. This checks completeness at each computed scale.

## Integrate the support function

Let $P$ be the convex hull of the unit sites. For an edge joining $p$ to $q$, let $\theta_{pq}$ be the angle in radians between the two outward face normals. Then

$$
\int_{S^2}\max_{p\in F_m} p\cdot e\,d\sigma(e)
=\frac{1}{8\pi}\sum_{\{p,q\}\text{ edge of }P}\|p-q\|\,\theta_{pq}.
$$

The mean-width identity is recorded by [Akopyan, Edelsbrunner and Nikitenko, p. 338](https://doi.org/10.1080/10586458.2021.1980459). To verify the factor, integrate $f_p(e)=p\cdot e$ over its spherical Voronoi cell, where $p$ maximizes support. For ordinary area measure, the spherical Laplacian satisfies $\Delta f_p=-2f_p$. On the boundary shared with $q$, the outward unit conormal is $(q-p)/\|q-p\|$, so the conormal derivative is $-\|p-q\|/2$. The boundary arc has length $\theta_{pq}$ because it is the unit section of the normal cone at the edge. The divergence theorem counts each boundary twice when summed over all cells. Dividing by $4\pi$ gives the formula.

SciPy's ConvexHull triangulates faces. A diagonal drawn inside a flat face has zero exterior angle in exact arithmetic. The implementation uses the two-argument arctangent of the cross-product norm and the dot product to evaluate angles near zero. It accumulates contributions with Python's math.fsum.

## Reduce the hull by reflection

The reduced hull keeps all nonnegative sites and their reflections in each single coordinate plane. Its size is about half the complete signed set. The edge sum uses the following facts.

1. If a normal exposes an edge of the full hull, the sign of each nonzero normal coordinate must agree with every nonzero endpoint coordinate on that axis. Otherwise reflecting the endpoint increases support. For a normal exposing just that edge, a zero normal coordinate lets us reflect an endpoint into the same edge. Since each site is a vertex, this either fixes the endpoint or exchanges the two.
2. Hence every edge orbit has one representative whose endpoints are both nonnegative, or whose endpoints are a nonnegative site and its reflection across one coordinate plane. Each has $2^r$ images, where $r$ counts the nonzero midpoint coordinates. A reflection across a zero midpoint coordinate fixes the unordered edge.
3. For each candidate pair in the reduced hull, its common supporting normals are the same as in the full hull. For two distinct nonnegative unit endpoints, comparing each to its single reflections forces nonnegative normal coordinates wherever either endpoint is positive. At most one coordinate can vanish at both endpoints. A maximizing site for any such normal can therefore be chosen with at most one negative coordinate, so the reduced hull attains the full support. For a reflected pair the normal vanishes on the reflected coordinate. The same argument applies to the remaining coordinates. The only exception would be an antipodal pair on an axis, which cannot be an edge since the reduced hull contains the origin in its interior. This follows already from the poles and the sites at height $3/5$ on both sides of each horizontal axis.

Thus the positive exterior angles and lengths of the selected representatives are unchanged, and multiplying by the orbit sizes recovers the full edge sum. Setting reduced=False in support_deficit evaluates the complete hull instead.

## Independent checks

[test_angular.py](test_angular.py) checks the first four site sets against direct Gaussian pairs from [check.py](check.py). It evaluates the first shell by hand, compares the reduced and full hull formulas through scale six, verifies the CSV prefix, and uses direct nearest-site quadrature through scale five. The quadrature samples 262,144 deterministic points on a Fibonacci spiral and makes no use of hull angles. Agreement offers a numerical check only.

