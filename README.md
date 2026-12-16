# Which points can lightlike steps reach?

**Mike Rotella · Exploratory mathematics · 16 December 2026**

Take a step at the speed of light. Take a second step in a different direction. Their sum ends inside the light cone. If the individual steps obey an arithmetic rule, which lattice points inside the cone can you reach **exactly**?

At time six the point $(4,4,0)$ lies inside the ball of radius six, yet every allowed path satisfies $|X|+|Y|\le 6$ at that time. This is a *hole*. The first page of the illustrated companion shows all four holes in that planar slice.

| Start here | What it covers |
| --- | --- |
| [Geometry and literature review](context-and-symmetry.pdf) | A worked example, an observer change that breaks reachability, a proposed classification of additive symmetries and a review of prior work |
| [Technical note](restricted-traces.pdf) | Proposed bounds, proof details, numerical checks and the remaining logarithm |
| [Computing the angular means](ANGLES.md) | How the directions are generated, how the integral is evaluated and which calculations cross-check it |

## The counting question

A Gaussian integer is a complex number with integer real and imaginary parts. Each move is a matrix $ww^*$ for a column $w$ of two Gaussian integers, where the star means conjugate transpose. Its trace must be one, a power of two or a power of five. Moves can repeat. Their total trace $T$ can be any nonnegative integer.

The candidates are positive semidefinite matrices

$$
H = \begin{pmatrix} A & x+iy \\ x-iy & B \end{pmatrix},
\qquad A+B=T,\qquad A,B,x,y\in\mathbb Z .
$$

The spatial vector is $(2x,2y,A-B)$. Its length is at most $T$. Let $N(T)$ count candidates that cannot be written as a sum of permitted moves, including holes on the boundary. The technical note gives arguments for the following bounds, subject to independent review.

$$
cT^2\log T\le N(T)\le CT^2(\log T)^2
$$

Here $c,C$ are positive constants and $T$ is sufficiently large. **Can the upper bound be improved to $O(T^2\log T)$?** This question remains unresolved in this work.

## Why look only at powers of five?

Take $T=125=(1000)_5$ and suppose $x$ and $y$ are both odd. Every allowed odd-trace step contributes an even amount to each of $x,y$. After replacing redundant steps by repetitions, a representation needs at least one real and one imaginary trace-two step. Remove those two steps and the remaining trace is

$$
125-4=121=(441)_5 .
$$

Borrowing has turned a single nonzero digit into a contribution at every smaller scale. Section 7 uses this observation to obtain a lower bound. Section 6 works in the other direction by choosing successive steps to correct the sideways error.

For a uniformly random direction on the sphere, let $A_k$ be $5^k/2$ times the mean squared straight-line distance to the nearest unit direction available at trace $5^k$. The proposed reduction says that **each of the following would imply the other two**.

- $N(T)=O(T^2\log T)$ for all sufficiently large integer traces.
- $N(5^K)=O(K\,5^{2K})$ as $K$ grows.
- The running means $(A_1+\cdots+A_K)/K$ stay bounded.

The running mean through nine scales is approximately 0.891153. That finite calculation cannot establish boundedness. Section 9 explains why controlling every direction uniformly would ask for too much. Reviewers interested in the equivalence should start with Sections 5–7.

## Reproduce the checks

The exact counting program and its tests use only the Python standard library. [slices.csv](slices.csv) gives all traces through 128. The counts and squared radii are exact. The displayed depths are rounded.

~~~sh
python3 -m unittest -v test_check test_reductions
python3 check.py --limit 128 > slices-local.csv
diff -u slices.csv slices-local.csv
~~~

For all 17 tests and the floating-point calculation in [angles.csv](angles.csv), use NumPy and SciPy. The archived run used Python 3.12.16 and the versions in [requirements.txt](requirements.txt). The ninth scale used about 1.54 GiB of memory. For a smaller run, replace 9 with 6.

~~~sh
python3 -m pip install -r requirements.txt
python3 -m unittest -v
python3 angular.py --max-k 9 > angles-local.csv
~~~

The tests compare the exact algorithm with a separate breadth-first enumeration through trace 20. They also check the parity argument on finite examples and compare the angular method against full convex hulls and numerical quadrature. Floating-point results may vary slightly across systems.

Both papers include their sources. Run each command twice with a standard TeX installation.

~~~sh
pdflatex restricted-traces.tex
pdflatex context-and-symmetry.tex
~~~

The vector illustration [section6.pdf](section6.pdf) is included. Regenerating it with [figure.py](figure.py) requires ReportLab and DejaVu Sans. Set `DEJAVU_DIR` to the font directory if it differs from `/usr/share/fonts/truetype/dejavu`.

## Credit and limitations

Mike Rotella initiated the investigation, posed the motivating question about arithmetic and causality, and set its scope. OpenAI’s ChatGPT proposed the specific model, developed the mathematical arguments, wrote the code, conducted the literature search and drafted the documents. Mike Rotella has not independently verified the proofs. The work has received no independent human proof check or peer review. **No claim of originality or priority is made.**

The technical note credits the rotation estimates and polynomial methods of Lubotzky, Phillips and Sarnak, covering arguments of Parzanchevski and Sarnak, and vector-partition methods of Bárány, Bureaux and Lund. It discusses earlier semigroup results of Kaveh and Khovanskii and cites the mean-width formula recorded by Akopyan, Edelsbrunner and Nikitenko. The companion gives a targeted literature review. Other relevant work may exist under different terminology.

Arithmetic tensor geometry motivated the initial discussion. No theorem from it enters these arguments. The restriction on trace singles out a preferred clock. The model makes no claim about real photons, quantum dynamics or gravity.

## Sharing

This work is shared in the spirit of open mathematical inquiry. Readers are encouraged to reproduce, challenge, correct, extend, or discard any of the arguments presented here. No claim of mathematical priority is made.
