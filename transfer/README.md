# Common enclosures for diameter partitions

The manuscript gives the geometric proof. This directory verifies the common enclosures and the partitions for each cell count. The sibling directory `../four/` contains the four-part conditional certificate.

## Exact verification

Python 3.10 or later, standard library only. Run with assertions enabled, from this directory. The programs require no network access.

```sh
python3 example_four.py
python3 affine.py
python3 atlas/check_atlas.py 4 9 11 12 --jobs 2
```

The first command verifies the four small integer affine functions in a small rational enclosure. The second verifies one-enclosure score files. The third proves the eight sign cases reduce to the same eleven enclosures and verifies the covers for the requested part counts. At nine parts it verifies the inherited convex hulls including coverage. At four, eleven and twelve parts, the affine maximum rule supplies coverage automatically.

The certified diameter bounds on the eleven enclosures, rounded upwards as in the paper, are 0.96462 for four parts, 0.73081 for nine, 0.6625 for eleven, and 0.62839 for twelve.

## Fit a partition for another part count

To fit a separate set of scores, the optional search needs NumPy, SciPy and a Linux C++17 compiler available as `c++` (or set `CXX`). The versions used here are in `requirements-search.txt`. Example from this directory:

```sh
python3 -m pip install -r requirements-search.txt
OPENBLAS_NUM_THREADS=1 python3 search/find_scores.py 14 trial14.json --starts 2 --steps 40
python3 atlas/check_atlas.py --certificate trial14.json --jobs 2
```

The output path must be fresh. The optional search starts from random sites and makes local numerical improvements. Its output includes the rational squared result. The independent verification command does not use the compiler or the optimizer. Individual runs can give weaker bounds than reusing a successful lower-part-count diagram. The published numerical bounds depend only on the supplied certificates.

## Files

* `affine.py` enumerates intersections of three rational planes in homogeneous coordinates and compares squared distances. Every input polytope here is bounded.
* `atlas/branches.json` contains the two refinements to the eight sign classes. `atlas/body/` holds the eleven exact target descriptions and the nine-part hull covers. `atlas/scores/` holds the fitted integer affine coefficients for the other tested counts.
* `search/draw_sections.py` recreates the common-enclosure figure with NumPy and Matplotlib. The manuscript source archive includes the finished figures.
