# Partitioning Three-Dimensional Sets into Four Parts of Smaller Diameter

[Read the paper (PDF)](paper.pdf) by Alexander Tolmachev.

## Main results

For a set of diameter one in $\mathbb{R}^3$, how small can we guarantee the diameter of each of its $k$ parts to be? Write $d_{3,k}$ for the infimum of all such guarantees. For four parts, Theorem 1 gives

$$
0.89053 < d_{3,4} < 0.9348.
$$

A 145-point set gives the lower bound. For the upper bound, the proof uses the position of the set inside an enclosing polyhedron to choose a four-part cover. Together the two bounds narrow the previously known interval by about 42%. A separate 66-point example already requires a larger part diameter than the ball does.

### Five to twelve parts

Theorem 2 gives the following upper bounds. The last column shows how much of the gap between the earlier upper bound and the known lower bound is closed (Table 1 of the paper).

| Parts | Known lower bound | Earlier upper bound | Upper bound in this paper | Gap reduction |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 0.86602 | 0.9425 | **0.91023** | 42.2% |
| 6 | 0.81649 | 0.9425 | **0.82843** | 90.5% |
| 7 | 0.7071 | 0.9425 | **0.78632** | 66.3% |
| 8 | 0.7071 | 0.86603 | **0.75309** | 71.1% |
| 9 | 0.62853 | 0.86603 | **0.73081** | 56.9% |
| 10 | 0.6 | 0.86603 | **0.68013** | 69.9% |
| 11 | 0.57495 | 0.86603 | **0.6625** | 69.9% |
| 12 | 0.55277 | 0.70711 | **0.62839** | 51.0% |

The same family of eleven enclosing polyhedra also shows that four closed balls of radius **0.49938** suffice to cover every set of diameter one in three-dimensional Euclidean space.

## First run

With Git and Python 3.10 or later installed, clone the repository and run the sample check:

```sh
git clone https://github.com/Alexandr-Tolmachev/partitions_R3.git
cd partitions_R3
python3 verify.py sample
```

On Windows, use `py -3` in place of `python3` if that is how Python is installed. The check runs offline with the standard library. It ends with `PASS sample` and exit status 0. It took about one second on our Linux test machine.

The sample checks the checksums in `SHA256SUMS`, all three finite lower-bound examples, and the 36-point obstruction in the enclosure O₂. For Figure 1 it identifies the critical pair (points 16 and 139). For Figure 2 it finds nine candidate pairs and eight replacement covers in one branch. It also reproduces the local calculation at the terminal giving the largest squared upper bound. The universal claim requires checking every class.

## Check the theorems

For the **main result alone**, run `python3 verify.py quick` for the lower bound and `python3 verify.py four --jobs 4` for the upper bound. The second command checks the root and all 450 classes. It reports the exact squared bound

```text
PASS 450 classes. Exact squared diameter bound 1747701425327821/2000000000000000
```

This fraction is strictly below `0.9348²`. A successful run ends with `PASS four`.

For **all results in the paper**, including the comparison of the two upper-bound constructions, Table 1 and the four-ball corollary, run

```sh
python3 verify.py all --jobs 4
```

The last line is `PASS all` with exit status 0. The first 450-class traversal uses the conditional replacements. The second measures the original trial cells in the same classes. Later stages print progress for the five additional part counts. To check one row of the table, see the commands below.

The default four-part checker needs Linux, a writable extracted directory and a C++17 compiler with GNU-style shared-library options and 128-bit integer support. The driver invokes `c++` on the included source. Set `CXX` to an alternative compiler executable if needed. The reference run used Linux, Python 3.12 and GCC 14. With four workers, the main upper-bound check took 3 min 9 s and the complete replay took 9 min 43 s, including local compilation. For a compiler-free run, including on macOS or Windows, select the standard-library Python engine:

```sh
python3 verify.py all --engine python --jobs 2
```

Use a regular Python interpreter with assertions enabled. One worker suffices. The compiler-free four-part check takes longer. Verification installs no packages and requires no network access. The optional numerical searches and figure scripts are documented below.

## From a claim to its certificate

| Manuscript result | Command after `python3 verify.py` | Input and expected result |
|---|---|---|
| Section 2 and Appendix B. Exact finite optima | `quick` | Integer coordinates in `witnesses/`. At the critical distance the graph of pairs at least that far apart has no four-colouring. The graph of strictly longer pairs has one. Checked for 145, 90 and 66 points. |
| Section 2. Number of points needed to exceed the ball | `quick` | The 66-point optimum exceeds the ball threshold. All 66 single deletions fall below the threshold after rescaling each remaining set. A supplied four-colouring of Voronov's 101 published points gives a smaller ratio than the 90-point optimum. |
| Section 3 and Appendix A. Universal four-part bound | `four --jobs 4` | `four/root.json.gz` and 450 compressed case files. The maximum squared bound is **1747701425327821 / 2000000000000000**, strictly less than the square of 0.9348. |
| Section 3. Covering the whole enclosure O₂ | `examples` | `four/o2-witness.json` contains 36 points. Their optimal four-part diameter in the enclosure coordinates is √899169 / 1000, greater than 0.94824. |
| Section 3. Effect of the five long-pair tests | `position --jobs 4` | Replays all 450 classes twice, with the same cuts and trial cells. Scoring the trial covers directly gives 0.93581, and using their conditional replacements gives 0.9348 (upper bounds rounded upwards). Also checks the 36 points. |
| Section 4. Shared enclosures | `transfer --jobs 4` | `transfer/atlas/`. The eight initial sign classes reduce to eleven enclosures. The bounds for 9, 11 and 12 parts round upwards to 0.73081, 0.6625 and 0.62839. Four affine cells give the comparison value 0.96462. |
| Section 4. Remaining rows of Table 1 | `other --jobs 4` | `other/k*/`. At 5, 6, 7, 8 and 10 parts the five trees have 285, 480, 498, 480 and 12 distinct terminal covers. The bounds round upwards to 0.91023, 0.82843, 0.78632, 0.75309 and 0.68013. |
| Section 4. Covering by four balls | `balls` | Four centres for each of the eleven enclosures. Two exact calculations give the same maximum squared radius, strictly below `0.49938²`. |

For a single row, for example seven parts, use `python3 verify.py other --parts 7 --jobs 4`. For an alternative native vertex algorithm use `python3 verify.py four --engine triples --jobs 4`. It enumerates intersections of triples of planes. The default native engine clips by successive halfspaces.

## Reading the evidence

**A finite witness.** In `witnesses/lower145.json`, `points` are integer triples, `diameter_squared` is the maximum squared distance D and `critical_squared` is L. Dividing coordinates by the square root of D gives the unit-diameter example. Indices and colours in JSON start at zero. Appendix B starts both at one. Thus indices 15 and 138 are the two points in Figure 1. The edge between them disappears when the distance test changes from “at least” to “strictly greater”. The tree in `refutation` covers every available colour at each branch. The array `colouring_above` gives a colouring when the critical edge is removed. Together the two checks prove that the *optimum* squared ratio is L/D. The proof replay is in `finite_checker.py`; the second colouring search is in `independent_lower.py`.

**Why the position of the input matters.** The 36 points have coordinates on a grid with denominator 1000. Their squared diameter is 1523955 / 1000000, so they cannot all belong to an input of diameter one. The checker verifies membership in the 19 defining halfspaces of the actual enclosure O₂ and runs both four-colouring tests at squared distance 899169 / 1000000. Every four-part cover of the whole enclosure must cover those points. Refining the enclosure using what is known about the input can therefore improve on every fixed partition of O₂. Run `python3 check_o2.py` for this example alone.

The long-pair comparison uses the same certified tree twice. The direct calculation measures each original trial cell at the five tests and stops that branch there. The conditional calculation verifies every replacement used for a possible violating pair. Both take the maximum over all classes. For an isolated replay of the direct calculation, run `python3 four/check_final.py --direct-trials --jobs 4`. Its exact squared maximum is 4378649764636593 / 5000000000000000. The comparison measures the effect of this choice on the supplied certificate.

**An upper-bound case.** Start at `four/root.json.gz`. Width alternatives, contact restrictions and checked symmetries account for every admissible input. At a direct terminal the checker verifies coverage and bounds every cell diameter. At a conditional terminal it also enumerates the possible long pairs and verifies the replacement enclosures. Each replacement covers the whole input with four parts. The largest certified value over the 450 classes gives the universal bound. The `examples` command illustrates two particular cases. The `four` command proves coverage of the entire tree. The geometry, exact comparison rules and outward rounding are described in Section 3, Appendix A and `four/README.md`.

**Additional part counts.** The eleven shared enclosures and the affine maximum rule are described in `transfer/README.md`. The other trees list all applicable cuts and terminal covers for their own part count. For the five additional trees the checker stores a rational vertex as `(X,Y,Z,W)` with `W > 0`. It tests which side of a plane the vertex lies on by comparing the integers `aX + bY + cZ` and `dW`. The diameter checks compare rational squared distances before any rounding.

**Four closed balls.** Run `python3 verify.py balls` for this corollary alone. In `four-balls/centres.json`, divide each integer triple by `scale` (10 million) to recover a centre in the coordinate system of its enclosure. The first check verifies the 128 initial sign choices and the reductions to the eleven enclosures. It intersects each enclosure with the three nearest-centre inequalities for each of its four centres and computes the largest squared distance from a cell vertex to that centre. The second check uses the same enclosure data and centres. It enumerates intersections of the enclosure planes and all six bisectors by a separate determinant calculation and measures the squared distance to the nearest centre. Both checks use only the Python standard library and must return the exact fraction

    1422762168654248965229265501 / 5705400262810000000000000000

The centre search alternated between fitting a minimum enclosing ball to each trial cell and reassigning points to their nearest centres. Perturbing trial centres supplied further starting positions. Only the rational centre lists enter the proof.

## How the constructions were found

The lower search uses a colouring refutation to split vertices, retaining one earlier neighbour for each excluded colour on a branch. Copies can move separately. The fitting step increases the length of the shortest retained edge relative to the configuration diameter. In the upper search a colouring and shared junctions define trial cells. Moving the junctions can improve a cover until fixed same-colour vertices become an obstruction. The long-pair argument in Section 3 allows a different partition whenever the input actually occupies two distant positions in one cell. The shipped certificates record the successful choices, so reproducing the theorems requires no random seeds or numerical optimization.

For the optional search example below, we used Python 3.12 and a Linux C++17 compiler. Install the pinned numerical dependencies into a virtual environment. The commands below use fresh output names. The split writes a graph and positions. The final command tries a numerical improvement and writes the result only if it finds one.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-search.txt
c++ -O3 -std=c++17 -fPIC -shared lower-search/colour.cpp -o lower-search/colour.so
python lower-search/lift.py witnesses/lower145.json split-trial.json --seed 21
python lower-search/search.py trial-four.json --start witnesses/lower145.json --iterations 1 --seed 704
```

These experiments start from a supplied witness. They need no part of the proof replay and do not reconstruct the historical search run. A separate upper-bound example for fitting affine partitions is in `transfer/README.md`.

## Regenerate the figures

The LaTeX archive includes the finished figures. To redraw them, use a separate Python 3.12 environment. The following commands, run from the verification root, reproduce the figures with the package versions we tested.

```sh
python3 -m pip install -r requirements-search.txt matplotlib==3.10.8
mkdir -p figures-output
python3 figures/witnesses.py figures-output/finite-witnesses.pdf
python3 figures/long_pair.py . figures-output
python3 transfer/search/draw_sections.py
```

Figure 2 produces two PDFs in `figures-output/`, one for each panel. The last command writes Figure 3 to `transfer/common-sections.pdf`. Plotting uses floating-point coordinates only for display.

## If a check fails

* If the interpreter reports disabled assertions, clear `PYTHONOPTIMIZE` and run Python without `-O` or `-OO`.
* If compilation fails, use the pure Python command above or select a suitable `CXX`. Extract the archive before running the native checker.
* For a checksum failure, extract a fresh copy. The manifest covers every distributed file except itself. Local outputs are ignored.
* For a geometry or colouring failure, rerun the named stage with `--jobs 1` to obtain the case and traceback. A nonzero exit status means verification did not finish successfully.
