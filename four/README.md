# Final certificate for the four-part upper bound

This archive checks the final geometric decisions directly. Every source starts from a verified enclosing polytope and every terminal is measured from its own rational data. The result is the squared bound 1747701425327821 / 2000000000000000. Earlier research archives, stored branch scores, optimizer output and intermediate numerical thresholds are not inputs.

## Requirements and reproduction

Python 3.10 or later with assertions enabled. The native verifiers use a Linux C++17 compiler with GNU-style shared-library options and 128-bit integer support, tested with GCC. The all-Python verifier uses only the standard library and takes longer. From the archive root, change into `four/` before invoking the checker directly. Choose one engine per run.

```sh
cd four
python3 check_final.py --engine clip --jobs 4
```

The default `clip` engine intersects a sequence of halfspaces. For a second native algorithm, use `--engine triples` to enumerate triples of supporting planes. The driver compiles the chosen native engine locally. Use `--engine python` for a compiler-free run. Each engine reports an exact fraction.

## Comparing the two ways of using a trial cover

Add `--direct-trials` to any of the commands above to measure the trial cells at the five long-pair tests. Their coverage is checked before their diameters are scored. The remaining width and contact cuts and all other terminal covers are identical in the two runs. For two vertices whose integer grid floors are A and B, the checker bounds their squared distance by the sum of (|Aᵢ − Bᵢ| + 1)² over coordinates, divided by the squared grid scale. Taking the maximum over all 450 classes gives 4378649764636593 / 5000000000000000 in the direct run. Its square root rounds upwards to 0.93581. With the conditional replacements the upper bound is 0.9348.

## Certificate structure

`root.json.gz` is the universal enclosure tree. The verifier checks the support and contact implications and verifies that symmetry references resolve without a cycle. The 450 source classes have one file each under `cases/`. Depending on the case, the file contains a direct convex cover or a subtree of support splits, chord cuts, surface covers and local refinements. A surface cover colours the polytope vertices, places junctions on edges and faces and cones the boundary sectors to a common apex. The geometric rules also permit an outer polytope shared by several terminals. In five places a trial cover restricts the set further if a single cell contains a long pair.

Conditional nodes inherit their parent's halfspace assumptions. The compiler for the research pass eliminated 87,851 intermediate restrictions that merely discarded some assumptions. For the remaining 1,693 shared outer enclosures the verifier checks containment explicitly. The final traversal uses only the files in this archive.

The worked example command in the top-level README reads the same data and prints the nine-pair example and the four local bounds that determine the final maximum.
