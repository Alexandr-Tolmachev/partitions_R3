"""Recompute the finite and polyhedral examples discussed in Sections 2 and 3."""
from fractions import Fraction
from itertools import combinations
import json

import check_final as checker


def finite_example():
    data = json.loads((checker.HERE.parent / "witnesses/lower145.json").read_bytes())
    points = data["points"]
    colours = data["colouring_above"]
    critical = data["critical_squared"]
    equal = [(i, j) for i, j in combinations(range(len(points)), 2)
             if sum((a-b)**2 for a, b in zip(points[i], points[j])) == critical]
    assert equal == [(15, 138)]
    i, j = equal[0]
    assert colours[i] == colours[j] == 2  # The printed appendix starts numbering at one.
    print("PASS Figure 1: the only critical pair is (16, 139), both colour 3.")


def conditional_example():
    record = checker.unpack(checker.HERE / "cases/o1.0b.1b.2b.3b.4a.5a.6a.json.gz")
    node = record["proof"]["children"][1]
    bags = checker.groups(node["test"], 4)
    goal = node["pair_goal"]
    pairs = checker.bad(bags, goal)
    assert goal == 93479500 and len(pairs) == 9
    assert pairs[0] == (((-19601715, -19601715, -51108965),
                         (22710679, 48000000, -2214537)), 3546697)
    # Each exact coordinate is in the interval from its grid floor to the next grid point.
    (a, b), _ = pairs[0]
    distance_lower_squared = sum(max(0, abs(u - v) - 1)**2 for u, v in zip(a, b))
    assert Fraction(distance_lower_squared, checker.E.G**2) > Fraction("0.93546")**2
    assert Fraction("0.93546") > Fraction(goal, checker.E.G)
    uses = [0] * len(node["branches"])
    for endpoints, error in pairs:
        for i, branch in enumerate(node["branches"]):
            if all(any(checker.cap_bound(point, error, row[:3]) <= row[3]
                       for point in endpoints) for row in branch["cuts"]):
                uses[i] += 1
                break
        else:
            raise ValueError("No replacement for a candidate pair")
    assert sorted(uses) == [1]*7 + [2]
    print("PASS Figure 2: nine candidate pairs use eight replacement covers.")


def maximum_example():
    record = checker.unpack(checker.HERE / "cases/o4.0b.1b.2b.3b.4a.5b.6b.json.gz")
    # Child indices follow the restrictions in this particular stored proof.
    node = record["proof"]["children"][1]
    for _ in range(11):
        node = node["children"][0]
    node = node["proof"]
    for _ in range(3):
        node = node["children"][1]
    bags = checker.groups(node, 4)
    squared = [max(sum((abs(a-b)+1)**2 for a,b in zip(u,v)) for u,v in combinations(bag,2))
               for bag in bags]
    assert squared == [8738507126639105, 8737701403844274, 8737018129496818, 8737833208330485]
    q = Fraction(max(squared), checker.E.G**2)
    assert q == Fraction(1747701425327821, 2000000000000000) < Fraction("0.9348")**2
    print("PASS Section 3: four squared bounds on the grid:", *squared)
    print("PASS maximum example:", q)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    finite_example()
    conditional_example()
    maximum_example()
