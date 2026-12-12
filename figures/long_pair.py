"""Rebuild the two planar panels of Figure 2 from the four-part certificate."""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon
import numpy as np
from scipy.spatial import ConvexHull


def find_trial(node):
    if isinstance(node, dict):
        if "pair_goal" in node:
            return node
        children = node.values()
    elif isinstance(node, list):
        children = node
    else:
        return None
    for child in children:
        result = find_trial(child)
        if result is not None:
            return result
    return None


def clip(poly, normal, bound):
    """Clip a plane polygon to a closed halfplane."""
    vertices = []
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
        da, db = a @ normal - bound, b @ normal - bound
        if da <= 1e-12:
            vertices.append(a)
        if (da < 0 < db) or (db < 0 < da):
            vertices.append(a + (b - a) * da / (da - db))
    return np.array(vertices)


def section(planes, origin, basis):
    poly = np.array([[-2., -2.], [2., -2.], [2., 2.], [-2., 2.]])
    for normal, offset in planes:
        if len(poly) == 0:
            break
        poly = clip(poly, normal @ basis, offset - normal @ origin)
    return poly


def add_polygon(ax, points, **style):
    if len(points) > 2:
        patch = Polygon(points, closed=True, **style)
        ax.add_patch(patch)
        return patch


def load_geometry(repo):
    sys.path.insert(0, str(repo.resolve() / "four"))
    import check_final as checker

    key = "o1.0b.1b.2b.3b.4a.5a.6a"
    trial = find_trial(checker.unpack(checker.HERE / "cases" / (key + ".json.gz")))
    bags = checker.groups(trial["test"], 4)
    pairs = checker.bad(bags, trial["pair_goal"])
    (a_int, b_int), rho = pairs[0]
    assert len(pairs) == 9 and len(trial["branches"]) == 8
    assert a_int == (-19601715, -19601715, -51108965)
    assert b_int == (22710679, 48000000, -2214537) and rho == 3546697
    a, b = np.array(a_int) / checker.E.G, np.array(b_int) / checker.E.G
    radius = 1 + rho / checker.E.G

    origin = (a + b) / 2
    axis = (b - a) / np.linalg.norm(b - a)
    vertical = -origin + axis * (origin @ axis)
    vertical /= np.linalg.norm(vertical)
    basis = np.column_stack((axis, np.cos(.2)*vertical + np.sin(.2)*np.cross(axis, vertical)))
    marks = [(a - origin) @ basis, (b - origin) @ basis]

    planes = [(row[:3], row[3]/checker.E.S) for row in np.array(trial["test"]["rows"], float)]
    outline = section(planes, origin, basis)
    return radius, origin, basis, marks, outline, bags, checker.E.G

NAVY, TEAL, AMBER = "#213b46", "#187282", "#a86029"
PDF_INFO = {"Title": "Plane section of the long-pair enclosure", "Author": "",
            "Creator": "", "CreationDate": None, "ModDate": None}


def plot_panel(size, xlim, ylim):
    fig = plt.figure(figsize=size)
    ax = fig.add_axes((0, 0, 1, 1), aspect="equal")
    ax.set(xlim=xlim, ylim=ylim)
    ax.axis("off")
    return fig, ax


def save(fig, destination):
    fig.savefig(destination, metadata=PDF_INFO, dpi=420,
                facecolor="white", transparent=False)
    plt.close(fig)


def draw_sections(folder, radius, origin, basis, marks, outline, bags, grid):
    # Both sections use the same scale, camera plane and limits.
    low, high = outline.min(0), outline.max(0)
    mid = (low + high) / 2
    side = max(high - low) * 1.28
    limits = [(p - side / 2, p + side / 2) for p in mid]
    for trial_cover in (True, False):
        fig, ax = plot_panel((2.3, 2.3), *limits)
        if trial_cover:
            for bag, color in zip(bags, ["#e6cfa7", "#b2cbdf", "#c5c6de", "#96c7c0"]):
                hull = ConvexHull(np.array(bag, float) / grid)
                faces = [(row[:3], -row[3]) for row in hull.equations]
                add_polygon(ax, section(faces, origin, basis), facecolor=color,
                            edgecolor="white", linewidth=1.35)
            ax.plot(*np.array(marks).T, color=NAVY, lw=1.1)
            name = "long-pair-trial"
        else:
            add_polygon(ax, outline, facecolor="#f5ecdf", edgecolor="#9f866d",
                        hatch="////", linewidth=.4)
            visible = outline.copy()
            for center in marks:
                for angle in np.linspace(0, 2*np.pi, 720, endpoint=False):
                    normal = np.array([np.cos(angle), np.sin(angle)])
                    visible = clip(visible, normal, radius + center @ normal)
            add_polygon(ax, visible, facecolor="#b2d8d0", edgecolor="none")
            # Leave the circle continuations visible on both sides of the polygon.
            for center, color in zip(marks, [TEAL, AMBER]):
                ax.add_patch(Circle(center, radius, fill=False, edgecolor=color,
                                    lw=1.35, linestyle=(0, (3.4, 2.2)), zorder=5))
            name = "long-pair-section"
        add_polygon(ax, outline, fill=False, edgecolor=NAVY, linewidth=1.0, zorder=4)
        labels = [("a", "o", TEAL, 11, "left"), ("b", "D", AMBER, -11, "right")]
        for point, (label, symbol, color, dx, align) in zip(marks, labels):
            ax.plot(*point, symbol, ms=5.1, markeredgecolor="white",
                    markeredgewidth=.7, color=color, zorder=6)
            ax.annotate(f"${label}$", xy=point, xytext=(dx, -3),
                        textcoords="offset points", ha=align, va="top",
                        fontsize=12, math_fontfamily="cm", color=NAVY, zorder=7)
        save(fig, folder / (name + ".pdf"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verification_repo", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)
    draw_sections(args.output_directory, *load_geometry(args.verification_repo))
