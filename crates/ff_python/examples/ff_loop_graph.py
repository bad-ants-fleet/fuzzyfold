#!/usr/bin/env python3
"""Draw the loop graph of a structure and print its loop decomposition.

The loop graph has a vertex per traced loop and an edge per pair, between
the two loops that visit it (see `fuzzyfold.units`). By default, the stacks,
bulges and interior loops of a stem are contracted: a stem is one edge,
labeled with its number of pairs. Vertices:

    E  open loop (from a 5' end to a 3' end)
    W  loop through the wrap of a circle
    H  hairpin (closed, one pair)
    M  multiloop (closed, three or more pairs)
    P  closed pseudoloop
    I  stack, bulge or interior loop (two pairs; only with --stacks)

Pseudoloops and the stems of a pseudoknot have the color of their unit,
other loops and stems are grey. Self-loops and parallel edges are cycles:
the loop graph has pairs - loops + complexes independent cycles.

Input (file or stdin): the last line is the structure; a header and a
sequence before it are ignored, as in the input of ff-eval.

    python ff_loop_graph.py input.fa -o graph.pdf
    echo '[[[....(((((]]]......)))))' | python ff_loop_graph.py - -o htype.pdf

Requires the fuzzyfold Python module (crates/ff_python) and matplotlib.
"""

import sys
import argparse
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle

import fuzzyfold as ff

COLORS = ["tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple", "tab:brown"]


def read_structure(handle):
    lines = [l.strip() for l in handle if l.strip() and not l.startswith(">")]
    return lines[-1]


def loop_graph(structure, contract):
    """Vertices (label, unit) and edges (u, v, pairs, unit or None)."""
    loops = []  # (pairs, gap, role, unit index or None)
    pk = 0
    for kind, unit_loops in ff.units(structure):
        unit, role = None, "loop"
        if kind == "pseudoknots":
            unit, pk, role = pk, pk + 1, "pseudoloop"
        for pairs, gap, _ in unit_loops:
            loops.append((pairs, gap, role, unit))

    # The two loops that visit each pair.
    visits = {}
    for v, (pairs, _, _, _) in enumerate(loops):
        for a, b in pairs:
            visits.setdefault((min(a, b), max(a, b)), []).append(v)

    def label(pairs, gap, role):
        if role == "pseudoloop" and gap == "closed":
            return "P"
        if gap == "open":
            return "E"
        if gap == "wrap":
            return "W"
        return {1: "H", 2: "I"}.get(len(pairs), "M")

    vertices = [(label(p, g, role), r) for p, g, role, r in loops]
    # A stem: pairs joined by closed loops of two pairs. Its unit is that of
    # a pseudoloop at its ends.
    inner = {v for v, (p, g, _, _) in enumerate(loops) if g == "closed" and len(p) == 2}
    stems, seen = [], set()
    for pair in sorted(visits):
        if pair in seen:
            continue
        # Walk the stem in both directions through the loops of two pairs.
        stem, ends = [pair], []
        for v in visits[pair]:
            cur, prev = v, pair
            while cur in inner:
                nxt = [tuple(sorted(q)) for q in loops[cur][0] if tuple(sorted(q)) != prev][0]
                stem.append(nxt)
                prev = nxt
                cur = [w for w in visits[nxt] if w != cur][0] if len(visits[nxt]) == 2 else cur
            ends.append(cur)
        seen.update(stem)
        units = [loops[x][3] for x in ends if loops[x][3] is not None]
        stems.append((ends, sorted(set(stem)), units[0] if units else None))
    if contract:
        edges = [(u, w, stem, unit) for (u, w), stem, unit in stems]
        keep = sorted({x for u, w, _, _ in edges for x in (u, w)} | (set(range(len(loops))) - inner))
    else:
        edges = [(*visits[p], [p], unit) for _, stem, unit in stems for p in stem]
        keep = list(range(len(loops)))
    return loops, vertices, edges, keep


def layout(nodes, edges):
    """Positions by a few steps of a spring layout (no extra dependency)."""
    n = len(nodes)
    pos = {v: (math.cos(2 * math.pi * k / n), math.sin(2 * math.pi * k / n)) for k, v in enumerate(nodes)}
    if n < 3:
        return pos
    adj = [(u, w) for u, w, _, _ in edges if u != w]
    for step in range(300):
        force = {v: [0.0, 0.0] for v in nodes}
        for i in nodes:
            for j in nodes:
                if i == j:
                    continue
                dx, dy = pos[i][0] - pos[j][0], pos[i][1] - pos[j][1]
                d2 = dx * dx + dy * dy + 1e-6
                force[i][0] += 0.05 * dx / d2
                force[i][1] += 0.05 * dy / d2
        for u, w in adj:
            dx, dy = pos[w][0] - pos[u][0], pos[w][1] - pos[u][1]
            d = math.hypot(dx, dy) + 1e-6
            f = 0.1 * (d - 1.0)
            force[u][0] += f * dx / d
            force[u][1] += f * dy / d
            force[w][0] -= f * dx / d
            force[w][1] -= f * dy / d
        pos = {v: (pos[v][0] + force[v][0], pos[v][1] + force[v][1]) for v in nodes}
    return pos


def draw(structure, contract, title, path):
    loops, vertices, edges, nodes = loop_graph(structure, contract)
    pos = layout(nodes, edges)
    fig, ax = plt.subplots(figsize=(5, 5))
    color = lambda unit: "grey" if unit is None else COLORS[unit % len(COLORS)]
    count = {}
    for u, w, stem, unit in edges:
        # Parallel edges curve to alternating sides, in one direction.
        u, w = min(u, w), max(u, w)
        key = (u, w)
        k = count.get(key, 0)
        count[key] = k + 1
        text = f"{len(stem)}" if contract else f"({stem[0][0]},{stem[0][1]})"
        if u == w:
            # A self-loop: a circle beside the vertex.
            angle = math.pi / 2 + k * 2 * math.pi / 3
            r = 0.18
            cx, cy = pos[u][0] + r * math.cos(angle), pos[u][1] + r * math.sin(angle)
            ax.add_patch(Circle((cx, cy), r, fill=False, color=color(unit), linewidth=2))
            ax.text(pos[u][0] + 2 * r * math.cos(angle), pos[u][1] + 2 * r * math.sin(angle),
                    text, ha="center", va="center", fontsize=8)
        else:
            rad = 0.0 if k == 0 else 0.3 * (1 if k % 2 else -1) * ((k + 1) // 2)
            ax.add_patch(FancyArrowPatch(pos[u], pos[w], arrowstyle="-", linewidth=2,
                                         connectionstyle=f"arc3,rad={rad}", color=color(unit)))
            mx, my = (pos[u][0] + pos[w][0]) / 2, (pos[u][1] + pos[w][1]) / 2
            ax.text(mx + rad * (pos[w][1] - pos[u][1]) / 2, my - rad * (pos[w][0] - pos[u][0]) / 2,
                    text, ha="center", va="center", fontsize=8,
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.5))
    for v in nodes:
        lbl, unit = vertices[v]
        ax.add_patch(Circle(pos[v], 0.07, color=color(unit), zorder=3))
        ax.text(pos[v][0], pos[v][1], lbl, ha="center", va="center", color="white",
                fontsize=8, fontweight="bold", zorder=4)
    # Independent cycles: pairs - loops + components.
    parent = list(range(len(loops)))
    def root(x):
        while parent[x] != x:
            x = parent[x]
        return x
    npairs = 0
    for u, w, stem, _ in loop_graph(structure, False)[2]:
        npairs += 1
        parent[root(u)] = root(w)
    cycles = npairs - len(loops) + len({root(v) for v in range(len(loops))})
    ax.set_title(f"{title} ({cycles} independent cycles)\n{structure}", fontsize=8, family="monospace")
    ax.set_aspect("equal")
    ax.autoscale_view()
    xs = [p[0] for p in pos.values()]
    ys = [p[1] for p in pos.values()]
    cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
    half = max(max(xs) - min(xs), max(ys) - min(ys), 1.0) / 2 + 0.6
    ax.set_xlim(cx - half, cx + half)
    ax.set_ylim(cy - half, cy + half)
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", nargs="?", default="-", help="input file, or - for stdin")
    parser.add_argument("-o", "--output", help="loop graph (.svg, .png, .pdf)")
    parser.add_argument("--stacks", action="store_true", help="draw every stack and interior loop")
    parser.add_argument("-t", "--title", default="")
    args = parser.parse_args()

    handle = sys.stdin if args.input == "-" else open(args.input)
    structure = read_structure(handle)
    for kind, unit_loops in ff.units(structure):
        if kind == "loop":
            pairs, gap, _ = unit_loops[0]
            print(f"loop        {gap:6} {pairs}")
        else:
            print("pk loops")
            for pairs, gap, strained in unit_loops:
                print(f"  pseudoloop {gap:6} {pairs} strained segments {strained}")
    if args.output:
        draw(structure, not args.stacks, args.title, args.output)
        print(f"Loop graph: {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
