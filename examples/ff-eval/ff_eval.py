#!/usr/bin/env python3
"""Evaluate a structure like ff-eval, and draw its loop decomposition as
the energy evaluation sees it (see `fuzzyfold.units`).

Input (file or stdin), as for ff-eval:

    >optional header
    SEQUENCE        (strands separated by '+' or '&', '^' after a circle)
    STRUCTURE       (dot-bracket; ()[]{}<> and Aa..Zz for pseudoknots)

With -o, the figure has the loop graph, a circle plot and a summary of the
pseudoknots: their pseudoloops (P1, P2, ...), strained arcs (P1a, P1b,
...) and pseudostems (A, B, ...).

Loop graph: a vertex per loop, an edge per pair, between the two loops
that visit it. Colored disks are pseudoloops (their kind is in the
summary), white circles links (loops that a pseudostem passes), gray
squares the other loops:

    H  hairpin             M  multiloop
    S  stack               E  open loop (from a 5' end to a 3' end)
    I  bulge or interior   W  loop through the wrap of a circle

Pairs: the pairs of a pseudostem (on a cycle of the loop graph) are solid,
one color per pseudostem. The other pairs are dashed: in the color of the
strained arc they are a branch of, gray otherwise.

Circle plot: the 5' end of the first strand at the bottom, the backbone
clockwise. Strand ends are gaps with a tick: their symbol, or none for the
3' end of the last strand; a dashed bracket
outside a circular strand closes its backbone from its last base to its
first. Indices as in the structure, strand ends included. The unpaired
bases of a strained arc are in the color of the arc (one shade of its
pseudoloop per arc); pairs as in the loop graph.

    python ff_eval.py kissing_hairpins.na -v -o kissing_hairpins.png

Requires fuzzyfold with matplotlib and networkx: pip install "fuzzyfold[plot]"
"""

import sys
import math
import argparse
import colorsys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, PathPatch
from matplotlib.path import Path
import networkx as nx

import fuzzyfold as ff

STRAND_ENDS = "+&^"

# Pseudoloops (shades for their arcs), pseudostems, other pairs, backbone.
LOOP_COLORS = ["#d62728", "#1f77b4", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]
STEM_COLORS = ["#17becf", "#bcbd22", "#e377c2", "#5254a3", "#8c6d31", "#ffbb78"]
GRAY = "#9a9a9a"
BACKBONE = "#444444"


def read_input(handle):
    """Header (or None), sequence and structure of the first record."""
    lines = [l.strip() for l in handle if l.strip()]
    header = lines.pop(0)[1:].strip() if lines and lines[0].startswith(">") else None
    if len(lines) < 2:
        raise ValueError("Expected a sequence and a structure.")
    return header, lines[0], lines[1].split()[0]


class Loop:
    """A traced loop: its pairs in loop order (the walk arrives at the
    first base of a pair and continues after the second), its gap
    ("closed", "open" or "wrap"), its strained arcs (pseudoknot, first pair,
    last pair), its unit, and its role: "pseudoloop", "link" (a loop that a
    pseudostem passes) or "loop"."""

    def __init__(self, pairs, gap, arcs, unit, role):
        self.pairs, self.gap, self.arcs, self.unit, self.role = pairs, gap, arcs, unit, role
        self.name = None  # P1, P2, ... for pseudoloops


class Pseudostem:
    """Its pairs (i, j), i < j, its unit and pseudoknot, its rigid pieces
    and hinges (see `fuzzyfold.units`), and its name: A, B, ..."""

    def __init__(self, pairs, unit, pseudoknot, pieces, hinges, name):
        self.pairs, self.unit, self.pseudoknot = pairs, unit, pseudoknot
        self.pieces, self.hinges, self.name = pieces, hinges, name


class Arc:
    """A strained arc of a pseudoloop: its loop, its pseudoknot, its
    unpaired bases and its branches (pairs), and its name: P1a, P1b, ..."""

    def __init__(self, loop, pseudoknot, unpaired, branches, name):
        self.loop, self.pseudoknot = loop, pseudoknot
        self.unpaired, self.branches, self.name = unpaired, branches, name


class Decomposition:
    """The loops, pairs (the edges of the loop graph), pseudostems and
    strained arcs of a structure."""

    def __init__(self, structure):
        self.structure = structure
        self.units = ff.units(structure)
        self.loops, self.pseudostems = [], []
        for u, (kind, loops, stems) in enumerate(self.units):
            for pairs, gap, arcs in loops:
                role = "pseudoloop" if kind == "pseudoknots" else "loop"
                self.loops.append(Loop(pairs, gap, arcs, u, role))
            for pairs, k, pieces, hinges in stems:
                name = chr(ord("A") + len(self.pseudostems) % 26)
                self.pseudostems.append(Pseudostem(pairs, u, k, pieces, hinges, name))

        # The pseudostem of each of its pairs; the loops a pseudostem passes
        # are links.
        self.stem_of = {p: s for s in self.pseudostems for p in s.pairs}
        for l in self.loops:
            if l.role == "loop" and any(norm(p) in self.stem_of for p in l.pairs):
                l.role = "link"

        # The loop graph: an edge per pair, between the two loops that visit it.
        visits = {}
        for v, l in enumerate(self.loops):
            for p in l.pairs:
                visits.setdefault(norm(p), []).append(v)
        self.pairs = sorted(visits)
        self.edges = [tuple(visits[p]) for p in self.pairs]

        # The strained arcs, named after their pseudoloop.
        self.arcs, self.arc_of_pair, self.arc_of_base = [], {}, {}
        for v, l in enumerate(self.loops):
            if l.role != "pseudoloop":
                continue
            l.name = f"P{sum(m.name is not None for m in self.loops) + 1}"
            n = len(l.pairs)
            for x, (k, first, last) in enumerate(l.arcs):
                count = (last - first - 1) % n + 1
                ts = [(first + d) % n for d in range(1, count + 1)]
                unpaired = [b for t in ts for b in self.segment(l, t)]
                branches = [norm(l.pairs[t]) for t in ts[:-1]]
                arc = Arc(v, k, unpaired, branches, f"{l.name}{chr(ord('a') + x)}")
                for b in unpaired:
                    self.arc_of_base[b] = len(self.arcs)
                for p in branches:
                    self.arc_of_pair[p] = len(self.arcs)
                self.arcs.append(arc)

    def segment(self, l, t):
        """The unpaired bases of loop l before its pair t, between two
        pairs (not used for the segments of an open loop at its strand
        ends)."""
        b, a = l.pairs[t - 1][1], l.pairs[t][0]
        bases, k = [], self.next_base(b)
        while k != a:
            bases.append(k)
            k = self.next_base(k)
        return bases

    def through_wrap(self, l):
        """True if loop l passes the wrap of a circle (only between two
        pairs: the segments at the strand ends of an open loop are linear)."""
        s = self.structure
        first = 1 if l.gap == "open" else 0
        return any(s[k + 1] == "^" for t in range(first, len(l.pairs))
                   for k in [l.pairs[t - 1][1]] + self.segment(l, t))

    def next_base(self, k):
        """The base after k along the backbone, through the wrap of a circle."""
        s = self.structure
        if k + 1 < len(s) and s[k + 1] == "^":
            # The first base of the circle: after the strand end before it.
            start = max(s.rfind(c, 0, k) for c in STRAND_ENDS) + 1
            return start
        return k + 1

    def kind(self, l):
        """H hairpin, S stack, I bulge or interior loop, M multiloop, E open
        loop, W loop through a wrap."""
        if l.gap == "open":
            return "E"
        if l.gap == "wrap":
            return "W"
        if len(l.pairs) == 1:
            return "H"
        if len(l.pairs) > 2:
            return "M"
        unpaired = sum(len(self.segment(l, t)) for t in range(2))
        return "S" if unpaired == 0 else "I"

    def summary(self):
        """Per unit of pseudoknots: its pseudoloops, arcs and pseudostems."""
        lines = []
        for u, (kind, _, _) in enumerate(self.units):
            if kind != "pseudoknots":
                continue
            loops = [l for l in self.loops if l.unit == u]
            stems = [s for s in self.pseudostems if s.unit == u]
            arcs = [a for a in self.arcs if self.loops[a.loop].unit == u]
            count = len({s.pseudoknot for s in stems})
            lines.append(f"Pseudoknots: {plural(count, 'pseudoknot')}, {plural(len(stems), 'pseudostem')}, "
                         f"{plural(len(loops), 'pseudoloop')}, {plural(len(arcs), 'strained arc')}")
            for l in loops:
                wrap = ", through a wrap" if l.gap == "open" and self.through_wrap(l) else ""
                lines.append(f"  {l.name}: {self.kind(l)} ({l.gap}{wrap}), {len(l.pairs)} pairs")
            for a in arcs:
                lines.append(f"  arc {a.name}: {len(a.unpaired)} unpaired, {plural(len(a.branches), 'branch', 'branches')}")
            for s in stems:
                (i, j), (p, q) = s.pairs[0], s.pairs[-1]
                shape = " + ".join(map(str, s.pieces))
                hinges = f", {plural(len(s.hinges), 'hinge')}" if s.hinges else ""
                lines.append(f"  pseudostem {s.name}: {plural(len(s.pairs), 'pair')} ({i}, {j})..({p}, {q}), "
                             f"pieces {shape}{hinges}")
        return lines


def norm(pair):
    return (min(pair), max(pair))


def plural(n, word, words=None):
    return f"{n} {word}" if n == 1 else f"{n} {words or word + 's'}"


def shade(color, i):
    """The i-th shade of a color, for the arcs of one pseudoloop."""
    h, l, s = colorsys.rgb_to_hls(*to_rgb(color))
    l = min(0.85, max(0.25, l + [0, 0.18, -0.12, 0.3, -0.2][i % 5]))
    return colorsys.hls_to_rgb(h, l, s)


class Colors:
    """The colors of pseudoloops, arcs and pseudostems."""

    def __init__(self, d):
        pseudoloops = [v for v, l in enumerate(d.loops) if l.role == "pseudoloop"]
        self.loop = {v: LOOP_COLORS[n % len(LOOP_COLORS)] for n, v in enumerate(pseudoloops)}
        self.arc, count = [], {}
        for a in d.arcs:
            self.arc.append(shade(self.loop[a.loop], count.get(a.loop, 0)))
            count[a.loop] = count.get(a.loop, 0) + 1
        self.stem = {s.name: STEM_COLORS[n % len(STEM_COLORS)] for n, s in enumerate(d.pseudostems)}

    def pair(self, d, p):
        """Color, line width and line style of pair p."""
        if p in d.stem_of:
            return self.stem[d.stem_of[p].name], 3.0, "-"
        if p in d.arc_of_pair:
            return self.arc[d.arc_of_pair[p]], 2.4, (0, (3, 1.5))
        return GRAY, 1.4, (0, (3, 2))


def draw_loop_graph(ax, d, colors):
    G = nx.Graph()
    G.add_nodes_from(range(len(d.loops)))
    G.add_edges_from((u, v) for u, v in d.edges if u != v)
    # Each component on its own, side by side, edges about 0.5 long.
    pos, x0 = {}, 0.0
    for comp in sorted(nx.connected_components(G), key=min):
        sub = G.subgraph(comp)
        p = nx.kamada_kawai_layout(sub) if len(comp) > 2 else nx.spring_layout(sub, seed=1)
        lengths = [math.dist(p[u], p[v]) for u, v in sub.edges()]
        f = 0.5 / (sum(lengths) / len(lengths)) if lengths and sum(lengths) > 0 else 1.0
        xmin = min(q[0] for q in p.values())
        for v, q in p.items():
            pos[v] = ((q[0] - xmin) * f + x0, q[1] * f)
        x0 = max(q[0] for q in pos.values()) + 0.8

    # Parallel edges curved, self-loops as small circles.
    groups = {}
    for p, (u, v) in zip(d.pairs, d.edges):
        groups.setdefault((min(u, v), max(u, v)), []).append(p)
    for (u, v), ps in groups.items():
        for n, p in enumerate(ps):
            color, width, style = colors.pair(d, p)
            if u == v:
                x, y = pos[u]
                r = 0.12 + 0.05 * n
                ax.add_patch(Circle((x, y + r), r, fill=False, ec=color, lw=width, ls=style, zorder=1))
                continue
            rad = 0.0 if len(ps) == 1 else (n - (len(ps) - 1) / 2) * 0.35
            ax.add_patch(FancyArrowPatch(pos[u], pos[v], arrowstyle="-", connectionstyle=f"arc3,rad={rad}",
                                         color=color, lw=width, ls=style, zorder=1, shrinkA=8, shrinkB=8))

    for v, l in enumerate(d.loops):
        x, y = pos[v]
        kind = d.kind(l)
        if l.role == "pseudoloop":
            ax.add_patch(Circle((x, y), 0.11, fc=colors.loop[v], ec="black", lw=1.5, zorder=3))
            ax.text(x, y, l.name, ha="center", va="center", fontsize=9, color="white", weight="bold", zorder=4)
        elif l.role == "link":
            ax.add_patch(Circle((x, y), 0.06, fc="white", ec="black", lw=1.0, zorder=3))
            ax.text(x, y, kind, ha="center", va="center", fontsize=7, zorder=4)
        else:
            ax.add_patch(FancyBboxPatch((x - 0.06, y - 0.06), 0.12, 0.12, boxstyle="round,pad=0.01",
                                        fc="#eeeeee", ec="#606060", lw=1.0, zorder=3))
            ax.text(x, y, kind, ha="center", va="center", fontsize=7, color="#606060", zorder=4)

    xs, ys = [p[0] for p in pos.values()], [p[1] for p in pos.values()]
    ax.set_xlim(min(xs) - 0.35, max(xs) + 0.35)
    ax.set_ylim(min(ys) - 0.4, max(ys) + 0.4)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Loop graph", fontsize=10)


def draw_circle_plot(ax, d, colors, sequence):
    s, n = d.structure, len(d.structure)
    # Base positions: a strand end takes three base widths, also the 3' end
    # of the last strand (at the bottom, unless it is a circle).
    widths = [3.0 if c in STRAND_ENDS else 1.0 for c in s]
    end = 0.0 if s[-1] in STRAND_ENDS else 3.0
    total = sum(widths) + end
    angle, acc = [], end / 2
    for w in widths:
        angle.append(-math.pi / 2 - 2 * math.pi * (acc + w / 2) / total)
        acc += w

    def at(k, r=1.0):
        return r * math.cos(angle[k]), r * math.sin(angle[k])

    def arc_of(k):
        a = d.arc_of_base.get(k)
        return colors.arc[a] if a is not None else None

    # The backbone within strands, thick and in its color within a strained arc.
    for k in range(n - 1):
        if s[k] in STRAND_ENDS or s[k + 1] in STRAND_ENDS:
            continue
        color = arc_of(k) if arc_of(k) == arc_of(k + 1) else None
        ts = [angle[k] + (angle[k + 1] - angle[k]) * t / 8 for t in range(9)]
        ax.plot([math.cos(t) for t in ts], [math.sin(t) for t in ts], color=color or BACKBONE,
                lw=4.0 if color else 1.0, solid_capstyle="round", zorder=2)

    # Strand ends: a tick and the symbol. A circle closes from its last base
    # to its first: across its gap if it is the only strand, else by a
    # bracket outside the circle plot.
    starts = [0] + [k + 1 for k, c in enumerate(s) if c in STRAND_ENDS]
    if end:
        ax.plot([0, 0], [-0.9, -1.1], color="black", lw=1.2, zorder=2)
    for k, c in enumerate(s):
        if c not in STRAND_ENDS:
            continue
        ax.plot(*zip(at(k, 0.9), at(k, 1.1)), color="black", lw=1.2, zorder=2)
        ax.text(*at(k, 1.17), c, ha="center", va="center", fontsize=12, weight="bold")
        if c != "^":
            continue
        first = max(x for x in starts if x <= k - 1)
        if len(starts) == 2:
            a0, a1 = angle[k - 1], angle[first] - 2 * math.pi
            ts = [a0 + (a1 - a0) * t / 12 for t in range(13)]
            ax.plot([math.cos(t) for t in ts], [math.sin(t) for t in ts], color=BACKBONE, lw=1.0,
                    ls=(0, (2, 2)), zorder=2)
        else:
            ts = [angle[k - 1] + (angle[first] - angle[k - 1]) * t / 48 for t in range(49)]
            r0, r = 1.14, 1.36
            xs = [r0 * math.cos(ts[0])] + [r * math.cos(t) for t in ts] + [r0 * math.cos(ts[-1])]
            ys = [r0 * math.sin(ts[0])] + [r * math.sin(t) for t in ts] + [r0 * math.sin(ts[-1])]
            ax.plot(xs, ys, color=BACKBONE, lw=1.0, ls=(0, (2, 2)), zorder=1)

    # Bases: the sequence, on the color of their strained arc. Indices of
    # the first base of each strand and every 5th (or 10th).
    step = 5 if n <= 120 else 10
    fontsize = max(3.0, min(8.0, 600 / n))
    for k, c in enumerate(s):
        if c in STRAND_ENDS:
            continue
        ax.text(*at(k), sequence[k], ha="center", va="center", fontsize=fontsize, weight="bold", zorder=4,
                bbox=dict(boxstyle="circle,pad=0.12", fc=arc_of(k) or "white", ec=BACKBONE, lw=0.4))
        if k in starts or k % step == 0:
            ax.text(*at(k, 1.09), str(k), ha="center", va="center", fontsize=6, color="#666666")

    # Pairs as chords, bent towards the center.
    for p in d.pairs:
        i, j = p
        color, width, style = colors.pair(d, p)
        (x0, y0), (x1, y1) = at(i), at(j)
        da = abs((angle[i] - angle[j] + math.pi) % (2 * math.pi) - math.pi)
        f = max(0.0, 1 - da / math.pi) * 0.85
        path = Path([(x0, y0), ((x0 + x1) / 2 * f, (y0 + y1) / 2 * f), (x1, y1)],
                    [Path.MOVETO, Path.CURVE3, Path.CURVE3])
        ax.add_patch(PathPatch(path, fc="none", ec=color, lw=width * 0.8, ls=style, zorder=1))

    # Arc names next to their bases (or their branches).
    for a, color in zip(d.arcs, colors.arc):
        ks = a.unpaired or [b for p in a.branches for b in p]
        if not ks:
            continue
        t = math.atan2(sum(math.sin(angle[k]) for k in ks), sum(math.cos(angle[k]) for k in ks))
        ax.text(1.24 * math.cos(t), 1.24 * math.sin(t), a.name, ha="center", va="center", fontsize=8,
                bbox=dict(boxstyle="round,pad=0.15", fc=color, ec="none", alpha=0.9))

    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.45, 1.45)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Circle plot", fontsize=10)


def figure(d, colors, title, path, sequence):
    lines = d.summary()
    rows = max(len(lines), 1)
    fig = plt.figure(figsize=(12, 5.6 + 0.19 * rows))
    grid = fig.add_gridspec(2, 2, height_ratios=[5.6, 0.19 * rows], hspace=0.02, wspace=0.05)
    draw_loop_graph(fig.add_subplot(grid[0, 0]), d, colors)
    draw_circle_plot(fig.add_subplot(grid[0, 1]), d, colors, sequence)
    text = fig.add_subplot(grid[1, :])
    text.axis("off")
    # The summary, arcs and pseudostems on their colors.
    boxes = {a.name: c for a, c in zip(d.arcs, colors.arc)} | colors.stem
    for i, line in enumerate(lines):
        words = line.split()
        box = boxes.get(words[1].rstrip(":")) if words[0] in ("arc", "pseudostem") else None
        text.text(0.0, 1.0 - i / rows, line, family="monospace", fontsize=8.5, va="top",
                  bbox=dict(boxstyle="square,pad=0.1", fc=box, ec="none", alpha=0.6) if box else None)
    fig.suptitle(title, fontsize=12)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", nargs="?", default="-", help='input file, or "-" for stdin (default: -)')
    parser.add_argument("--model", default="fuzzyfold", choices=["fuzzyfold", "viennarna"],
                        help="(default: %(default)s)")
    parser.add_argument("--params", choices=["rna_extended", "rna_turner_2004", "dna"],
                        help="(default: rna_extended for fuzzyfold, rna_turner_2004 for viennarna)")
    parser.add_argument("--celsius", type=float, default=37.0, help="(default: %(default)s)")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="list the energy of each unit of evaluation and the pseudoknots")
    parser.add_argument("-o", "--output", help="draw the figure (.png, .svg, .pdf)")
    args = parser.parse_args()

    try:
        with (sys.stdin if args.input == "-" else open(args.input)) as handle:
            header, sequence, structure = read_input(handle)
        if len(sequence) != len(structure):
            raise ValueError("Sequence and structure differ in length.")
        model = ff.Fuzzyfold if args.model == "fuzzyfold" else ff.ViennaRNA
        params = {"params": args.params} if args.params else {}
        terms = model(celsius=args.celsius, **params).energy_terms(sequence, structure)
        d = Decomposition(structure)
    except ValueError as e:
        sys.exit(str(e))
    energy = sum(e for _, e in terms)

    if header:
        print(f">{header}")
    if args.verbose:
        for term, e in terms:
            print(f"{term + ':':<41} {e:>6.2f}")
        for line in d.summary():
            print(line)
    print(f"{sequence}\n{structure} {energy:>6.2f}")

    if args.output:
        title = f"{header + ': ' if header else ''}{energy:.2f} kcal/mol"
        figure(d, Colors(d), title, args.output, sequence)
        print(f"Figure: {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
