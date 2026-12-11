#!/usr/bin/env python3
"""
Compare a contig ORDER (e.g. an unpainted PretextView Pixel Sort export) with
scaffolds built from the same contigs (e.g. YaHS), using only the two AGP files.

The order AGP is read top to bottom as one continuous line of contigs, which is
how PretextView writes unpainted contigs: one singleton scaffold per contig, in
map order. The scaffold AGP is reordered to best follow that line.

Usage:
  python3 order_compare.py pixelsort.corrected.agp yahs_scaffolds_final.agp \
      --names pixel_sort yahs --out hap1_pixelsort_vs_yahs

Outputs:
  <out>.dotplot.png / .pdf   x = scaffolds, reordered to match; y = contigs in the
                             order AGP's order. A clean staircase of diagonals
                             means the order puts each scaffold's contigs together.
  <out>.adjacency.tsv        every pair of neighbouring contigs in the order, and
                             what the scaffolds say about that pair.
  <out>.summary.txt          the headline numbers.

Contigs shorter than --min-len are ignored in both files (default 100 kb, about
the 2-pixel smallest fragment Pixel Sort will move on a ~50 kb/pixel map).
"""
import argparse
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FLIP = {"+": "-", "-": "+"}


def read_agp(path):
    """Return the W pieces in file order: (scaffold, contig, cstart, cend, ori, sstart, send)."""
    pieces = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[4] == "W":
                pieces.append((f[0], f[5], int(f[6]), int(f[7]), f[8], int(f[1]), int(f[2])))
    return pieces


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("order_agp", help="AGP read as one continuous order (e.g. Pixel Sort export)")
    ap.add_argument("scaffold_agp", help="AGP of scaffolds (e.g. YaHS *_scaffolds_final.agp)")
    ap.add_argument("--names", nargs=2, default=["order", "scaffolds"])
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-len", type=float, default=1e5, help="ignore contig pieces shorter than this (bp)")
    ap.add_argument("--label-len", type=float, default=1e7, help="label scaffolds at least this long (bp)")
    args = ap.parse_args()
    nA, nB = args.names

    keep = lambda p: p[3] - p[2] + 1 >= args.min_len
    A = [p for p in read_agp(args.order_agp) if keep(p)]
    Ball = read_agp(args.scaffold_agp)
    B = [p for p in Ball if keep(p)]

    # Was orientation exported? PretextView sets unpainted contigs to '+' unless
    # "Format Singletons" is ticked when generating the AGP.
    has_ori = any(p[4] == "-" for p in A)

    # Where each contig sits in the scaffolds (after dropping short contigs).
    where = defaultdict(list)          # contig -> [(scaffold, index, ori)]
    by_scaf = defaultdict(list)
    for p in B:
        by_scaf[p[0]].append(p)
    for s, ps in by_scaf.items():
        for i, p in enumerate(ps):
            where[p[1]].append((s, i, p[4]))
    scaf_len = defaultdict(int)
    for p in Ball:
        scaf_len[p[0]] = max(scaf_len[p[0]], p[6])

    # ---- adjacency: each neighbouring pair in the order vs the scaffolds ----
    counts = defaultdict(int)
    rows = []
    for x, y in zip(A, A[1:]):
        status, ori_ok = "not_in_%s" % nB, ""
        for sx, ix, ox in where.get(x[1], []):
            for sy, iy, oy in where.get(y[1], []):
                if sx != sy:
                    if status.startswith("not_in"):
                        status = "different_scaffolds"
                    continue
                if abs(ix - iy) == 1:
                    status = "adjacent"
                    if has_ori:
                        # same relative orientation, read forwards or backwards
                        fwd = iy == ix + 1 and ox == x[4] and oy == y[4]
                        rev = iy == ix - 1 and ox == FLIP[x[4]] and oy == FLIP[y[4]]
                        ori_ok = "yes" if (fwd or rev) else "no"
                    break
                if status != "adjacent":
                    status = "same_scaffold_not_adjacent"
            if status == "adjacent":
                break
        counts[status] += 1
        if ori_ok:
            counts["adjacent_ori_" + ori_ok] += 1
        rows.append((x[1], x[4], y[1], y[4], status, ori_ok))

    with open(args.out + ".adjacency.tsv", "w") as fo:
        fo.write("contig_1\tori_1\tcontig_2\tori_2\tin_%s\torientation_agrees\n" % nB)
        for r in rows:
            fo.write("\t".join(r) + "\n")

    # How many of the scaffolds' own joins does the order reproduce?
    order_pairs = {frozenset((x[1], y[1])) for x, y in zip(A, A[1:])}
    joins = [(ps[i][1], ps[i + 1][1]) for ps in by_scaf.values() for i in range(len(ps) - 1)]
    recovered = sum(frozenset(j) in order_pairs for j in joins)

    n = len(rows)
    pct = lambda k: 100 * k / n if n else 0
    lines = [
        "contigs >= %d bp: %d in %s, %d in %s" % (args.min_len, len(A), nA, len(B), nB),
        "neighbouring pairs in the %s order: %d" % (nA, n),
        "  adjacent in %s:              %6d (%.1f%%)" % (nB, counts["adjacent"], pct(counts["adjacent"])),
        "  same %s scaffold, not next:  %6d (%.1f%%)" % (nB, counts["same_scaffold_not_adjacent"], pct(counts["same_scaffold_not_adjacent"])),
        "  different %s scaffolds:      %6d (%.1f%%)" % (nB, counts["different_scaffolds"], pct(counts["different_scaffolds"])),
        "  contig missing from %s:      %6d" % (nB, counts["not_in_%s" % nB]),
    ]
    if has_ori:
        lines.append("  of the adjacent pairs, orientation agrees: %d, differs: %d"
                     % (counts["adjacent_ori_yes"], counts["adjacent_ori_no"]))
    else:
        lines.append("  orientation not compared: every contig in %s is '+', so it was probably not"
                     " exported (tick 'Format Singletons' in Generate AGP)" % nA)
    lines.append("%s joins between contigs: %d; reproduced as neighbours in %s: %d (%.1f%%)"
                 % (nB, len(joins), nA, recovered, 100 * recovered / len(joins) if joins else 0))
    with open(args.out + ".summary.txt", "w") as fo:
        fo.write("\n".join(lines) + "\n")
    print("\n".join(lines))

    # ---- plot ----
    xpos, x = {}, 0                   # x: contigs end to end in order
    for i, p in enumerate(A):
        xpos[i] = x
        x += p[3] - p[2] + 1
    totA = x

    # y: scaffolds placed at the mean x position of their contigs (by length)
    centre = defaultdict(lambda: [0.0, 0])
    for i, p in enumerate(A):
        for s, _, _ in where.get(p[1], []):
            L = p[3] - p[2] + 1
            centre[s][0] += (xpos[i] + L / 2) * L
            centre[s][1] += L
    ys = sorted(by_scaf, key=lambda s: (0, centre[s][0] / centre[s][1]) if centre[s][1] else (1, -scaf_len[s]))
    offB, y = {}, 0
    for s in ys:
        offB[s] = y
        y += scaf_len[s]
    totB = y

    fig, ax = plt.subplots(figsize=(10, 10))
    for s in ys:
        ax.axvline(offB[s] / 1e6, color="#e4e4e4", lw=0.5, zorder=0)
    for i, p in enumerate(A):
        L = p[3] - p[2]
        x1, x2 = xpos[i], xpos[i] + L
        for s, idx, ob in where.get(p[1], []):
            q = by_scaf[s][idx]
            # contig start and end in the scaffold
            b_start = q[5] if ob != "-" else q[6]
            b_end = q[6] if ob != "-" else q[5]
            a_rev = p[4] == "-"
            y1, y2 = (b_end, b_start) if a_rev else (b_start, b_end)
            if has_ori:
                colour = "#1f5fbf" if (x2 - x1) * (y2 - y1) >= 0 else "#d0342c"
            else:
                colour = "#444444"
            # scaffolds on x, the order on y
            yy = [x1 / 1e6, x2 / 1e6]
            xx = [(offB[s] + y1) / 1e6, (offB[s] + y2) / 1e6]
            ax.plot(xx, yy, color=colour, lw=1.4, solid_capstyle="round")
            ax.plot(xx, yy, "o", color=colour, ms=2)

    xl = [s for s in ys if scaf_len[s] >= args.label_len]
    ax.set_xticks([(offB[s] + scaf_len[s] / 2) / 1e6 for s in xl])
    ax.set_xticklabels([s.replace("scaffold_", "") for s in xl], fontsize=7, rotation=90)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(0, totB / 1e6)
    ax.set_ylim(0, totA / 1e6)
    ax.set_xlabel("%s scaffolds, ordered to match (%.0f Mb)" % (nB, totB / 1e6))
    ax.set_ylabel("%s: contigs >= %.0f kb in order (Mb)" % (nA, args.min_len / 1e3))
    title = "%s vs %s" % (nA, nB)
    title += "  (blue = same orientation, red = inverted)" if has_ori else "  (orientation not exported)"
    ax.set_title(title, fontsize=10)
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(args.out + ".dotplot.png", dpi=200)
    fig.savefig(args.out + ".dotplot.pdf")
    print("wrote %s.dotplot.png/.pdf, %s.adjacency.tsv, %s.summary.txt" % ((args.out,) * 3))


if __name__ == "__main__":
    main()
