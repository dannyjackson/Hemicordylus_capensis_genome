#!/usr/bin/env python3
"""
Compare two YaHS runs on the same contigs by their AGP files, with no alignment.

Every contig piece is placed by its coordinates in both AGPs, so the plot is
exact: a straight diagonal means the two runs built the same scaffolds.

Usage:
  python3 agp_compare.py A.agp B.agp --names contig_ec no_contig_ec --out hap1_ec_vs_noec
  # zoom on a few scaffolds of A (and whatever B scaffolds share sequence with them):
  python3 agp_compare.py A.agp B.agp --out hap1_zoom --scaffolds scaffold_20,scaffold_11

Outputs:
  <out>.dotplot.png / .pdf   x = scaffolds of A, y = scaffolds of B, longest first.
                             blue = same orientation, red = inverted.
  <out>.scaffolds.tsv        for each A scaffold: its best match in B and how much it shares.
"""
import argparse
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_agp(path):
    """Return {scaffold: length}, {scaffold: [pieces in order]}, {contig: [pieces]}."""
    lengths, layout, by_contig = {}, defaultdict(list), defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            scaf, s, e = f[0], int(f[1]), int(f[2])
            lengths[scaf] = max(lengths.get(scaf, 0), e)
            if f[4] == "W":
                piece = (f[5], int(f[6]), int(f[7]), f[8], scaf, s, e)
                layout[scaf].append(piece)
                by_contig[f[5]].append(piece)
    return lengths, layout, by_contig


def scaf_pos(piece, p):
    """Position in the scaffold of base p of the piece's contig."""
    _, cb, _, ori, _, sb, se = piece
    return sb + (p - cb) if ori != "-" else se - (p - cb)


def shared_segments(byA, byB):
    """Every stretch of contig present in both runs: (scafA, a1, a2, scafB, b1, b2, length)."""
    segs = []
    for contig, piecesA in byA.items():
        for pa in piecesA:
            for pb in byB.get(contig, []):
                lo, hi = max(pa[1], pb[1]), min(pa[2], pb[2])
                if hi < lo:
                    continue
                segs.append((pa[4], scaf_pos(pa, lo), scaf_pos(pa, hi),
                             pb[4], scaf_pos(pb, lo), scaf_pos(pb, hi), hi - lo + 1))
    return segs


def contig_order(pieces):
    """Contig names with orientation, with repeats of the same contig collapsed."""
    out = []
    for p in pieces:
        tag = (p[0], p[3])
        if not out or out[-1] != tag:
            out.append(tag)
    return out


def same_layout(piecesA, piecesB):
    a, b = contig_order(piecesA), contig_order(piecesB)
    flip = {"+": "-", "-": "+"}
    return a == b or a == [(c, flip.get(o, o)) for c, o in reversed(b)]


def offsets(names, lengths):
    off, total = {}, 0
    for n in names:
        off[n] = total
        total += lengths[n]
    return off, total


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("agpA")
    ap.add_argument("agpB")
    ap.add_argument("--names", nargs=2, default=["A", "B"], help="labels for the two runs")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--min-len", type=float, default=1e5, help="leave out scaffolds shorter than this (bp)")
    ap.add_argument("--label-len", type=float, default=1e7, help="label scaffolds at least this long (bp)")
    ap.add_argument("--scaffolds", help="comma-separated A scaffolds to zoom on")
    args = ap.parse_args()

    lenA, layA, byA = read_agp(args.agpA)
    lenB, layB, byB = read_agp(args.agpB)
    segs = shared_segments(byA, byB)

    # Table: best B match for every A scaffold.
    share = defaultdict(lambda: defaultdict(int))
    for sa, _, _, sb, _, _, n in segs:
        share[sa][sb] += n
    with open(args.out + ".scaffolds.tsv", "w") as fo:
        fo.write("scaffold_%s\tlength\tbest_%s\tbest_length\tshared_bp\tpct_of_%s\tpct_of_best\t"
                 "n_%s_scaffolds\tsame_contig_order\n" % (args.names[0], args.names[1], args.names[0], args.names[1]))
        for sa in sorted(lenA, key=lambda s: -lenA[s]):
            if not share[sa]:
                continue
            sb, n = max(share[sa].items(), key=lambda kv: kv[1])
            fo.write("%s\t%d\t%s\t%d\t%d\t%.1f\t%.1f\t%d\t%s\n" % (
                sa, lenA[sa], sb, lenB[sb], n, 100 * n / lenA[sa], 100 * n / lenB[sb],
                len(share[sa]), "yes" if same_layout(layA[sa], layB[sb]) else "no"))

    # Which scaffolds to draw.
    if args.scaffolds:
        xs = [s for s in args.scaffolds.split(",") if s in lenA]
        ys_set = {sb for sa in xs for sb in share[sa]}
        ys = sorted(ys_set, key=lambda s: -lenB[s])
        xs = sorted(xs, key=lambda s: -lenA[s])
        label_len = 0
    else:
        xs = sorted([s for s in lenA if lenA[s] >= args.min_len], key=lambda s: -lenA[s])
        ys = [s for s in lenB if lenB[s] >= args.min_len]
        label_len = args.label_len
    offA, totA = offsets(xs, lenA)

    # Order B scaffolds to follow their best match on the A axis, so matching scaffolds
    # sit on the diagonal; B scaffolds with no match go last, longest first.
    best = {}
    for sa, a1, a2, sb, _, _, n in segs:
        if sa in offA and n > best.get(sb, (0, 0))[0]:
            best[sb] = (n, offA[sa] + (a1 + a2) / 2)
    ys = sorted(ys, key=lambda s: (0, best[s][1]) if s in best else (1, -lenB[s]))
    offB, totB = offsets(ys, lenB)

    fig, ax = plt.subplots(figsize=(10, 10))
    for o in list(offA.values()) + [totA]:
        ax.axvline(o / 1e6, color="#dddddd", lw=0.5, zorder=0)
    for o in list(offB.values()) + [totB]:
        ax.axhline(o / 1e6, color="#dddddd", lw=0.5, zorder=0)

    for sa, a1, a2, sb, b1, b2, n in segs:
        if sa not in offA or sb not in offB:
            continue
        x = [(offA[sa] + a1) / 1e6, (offA[sa] + a2) / 1e6]
        y = [(offB[sb] + b1) / 1e6, (offB[sb] + b2) / 1e6]
        colour = "#1f5fbf" if (a2 - a1) * (b2 - b1) >= 0 else "#d0342c"
        ax.plot(x, y, color=colour, lw=1.4, solid_capstyle="round")
        ax.plot(x, y, "o", color=colour, ms=3)  # keeps very short pieces visible

    # Scaffold names in place of Mb ticks.
    xl = [s for s in xs if lenA[s] >= label_len]
    yl = [s for s in ys if lenB[s] >= label_len]
    ax.set_xticks([(offA[s] + lenA[s] / 2) / 1e6 for s in xl])
    ax.set_xticklabels([s.replace("scaffold_", "") for s in xl], rotation=90, fontsize=7)
    ax.set_yticks([(offB[s] + lenB[s] / 2) / 1e6 for s in yl])
    ax.set_yticklabels([s.replace("scaffold_", "") for s in yl], fontsize=7)
    ax.tick_params(length=0)

    ax.set_xlim(0, totA / 1e6)
    ax.set_ylim(0, totB / 1e6)
    ax.set_xlabel("%s scaffolds (longest first; %.0f Mb in total)" % (args.names[0], totA / 1e6))
    ax.set_ylabel("%s scaffolds (ordered to match; %.0f Mb in total)" % (args.names[1], totB / 1e6))
    ax.set_title("%s vs %s  (blue = same orientation, red = inverted)" % tuple(args.names), fontsize=10)
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(args.out + ".dotplot.png", dpi=200)
    fig.savefig(args.out + ".dotplot.pdf")
    print("wrote %s.dotplot.png, %s.dotplot.pdf, %s.scaffolds.tsv" % (args.out, args.out, args.out))


if __name__ == "__main__":
    main()
