#!/usr/bin/env python3
"""有根矩形系统树 + 分级着色 + 本底表达数字 + 四阶段 sparkline 注释图模板。

来源：GeneSelect/LeafShape_Phase5/family_tier14/family_analysis/scripts/06_tree_annotated.py
经四轮审美迭代定稿（窄树 / 半列距 / 1/3 折线 / 左下聚拢图例 / 去右侧空白 / 数字浮线上）。

用法示例：
  python draw_annotated_tree.py \
      --tree-dir work/trees --out-dir figures \
      --tier tables/family_tier.tsv \
      --expr ../../wax_rnaseq_analysis/results/_cache/degs_main.tsv \
      --families GH3,ASB,WOX3,WOX11,WOX13

或单树：
  python draw_annotated_tree.py --tree GH3.treefile --out figures/tree_GH3_annotated \
      --tier ... --expr ... --title "GH3 / JAR1 ..." --root "拟南芥支"

依赖：biopython, numpy, matplotlib, pandas（本项目用 anaconda python）。
"""
import os, csv, math, argparse
import numpy as np
from Bio import Phylo
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D

# ---------- 审美常量区（按 references/aesthetic_tuning.md 调参） ----------
FIG_W = 8.2                    # 画布宽（英寸）：按内容右端收窄，去右侧空白
AX_T = [0.033, 0.115, 0.428, 0.805]   # 树栏
AX_L = [0.474, 0.115, 0.144, 0.805]   # 基因标签栏
AX_I = [0.618, 0.115, 0.330, 0.805]   # 本底 + sparkline 栏
SPARK_X = [0.30, 0.42, 0.54, 0.66]    # 折线在 AX_I 内的相对 x（物理宽约 0.9″）
HEAD_Y_OFFSET = 0.18           # 列头相对叶数的 y 偏移（避开副标题）

COL_TIER = {"T1": "#dc2626", "T2": "#ea580c", "other": "#b8860b"}
COL_SP = {"Ath": "#8a93a0", "Ace": "#2e9e7b", "Afis": "#2f6fb5", "Asa": "#059669"}
LEGEND = [("沙葱 T1", COL_TIER["T1"]), ("沙葱 T2", COL_TIER["T2"]),
          ("沙葱 T3/参考", COL_TIER["other"]), ("大蒜 Asa", COL_SP["Asa"]),
          ("大葱 Afis", COL_SP["Afis"]), ("洋葱 Ace", COL_SP["Ace"]),
          ("拟南芥", COL_SP["Ath"])]
SP_PREFIXES = ("Am", "Ath", "Ace", "Afis", "Asa")   # 按前缀判物种（核心物种放首位）
SP_CN = {"Am": "沙葱", "Ath": "拟南芥", "Ace": "洋葱", "Afis": "大葱", "Asa": "大蒜"}
STAGE_COLS = [["CKZ1", "CKZ2", "CKZ3"], ["T24Z1", "T24Z2", "T24Z3"],
              ["T48Z1", "T48Z2", "T48Z3"], ["T72Z1", "T72Z2", "T72Z3"]]
STAGE_HEADER = "CK → T24 → T48 → T72"

FONT_CN = fm.FontProperties(fname="/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
FONT_LAT = fm.FontProperties(family="Liberation Sans")
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "Droid Sans Fallback"]
matplotlib.rcParams["svg.fonttype"] = "path"
matplotlib.rcParams["axes.unicode_minus"] = False


def fp_for(text):
    """中文文本用 Noto CJK，拉丁文本用 Arial 代渲染字体。"""
    return FONT_CN if any("\u4e00" <= c <= "\u9fff" or c in "（）；，·→" for c in text) else FONT_LAT


def species_of(name):
    for p in SP_PREFIXES:
        if name.startswith(p + "_"):
            return p
    return "At"


def label_of(name):
    sp = species_of(name)
    short = name.split("_", 1)[1] if "_" in name else name
    return "%s %s" % (SP_CN.get(sp, "其他"), short)


def tree_layout(tree):
    """矩形树布局：x = 累积 sqrt(枝长) 压缩；y = 叶序号，内部节点取中点。"""
    x, y = {}, {}
    def cx(node, px=0.0):
        x[node] = px
        for ch in node.clades:
            cx(ch, px + math.sqrt(max(ch.branch_length or 0.0, 0.0)))
    cx(tree.root)
    for i, leaf in enumerate(tree.get_terminals()):
        y[leaf] = float(i)
    def cy(node):
        if node.is_terminal():
            return y[node]
        ys = [cy(ch) for ch in node.clades]
        y[node] = (min(ys) + max(ys)) / 2.0
        return y[node]
    cy(tree.root)
    return x, y, tree.get_terminals()


def load_tier(path):
    """分级表：TSV 含 gene_id / tier 列；gene_id 取末段并去 .p1 版本号。"""
    tier = {}
    with open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            base = r["gene_id"].split("/")[-1].split(".")[0]
            t = r["tier"]
            tier[base] = "T1" if t.startswith("T1") else ("T2" if t.startswith("T2") else "other")
    return tier


def load_expr(path, stage_cols=STAGE_COLS):
    """表达表：TSV 含 id 列 + 各阶段重复列；按重复数取均值。"""
    expr = {}
    with open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gid = r["id"].split("/")[-1].split(".")[0]
            try:
                expr[gid] = [sum(float(r[c]) for c in grp) / len(grp) for grp in stage_cols]
            except Exception:
                pass
    return expr


def draw_one(treefile, out_base, tier, expr, title, root_label, stage_cols=STAGE_COLS):
    """画一棵树并输出 <out_base>.svg / <out_base>.png；返回叶数。"""
    if not os.path.exists(treefile):
        print("SKIP: no treefile %s" % treefile)
        return 0
    tree = Phylo.read(treefile, "newick")
    x, y, leaves = tree_layout(tree)
    maxx = max(x.values()) or 1.0
    n = len(leaves)

    fig_h = max(5.6, n * 0.30 + 3.0)
    fig = plt.figure(figsize=(FIG_W, fig_h), dpi=150)
    ax_t = fig.add_axes(AX_T)
    ax_l = fig.add_axes(AX_L)
    ax_i = fig.add_axes(AX_I)
    for ax in (ax_t, ax_l, ax_i):
        ax.set_ylim(-0.6, n + 1.0)
        ax.axis("off")
    ax_t.set_xlim(-maxx * 0.09, maxx * 1.03)
    ax_l.set_xlim(0, 1)
    ax_i.set_xlim(0, 1)

    # ---- 树枝 ----
    lw_main = 1.35
    def branch(node, parent_x, parent_y, depth=0):
        for ch in node.clades:
            xx, yy = x[ch], y[ch]
            col = "#374151" if depth < 1 else "#4b5563"
            ax_t.plot([parent_x, xx], [yy, yy], color=col,
                      lw=lw_main if depth < 2 else 1.0, solid_capstyle="round", zorder=1)
            if ch.clades:
                cys = [y[c] for c in ch.clades]
                ax_t.plot([xx, xx], [min(cys), max(cys)], color=col,
                          lw=lw_main if depth < 2 else 1.0, solid_capstyle="round", zorder=1)
                if ch.confidence is not None and ch.confidence >= 70:
                    # 支持率浮在枝线上方：offset points 与图幅无关
                    ax_t.annotate("%.0f" % ch.confidence, xy=(xx, y[ch]),
                                  xytext=(-3, 3), textcoords="offset points",
                                  ha="right", va="bottom", fontsize=5.5,
                                  color="#8a93a0", fontproperties=FONT_LAT, zorder=3)
            branch(ch, xx, yy, depth + 1)
    rx, ry = x[tree.root], y[tree.root]
    branch(tree.root, rx, ry, 0)
    ax_t.plot([rx, rx], [min(y[c] for c in tree.root.clades),
                         max(y[c] for c in tree.root.clades)],
              color="#374151", lw=lw_main, zorder=1)

    # ---- 叶：点 + 标签 + 本底 + sparkline ----
    for leaf in leaves:
        name = leaf.name or ""
        sp = species_of(name)
        if sp == SP_PREFIXES[0]:   # 核心物种按分级着色
            base = name.split("_", 1)[1]
            col = COL_TIER[tier.get(base, "other")]
        else:
            col = COL_SP.get(sp, COL_SP["Ath"])
        ax_t.plot([x[leaf], maxx * 1.01], [y[leaf], y[leaf]], color=col, lw=0.8, alpha=0.8, zorder=2)
        ax_t.plot(x[leaf], y[leaf], "o", ms=4.0 if sp == SP_PREFIXES[0] else 3.0, color=col, zorder=4)
        lab = label_of(name)
        ax_l.text(0.02, y[leaf], lab, ha="left", va="center", fontsize=6.6,
                  color=col if sp == SP_PREFIXES[0] else "#4b5563",
                  fontproperties=fp_for(lab),
                  fontweight="bold" if sp == SP_PREFIXES[0] else "normal", zorder=4)
        if sp == SP_PREFIXES[0]:
            vals = expr.get(base, [np.nan] * 4)
            basal = vals[0]
            txt = "%.1f" % basal if not np.isnan(basal) else "NA"
            ax_i.text(0.03, y[leaf], txt, ha="left", va="center", fontsize=6.4,
                      color=col, fontproperties=FONT_LAT, fontweight="bold", zorder=4)
            if all(not np.isnan(v) for v in vals):
                vmin, vmax = min(vals), max(vals)
                span = (vmax - vmin) if vmax > vmin else 1.0
                ys = [y[leaf] + ((v - vmin) / span - 0.5) * 0.62 for v in vals]
                ax_i.plot(SPARK_X, ys, color=col, lw=1.35, marker="o", ms=2.9,
                          alpha=0.92, zorder=3)
                ax_i.plot([SPARK_X[0], SPARK_X[-1]], [y[leaf], y[leaf]],
                          color="#e5e7eb", lw=0.6, zorder=1)

    # ---- 列头（下移避开副标题） ----
    hy = n + HEAD_Y_OFFSET
    ax_l.text(0.02, hy, "基因", ha="left", va="bottom", fontsize=8.0,
              color="#374151", fontproperties=FONT_CN, fontweight="bold")
    ax_i.text(0.03, hy, "本底", ha="left", va="bottom", fontsize=8.0,
              color="#374151", fontproperties=FONT_CN, fontweight="bold")
    ax_i.text(SPARK_X[0], hy, STAGE_HEADER, ha="left", va="bottom",
              fontsize=7.6, color="#374151", fontproperties=FONT_CN, fontweight="bold")

    # ---- 标题 / 副标题 ----
    fig.text(0.033, 0.975, title, ha="left", va="top", fontsize=12.5,
             color="#111827", fontproperties=fp_for(title), fontweight="bold")
    sub = ("ML (LG+G4) · UFBoot1000（≥70 标于节点） · %s定根 · 枝长 √ 压缩仅改善显示\n"
           "本底 = CK 三重复均值（TPM 量级）；折线 = %s 各基因 min-max 归一化相对趋势 · 仅核心物种标注"
           % (root_label, STAGE_HEADER))
    fig.text(0.033, 0.945, sub, ha="left", va="top", fontsize=7.4,
             color="#6b7280", fontproperties=fp_for(sub), linespacing=1.45)

    # ---- 左下：比例尺 + 3 列聚拢图例（fig 级坐标） ----
    sc = Line2D([0.035, 0.095], [0.098, 0.098], transform=fig.transFigure,
                color="#4b5563", lw=2.0)
    fig.add_artist(sc)
    fig.text(0.100, 0.098, "0.04 替换/位（枝长√压缩）", va="center", fontsize=6.4,
             color="#4b5563", fontproperties=fp_for("0.04 替换/位（枝长√压缩）"))
    x0, step_x, step_y = 0.035, 0.155, 0.024
    for i, (txt, col) in enumerate(LEGEND):
        xx = x0 + (i % 3) * step_x
        yy = 0.068 - (i // 3) * step_y
        fig.add_artist(Line2D([xx, xx + 0.016], [yy, yy],
                              transform=fig.transFigure, color=col,
                              lw=3.0, solid_capstyle="round"))
        fig.text(xx + 0.020, yy, txt, va="center", fontsize=6.3,
                 color=col, fontproperties=fp_for(txt))

    fig.savefig(out_base + ".svg", format="svg", bbox_inches="tight", facecolor="white")
    fig.savefig(out_base + ".png", format="png", dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", help="单个 treefile")
    ap.add_argument("--tree-dir", help="树目录，与 --families 配合读 <fam>.treefile")
    ap.add_argument("--families", default="", help="逗号分隔的家族名列表")
    ap.add_argument("--out", help="单树输出前缀（默认 figures/tree_<fam>_annotated）")
    ap.add_argument("--out-dir", default="figures", help="多树输出目录")
    ap.add_argument("--tier", required=True, help="分级 TSV")
    ap.add_argument("--expr", required=True, help="表达 TSV")
    ap.add_argument("--title", default="有根系统树 · 分级与本底表达响应")
    ap.add_argument("--root", default="外类群", help="定根说明文字")
    args = ap.parse_args()

    tier = load_tier(args.tier)
    expr = load_expr(args.expr)
    print("annotation: %d tiered, %d expression profiles" % (len(tier), len(expr)))

    if args.tree:
        out = args.out or os.path.join(args.out_dir, "tree_annotated")
        n = draw_one(args.tree, out, tier, expr, args.title, args.root)
        print("%s: %d tips -> %s.{svg,png}" % (args.tree, n, out))
    else:
        for fam in [f.strip() for f in args.families.split(",") if f.strip()]:
            tf = os.path.join(args.tree_dir, fam + ".treefile")
            out = os.path.join(args.out_dir, "tree_%s_annotated" % fam)
            n = draw_one(tf, out, tier, expr,
                         "%s  %s" % (fam, args.title), args.root)
            print("%s: %d tips -> %s.{svg,png}" % (fam, n, out))


if __name__ == "__main__":
    main()
