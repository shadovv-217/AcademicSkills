---
name: phylo-annotated-tree-figure
description: 绘制"有根矩形系统树 + 分级着色 + 右侧本底表达数字 + 四阶段时序折线（sparkline）+ 左下聚拢图例"的科研级注释树图，并按用户审美反馈灵活微调布局（树宽、列间距、折线宽度、图例位置、去除右侧空白、支持率数字浮在线上方）。当用户要求"按 tree_MAH1_annotated.png 样式做树图""进化树旁边加表达量/折线""图例放左下角并聚拢""折线再窄到 1/3""列间距减半""右侧空白去掉""分支数字压线"等需求时使用。输出 SVG 与 600 dpi PNG，中文/英文混排统一 Arial 优先。
agent_created: true
---

# Phylo Annotated Tree Figure

## Overview

把 IQ-TREE 输出的 `.treefile` 渲染成"树 + 基因标签 + 本底表达 + 阶段响应折线"的四栏信息图，并提供一套可迭代的审美调参规则：任何一处宽度或间距的改动都必须换算到 fig/axes 坐标，保持文字与折线的**物理尺寸**稳定，避免右侧留白或元素重叠。

## When to use

- 用户要求仿 `tree_MAH1_annotated.png` 一类"树旁带表达数字与折线"的注释树图。
- 用户给出具体的布局修改指令：树栏收窄、基因/本底列间距调整、折线宽度按比例缩放、图例聚拢/移位、支持率数字位置、去掉画面空白。
- 需要同一套样式批量出多棵家族树（GH3/ASB/WOX 等），并要求 SVG + 600 dpi PNG。

## Workflow

1. **准备输入**
   - 树：`*.treefile`（IQ-TREE 输出；**不要用 `.contree`**，低支持节点塌陷后支持率数值会错位）。
   - 分级表：TSV，含 `gene_id` 与 `tier`（T1/T2/其他）列，读取用 `encoding="utf-8-sig"` 防 BOM。
   - 表达表：TSV，含基因 ID 与四个阶段的重复列；按三重复均值计算本底值，四阶段各基因 min-max 归一化后画 sparkline。
2. **调用绘图模板** `scripts/draw_annotated_tree.py`（或复制后按项目改写数据加载函数），一次生成 SVG + 600 dpi PNG。
3. **按审美反馈调参**：查 `references/aesthetic_tuning.md` 的"需求 → 参数"表和坐标换算公式，**不要直接改 figsize 或单个坐标**，按物理尺寸守恒的原则重算整组参数。
4. **出图后必做检查**：① 支持率数字不压枝线；② 右侧无大片空白；③ 列头不与副标题重叠；④ 图例 3 列聚拢且文字不重叠；⑤ 中文非方框（Noto CJK + `svg.fonttype="path"`）。
5. 批量任务再生成内嵌 SVG 的 HTML 图集，便于一次预览全部家族。

## 核心审美规范（最终版参数）

| 元素 | 参数 | 说明 |
|------|------|------|
| 画布 | `figsize=(8.2, max(5.6, n*0.30+3.0))` | 宽度按内容右端收窄，不留右侧空白；高度随叶数增长 |
| 三栏 axes | `[0.033,0.115,0.428,0.805]`（树）/ `[0.474,0.115,0.144,0.805]`（标签）/ `[0.618,0.115,0.330,0.805]`（本底+折线） | 树/标签物理宽 3.51″/1.18″，与上一版相同；第三栏只覆盖内容区 |
| 枝长 | `sqrt(branch_length)` | 仅改善显示；副标题注明"枝长 √ 压缩" |
| 支持率 | `ax_t.annotate(..., xytext=(-3,3), textcoords="offset points", va="bottom")`，仅标 ≥70 | 用 points 偏移，数字浮在线上方，与图幅无关 |
| 折线 | `spark_x=[0.30,0.42,0.54,0.66]`（第三栏内相对坐标） | 物理宽约 0.9″；min-max 归一化，只画核心物种 |
| 列头 | `y=n+0.18` | 下移避开副标题行 |
| 图例 | fig 坐标 3 列 grid：`x0=0.035, step_x=0.155, step_y=0.024, y0=0.068` | 左下聚拢；比例尺在 `y=0.098` |
| 字体 | 含中文文本用 `FontProperties('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')`；拉丁用 `Liberation Sans`（Arial 代渲染）；`svg.fonttype="path"` | matplotlib 中英混排必须显式传 FontProperties |

## 调参原则（关键）

- **物理尺寸守恒**：改 fig 宽度时，axes 的 fig 比例 = 目标物理英寸 / fig 宽度；栏内坐标 = 目标物理位置 / 该栏物理宽度。先确定"内容实际用到哪里"，再收窄画布，不要让空栏撑大图幅。
- **折线宽度按比例缩放**：先算上一版物理宽 = `span × ax_w_frac × fig_w`，再在新栏内反算 `span`。
- **列间距减半**：收窄标签栏宽度即可，本底栏起点随之左移，右边界保持不变。
- **文字压线** → 用 `annotate` + `textcoords="offset points"`，不要用数据坐标 `text`。
- **图例聚拢**：用 fig 级 `Line2D + fig.text` 做 3 列 grid，不依赖 axes 坐标，缩放画布时单独重算。

详细换算公式、迭代历史与踩坑见 `references/aesthetic_tuning.md`。

## Resources

- `scripts/draw_annotated_tree.py`：通用注释树绘图模板（CLI + 可 import 的 `draw_one`），含配色、字体、布局、调参常量区。
- `references/aesthetic_tuning.md`：审美调参速查表、坐标换算公式、布局迭代历史与踩坑清单。
- `examples/tree_GH3_annotated.png`：定稿成品示例图（GH3 家族，32 叶；SVG + 600 dpi PNG 中的 PNG），展示最终版布局。
