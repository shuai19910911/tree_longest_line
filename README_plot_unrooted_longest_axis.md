# tree_longest_line
# 无根树最长枝作为轴绘制进化树

![结果图示例](p_dis_2_longest_axis.png)



# `plot_unrooted_longest_axis.py` 使用说明

## 1. 脚本用途

`plot_unrooted_longest_axis.py` 用于读取一个 `Newick` 格式的进化树文件，并生成一种“以最长两末端为横轴”的无根树可视化图。

这个脚本的核心思想是：

- 先在整棵树中寻找加权距离最远的一对末端样本。
- 将这对末端之间的路径作为图中的主横轴。
- 其他分支不作为定根依据，只作为挂接在主横轴上下两侧的侧枝进行展示。

因此，这个脚本**不是在画有根树**，也**不是进行中点定根**。它只是借用了“最长两末端”这个概念来组织无根树的显示方式，从而让图形更容易解释和比较。

---

## 2. 图中信息表示什么

脚本生成的图主要包含以下信息：

- 最长两末端样本名称。
- 最长两末端之间的总距离。
- 这两末端之间主路径上的刻度。
- 主路径上每一段分支对应的样本数量。
- 主路径上每一段分支切开后，两侧分别包含哪些样本 ID。
- 侧枝在主轴上下展开，用于保留无根树的整体结构。

### 主路径上的样本数量

主路径上一段分支的“样本数量”不是该分支自身携带的某种原始属性，而是按“切开该分支后，两侧分别包含多少终端样本”来计算的。

可以通过 `--count-mode` 控制显示方式：

- `split`：显示两侧样本数，例如 `12|87`
- `minor`：只显示较小一侧的样本数
- `major`：只显示较大一侧的样本数

其中 `split` 最适合保留完整信息，也是默认推荐方式。

---

## 3. 输入与输出

### 输入文件

- 支持 `Newick` 格式树文件，例如：`p_dis_2.nwk`

### 输出文件

- 可以输出为 `PNG`
- 可以输出为 `PDF`
- 如果输出主文件是 `PNG`，并加上 `--also-pdf`，则会同时额外生成同名 `PDF`
- 每次运行后，还会自动输出主轴分支样本信息文件：
  - `*_backbone_branch_samples.tsv`
  - `*_backbone_branch_samples.txt`

例如：

- `--output "p_dis_2_longest_axis.png"`
- `--output "p_dis_2_longest_axis.pdf"`
- 如果输出为 `p_dis_2_longest_axis.pdf`，则会额外生成：
  - `p_dis_2_longest_axis_backbone_branch_samples.tsv`
  - `p_dis_2_longest_axis_backbone_branch_samples.txt`

---

## 4. 运行环境

脚本依赖以下 Python 包：

```bash
pip install biopython matplotlib
```

如果你使用的是 conda 环境，也可以在你自己的环境中安装后直接运行。

---

## 5. 基本用法

### 5.1 生成 PNG

```bash
python plot_unrooted_longest_axis.py --input "p_dis_2.nwk" --output "p_dis_2_longest_axis.png" --tick-step 0.01 --count-mode split
```

### 5.2 直接生成 PDF

```bash
python plot_unrooted_longest_axis.py --input "p_dis_2.nwk" --output "p_dis_2_longest_axis.pdf" --tick-step 0.01 --count-mode split
```

运行后除了 `PDF` 图文件外，还会自动得到主轴分支样本清单文件。

### 5.3 同时生成 PNG 和 PDF

```bash
python plot_unrooted_longest_axis.py --input "p_dis_2.nwk" --output "p_dis_2_longest_axis.png" --tick-step 0.01 --count-mode split --also-pdf
```

---

## 6. 常用参数说明

### 必需参数

- `--input`
  - 输入的 `Newick` 树文件路径

### 输出相关

- `--output`
  - 输出图文件路径
  - 后缀可以是 `.png` 或 `.pdf`

- `--also-pdf`
  - 当 `--output` 为 PNG 时，额外生成同名 PDF

### 刻度相关

- `--tick-step`
  - 主横轴刻度间隔
  - 例如 `0.01`

- `--tick-values`
  - 手动指定刻度位置，多个值用英文逗号分隔
  - 例如：`0,0.02,0.04,0.06,0.08`
  - 如果设置了这个参数，则优先于 `--tick-step`

### 样本数显示方式

- `--count-mode`
  - 可选：`split`、`minor`、`major`
  - 默认：`split`

### 主路径分支长度标签

- `--backbone-length-mode`
  - 控制主路径上每段分支长度是否显示
  - 可选：
    - `auto`：自动判断，主路径分支太多时自动隐藏长度标签，避免图过挤
    - `show`：始终显示
    - `hide`：始终隐藏

### 侧枝显示密度与布局

- `--side-min-length-ratio`
  - 控制侧枝最小可视高度占最长两末端总长度的比例
  - 当很多分支长度为 0 或很小时，这个参数能避免侧枝全部塌到主轴上

- `--subtree-min-width-ratio`
  - 控制侧枝最小横向展开宽度

- `--subtree-max-width-ratio`
  - 控制侧枝最大横向展开宽度
  - 值越小，越能防止某个大分支把整张图横向拉得太宽

### 文字与图尺寸

- `--figsize`
  - 输出图尺寸，格式为 `宽,高`
  - 例如：`24,9`

- `--dpi`
  - 输出分辨率
  - 对 PNG 有影响
  - 对 PDF 影响较小，因为 PDF 主要是矢量输出

- `--label-font-size`
  - 主轴标注字体大小

- `--tip-font-size`
  - 末端标签字体大小

- `--line-width`
  - 树枝线条粗细

### 其他开关

- `--show-tip-labels`
  - 显示所有末端标签
  - 如果样本很多，不建议默认开启，否则容易过密

- `--hide-backbone-counts`
  - 隐藏主路径上的样本数量标签

---

## 7. 推荐命令

### 推荐 1：日常查看，输出 PNG

```bash
python plot_unrooted_longest_axis.py --input "p_dis_2.nwk" --output "p_dis_2_longest_axis.png" --tick-step 0.01 --count-mode split
```

适合快速查看结果。

### 推荐 2：论文或汇报排版，输出 PDF

```bash
python plot_unrooted_longest_axis.py --input "p_dis_2.nwk" --output "p_dis_2_longest_axis.pdf" --tick-step 0.01 --count-mode split --backbone-length-mode auto
```

适合保留清晰矢量图。

### 推荐 3：如果想同时保留 PNG 和 PDF

```bash
python plot_unrooted_longest_axis.py --input "p_dis_2.nwk" --output "p_dis_2_longest_axis.png" --tick-step 0.01 --count-mode split --also-pdf
```

---

## 7.1 主轴分支样本文件说明

脚本会自动输出两个便于查阅的本地文件。

### `*_backbone_branch_samples.tsv`

适合用 Excel、WPS、R 或 Python 继续分析。

主要字段包括：

- `branch_index`
  - 主轴上第几个分支，从左到右编号

- `axis_start`
  - 该分支在主轴上的起始坐标

- `axis_end`
  - 该分支在主轴上的终止坐标

- `axis_mid`
  - 该分支在主轴上的中点坐标

- `branch_length`
  - 该主轴分支本身的长度

- `left_count`
  - 切开该分支后，左侧终端样本数量

- `right_count`
  - 切开该分支后，右侧终端样本数量

- `left_samples`
  - 左侧所有样本 ID，逗号分隔

- `right_samples`
  - 右侧所有样本 ID，逗号分隔

### `*_backbone_branch_samples.txt`

适合直接人工阅读。每个主轴分支会单独列出：

- 主轴区间
- 分支长度
- 左右两侧样本数量
- 左右两侧的样本 ID 列表

如果你主要是“想看某一段主轴两边到底有哪些样本”，优先查看这个 `TXT` 文件会更直观。

---

## 8. 结果解读建议

生成的图中，最重要的是中间那条红色主轴。

- 左右两端分别是最长的两末端样本。
- 红色主轴上的刻度表示这两个末端之间的距离坐标。
- 主轴上的数字标签表示每一段主路径分支切开后，两侧各有多少样本，或者显示较小/较大一侧样本数，具体由 `--count-mode` 决定。
- 本地导出的 `*_backbone_branch_samples.tsv` 和 `*_backbone_branch_samples.txt` 可以用来查看这些数字背后具体对应哪些样本。
- 蓝色和绿色的侧枝表示其余样本群在主轴不同位置的挂接关系。

阅读时，建议优先关注：

- 最长两末端是谁
- 主轴总长度是多少
- 主轴不同位置对应的样本分裂规模
- 大侧枝主要挂接在哪些主轴区间

---

## 9. 适合 PDF 的原因

脚本已对 PDF 输出做了专门设置：

- 使用矢量输出，放大后边线和文字更清晰
- 已设置 `pdf.fonttype = 42`
- 适合后续插入 `PPT`、`Word` 或论文排版软件

如果你需要做正式图件，优先建议输出 `PDF`。

---

## 10. 常见问题

### 10.1 为什么这不是中点定根树？

因为脚本没有重新定义根位置，也没有把树按中点定根后的方式重新绘制。

这里仅仅是借用了“最长两末端”来定义一条主横轴，使图更容易展示与说明。整体表达仍然是无根树思路。

### 10.2 为什么有时看不到主路径上每段分支长度？

因为默认 `--backbone-length-mode auto` 会在主路径过密时自动隐藏长度标签，避免一串小数字把图挤满。

如果你确实需要全部显示，可以手动指定：

```bash
python plot_unrooted_longest_axis.py --input "p_dis_2.nwk" --output "p_dis_2_longest_axis.pdf" --tick-step 0.01 --count-mode split --backbone-length-mode show
```

### 10.3 为什么侧枝看起来被压缩了？

这是脚本的有意设计。因为这个图的重点是突出“最长两末端构成的主轴”，所以侧枝会进行横向压缩，防止它们把主轴挤到图边缘。

如果想让侧枝展开更宽，可以适当调大：

- `--subtree-min-width-ratio`
- `--subtree-max-width-ratio`

### 10.4 如果图还是太挤怎么办？

可以优先尝试：

```bash
python plot_unrooted_longest_axis.py --input "p_dis_2.nwk" --output "p_dis_2_longest_axis.pdf" --tick-step 0.01 --count-mode split --figsize 28,10 --backbone-length-mode hide
```

也可以关闭全部末端标签，或者只保留样本数而不显示主路径长度。

### 10.5 如何查看主轴每个分支都有哪些样本？

运行脚本后，直接查看自动生成的：

- `*_backbone_branch_samples.tsv`
- `*_backbone_branch_samples.txt`

其中：

- `TSV` 适合筛选、排序、再分析
- `TXT` 适合直接阅读

---

## 11. 建议的工作流程

对于样本数较多的树，建议按下面方式使用：

1. 先生成 PNG，快速检查整体布局是否合理。
2. 确认布局后，再生成 PDF。
3. 如果主轴标签太密，优先使用 `--backbone-length-mode auto` 或 `hide`。
4. 如果侧枝太宽，减小 `--subtree-max-width-ratio`。
5. 如果侧枝太扁，增大 `--side-min-length-ratio`。

---

## 12. 脚本文件位置

当前说明文件对应的脚本为：

- `plot_unrooted_longest_axis.py`

如果后续你继续修改脚本参数，建议同步更新本说明文件。
