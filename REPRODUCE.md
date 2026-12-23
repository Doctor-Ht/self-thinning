# 复算与排版

[首页](README.md) · [主要笔记](papers/scaling-and-survival.pdf) · [初稿](papers/local-competition.pdf)

这些步骤用于重算 astra6.3 推导过程中附带的数值结果。程序能够运行不能证明数学结论正确。所有命令从仓库根目录开始，重算会更新同名输出文件。请保留 Python 的断言检查。

## 直接使用已保存的模拟

Python 3.10 以上，仅需标准库。

```bash
python simulations/check.py
python simulations/analyze_early.py
```

第一条生成 [pooled.csv](simulations/pooled.csv)、[fits.csv](simulations/fits.csv) 和 [voter_check.csv](simulations/voter_check.csv)。第二条只更新[初稿的汇总表](simulations/early/)。

- 每组 16 次重复，每次 33 个时间点。平均质量按所有重复的总活质量除以总活点数。部分参数组共用随机种子。
- 原始文件中 alpha 对应距离指数 z，bias 对应强弱偏向 b。L 是周期区域边长，初始密度、单位资源输入和风险系数均为 1。
- fits.csv 中 lo 和 hi 为特征长度的区间端点。主表取 8 至 32 的 9 个时间点。m_n 为对数平均质量对对数密度的合并斜率，n_time 是对数密度对对数时间的斜率。fits_sd 是单独拟合每次重复后所得斜率的样本标准差。
- 早期和晚期的拟合可能不同。例如二维 z 为 0.5 时，该窗口中质量对密度的斜率约为 −1.268，密度对时间的斜率却只有 −2.280，距离候选渐近值 −4 还很远。
- voter_check.csv 用泊松跳数分解比较一维随机游走面积与闭式的数值。高维投票者部分只含理论推演。

## 从种子重新模拟

安装 Node.js 18 或更新版本，无需 npm 包。大地块模拟比直接计算汇总表耗时。全部命令在仓库根目录执行。

```bash
node simulations/previous.js 384 16 previous.csv
node simulations/plane.js 256
node simulations/plane.js 512
node simulations/line.js
python simulations/check.py
python simulations/analyze_early.py
```

| 输入文件 | 场景 | 重复次数 |
| --- | --- | --- |
| [previous.csv](simulations/previous.csv) | 二维，z 取 1 和 0.5，L 为 384 | 32 |
| [plane256.csv](simulations/plane256.csv) | 二维，z 为 2，L 为 256 | 16 |
| [plane512.csv](simulations/plane512.csv) | 二维，z 为 2，L 为 512 | 16 |
| [line.csv](simulations/line.csv) | 一维，z 为 2，b 取 0 和 0.5 | 32 |

所有数据均为模型生成。程序按事件推进，用风险上界抽取候选时刻，再按当时的个体质量接受或拒绝。死亡时移除该个体的全部旧质量，后续资源由附近活点重新分配。

## 图与 PDF

矢量插图已随附。只重新编译 PDF 时可以略过 Python 绘图。生成插图需 NumPy、ReportLab 和 Windows 系统字体。主图脚本还会更新 [control.csv](simulations/control.csv)，其中存活曲线相同，历史份额按两套规则计算。初稿脚本需要先运行 analyze_early.py。

```bash
python papers/source/plot.py
python papers/early/figures.py
pdftoppm -singlefile -scale-to 1550 -png papers/source/history.pdf figures/history
pdftoppm -singlefile -scale-to 1480 -png papers/early/local.pdf figures/competition
```

使用带 ctex 的 XeLaTeX 和 Windows 字体编译两次以更新书签。下列 PowerShell 命令输出到各自源码目录，不覆盖已发布的 PDF。

```powershell
Push-Location -LiteralPath papers/source
xelatex -no-shell-escape -halt-on-error report.tex
xelatex -no-shell-escape -halt-on-error report.tex
Pop-Location
Push-Location -LiteralPath papers/early
xelatex -no-shell-escape -halt-on-error note.tex
xelatex -no-shell-escape -halt-on-error note.tex
Pop-Location
```
