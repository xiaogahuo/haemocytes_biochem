Figure 3 ｜ 先解压，Windows 在本文件夹地址栏输入 cmd 回车
1. Python 3.10+，首次安装依赖
python -m pip install -r requirements.txt
2. 样例复现
python Figure3_final.py
3. 正式数据（两份原格式 GWAS + 同一 GRCh37 坐标表）
python Figure3_final.py --smd "0_VS_1_gwas_summary.txt.gz" --esd "0_VS_2_gwas_summary.txt.gz" --map "cohort.bim"
也可把这三个文件按上述名称放在本文件夹，双击 run_full.bat。若 GWAS 自带 chr、bp，去掉 --map 参数。路径有空格须加双引号。可指定 --out 保存目录、--table 同版式工作簿。
4. 输出 SVG 无需安装绘图软件。安装 Inkscape 后自动另存 3072×4096 PNG。SVG 的字、线、B/C 图形可编辑，A 大量散点按4倍画幅绘制后抗锯齿缩放至3倍嵌入。首选 Arial，未安装时使用替代字体。命令行无参写入 preview，指定 GWAS 写入 output。重复执行覆盖同名文件，建议不同输入分别指定空目录。

A 输入和检查
原始文件列 snp A1 A2 freq b se p n。仅使用 snp、p 及可选坐标。支持空格、Tab、.csv 及 gzip。先用 chr/bp，再读如 1:846600_CT_C 的坐标，剩余按 ID 与 --map 完全匹配。所有位置均为 GRCh37，1-based，不做版本转换。外部表可为 PLINK .bim（无表头六列）、.map（四列）或有表头的 snp chr bp 三列表，支持 .gz。data/map_example.tsv 仅示范格式，来自 S21，不是全基因组坐标。请使用与 GWAS 匹配的完整坐标源，若多份分染色体 BIM 可按行合并。匹配过程分块并使用磁盘临时索引，预留足够临时空间。映射表中同 ID 多个不同常染色体位置不采用。仅定位作图，不做等位基因翻转或效应重估。
A_QC.csv 列出每组总数、实际绘制数、无效 P、未定位或非1–22号染色体数和各染色体计数。A_SMD.tsv.gz 和 A_ESD.tsv.gz 为绘图明细。P=0 或超范围不画。两组任一染色体缺失或有行被过滤时，正式命令默认写出检查数据并停止。可加 --allow-partial 生成带提示的检查图。覆盖检查不能证明文件完整，请核对总数与输入来源。
预览使用两份 head20k，各567个带坐标的变异。灰底小图重复放大同一批点，横坐标为 Mb，纵坐标为 −log10(P)，与下方染色体编号无关。未用行号推算坐标。完整命令取消放大图。全图同尺度，阈值 5×10⁻⁸。SMD 标 rs199504，ESD 标 rs6936540，仅在 GWAS 中存在、达到阈值且位置与 S21 一致时标记。病例与共享对照数按 S21 沿用参考图，并非示例行数或逐位点 n。
B 读取 S21 的 OR、95% CI、病例间比较人数及 Bonferroni P，横轴为对数尺度。细胞遗传学区带按参考图。rs442282 未做直接比较。
C 读取 S22 三组 rg、各自 FDR q、配对 Δrg 与配对 q。圆点表示各自 q<0.05，黑白仅用于对比。彩色条及加粗数值表示配对 q<0.05。按参考图分组缩写，完整名称见 C.csv。B.csv 和 C.csv 都保留源表数据。替换 GWAS 不改变 B/C。

V2 交接记录
B 中 rs442282 使用浅色以提示未做病例间比较，颜色深浅不代表显著性。C 统一性状字号并校准色阶。以 |rg| > 0.545 选择白点，仅用于显示对比度。与参考图核对 97 个显著圆点（29 白，68 深色），10 项配对差异 q < 0.05。Windows 批处理文件未在 Windows 实机试跑。正式图须以完整 GWAS 及坐标匹配报告复核。
