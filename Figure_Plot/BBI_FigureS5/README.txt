Figure S5   血液指标效应量一致性 | 学生绘图交接说明

一、独立运行
请先完整解压，保留 data 文件夹。在含 FigureS5.py 的目录打开终端，推荐 Python 3.11 或 3.12。
python -m pip install -r requirements.txt
python FigureS5.py
Windows 也可用 py 代替 python。无需手动修改路径，不需要 UKB 个体数据。
换用同结构新版表时可另存输出，例如
python FigureS5.py --input data/new.xlsx --out output_new

二、输入和统计
data/BBI_Supplementary_Tables_1229.xlsx 为原始补充工作簿。仅读 S12，第 3 行表头，A 列匹配指标，H 列为原始分型的 Cohen’s d，O 列为年龄、性别调整后重新聚类的 Cohen’s d。两次效应方向均为对齐后的亚型1减亚型2。脚本不重新聚类，也不对效应量再次做回归调整。
每个点代表一项指标。按完整精度计算 Pearson 和 Spearman 相关，未使用表尾统计文字。两效应量乘积大于0判为同方向，零值不计为同方向。原表应得到 0.873489、0.855843 和 53/61（86.9%）。灰色虚线是 y=x 等值线，并非回归拟合线。
output/points.csv 逐项记录原表行号、分组、两个坐标和方向判断。statistics.json 保存工作簿 SHA256、样本指标数及统计结果。缺失、重复或超出范围时先查数据，不要人为修正坐标。

三、调整外观
data/layout.csv 只管分组和注释。Hematology 为31个蓝绿色圆点，Biochemistry 为30个橙色方块。dx_pt 向右为正，dy_pt 向上为正，单位为磅。两列同时留空即不标注。原图14个标签按设计突出显示，不代表显著性。微调标签请勿修改坐标来源表。
FigureS5.py 顶部可调整颜色、宽度及坐标范围。图宽180 mm，横纵轴等比例，范围 −1.3 至 1.3。优先 Arial，其次 Liberation Sans、DejaVu Sans。更换电脑后需检查字体、引线及标签间距。坐标重叠的点保留原位。
output/FigureS5.svg 为可编辑矢量图，PDF 用于校样，PNG 为300 dpi，TIFF 为600 dpi、LZW 无损压缩。再次运行会覆盖同一输出目录，手动修改过的文件请另存。交接包仅内部使用，投稿单独选择所需图片。
