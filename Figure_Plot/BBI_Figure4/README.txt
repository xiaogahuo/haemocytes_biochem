Figure 4 V5  |  A–E 完整复绘包
完整解压，进入 Figure4 文件夹。Python 3.9 以上，仅用标准库。SVG 无需额外软件，导出 PDF 和 600 dpi PNG 需安装 Inkscape 并加入 PATH。字体 Arial 或 Liberation Sans。
整图    python3 Figure4.py
单图    python3 panel_B.py
        python3 panel_C.py
        python3 panel_D.py
        python3 panel_E.py
任意命令加 --svg-only 可只生成 SVG。整图和分图分别写入 export。不要单独移动脚本，common.py 提供排版、读表和导出功能。
默认读 data/，已包含上传的四个 A 文件及定稿绘图表。若改用服务器上的 A 数据，运行
python3 Figure4.py --regions /data/UKBioBank/bed_Data/Hae_Biochem_Clusterings_NUM2/Figure4_regions
B–E 始终读取本包 data 下的 CSV。脚本加载时打印文件路径。请保留列名及行序。
A  panel_A.py，A_leads.csv、SMD/ESD 的 .tsv.gz 和重复记录报告。原始行未删除。仅绘图暂排除 rs146064640 的 4 条冲突记录，见 export/SMD_excluded.tsv，投稿前核对上游结果。
B  panel_B.py，B_locus.csv、B_genes.csv、B_matrix.csv，另读 A_leads.csv 核对主位点。336 个组合包含 176 个无记录格。full_source_row 标识 TWAS 或 SMR 完整表行号。
C  panel_C.py，C_sets.csv，3 个基因集，12 个基因。1 表示属于该基因集。
D  panel_D.py，D_eqtl.csv，10 个组织的 NES 和 P 值。
E  panel_E.py，E_pwas.csv，4 组蛋白关联与共定位结果。灰段为 1−PP4−PP3，吸收原表四舍五入余量。
B–E 为实际作图所用提取表，不包含上游全库。source_row 等字段以当时表号为准。来源文件指纹见 QC/source_hashes.txt。
核查    python3 verify.py
核对随包 A 原记录与绘图、排除记录及 SVG 点坐标，并比较数据和 SVG 与本次交付的指纹。默认针对随包数据，若更换数据、修改版式或文件换行符，指纹可能不同。不能替代核对原始统计结果。修改前保留原包。不要将带个体或受限数据的目录公开上传。
