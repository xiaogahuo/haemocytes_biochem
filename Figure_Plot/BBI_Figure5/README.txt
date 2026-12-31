BBI  |  Figure 5 V7  |  本地复绘

先完整解压交接包，打开 03_local 文件夹，在这里启动终端。保留脚本及三个 CSV 的原名和相对位置。
脚本只读取汇总结果，不访问网络，无需原始个体数据、模型训练或重新抽样。

运行
  Windows                 py -3 figure5.py
  macOS / Linux           python3 figure5.py
  已配置 python 命令时     python figure5.py

Python 3.9 或以上，无需安装第三方 Python 包。默认用 Inkscape 1.x 导出 PNG 和 PDF。
若未识别 Inkscape，可指定可执行文件，例如
  py -3 figure5.py --inkscape "C:\Program Files\Inkscape\bin\inkscape.exe"
  python3 figure5.py --inkscape "/Applications/Inkscape.app/Contents/MacOS/inkscape"
仅需可编辑 SVG 时，可跳过 Inkscape
  python figure5.py --svg-only

输出
  export/BBI_Figure5_V7.svg   可编辑矢量图，文字可修改
  export/BBI_Figure5_V7.png   600 dpi，4252 × 5948 像素
  export/BBI_Figure5_V7.pdf   单页矢量图
再次运行会覆盖 export 中的同名输出。修改前请另存副本。字体优先 Arial，缺失时使用 Liberation Sans。
参考环境为 Python 3.12 和 Inkscape 1.4。系统字体或渲染版本不同可能引起轻微字距差异。

数据与校对
  A_performance.csv  36 格。6 组预测变量 × 3 项任务 × 有无 PRS。全样本测试集的三列共用 80,110 名对照。
  B_subgroups.csv    54 格。19 项指标加相应协变量，按人群限制、性别、任务及有无 PRS 分层。
                     B 的全样本 Overall 与 A 的末行有 6 格重合。区间为 1,000 次分层 bootstrap
                     得到的各模型 AUC 的 95% CI，不能用作配对 ΔAUC 的置信区间。
  C_shap.csv         90 根柱，30 个空心圆。柱长取 full_mean_abs_shap。仅在 show_circle=1 时，
                     用 biomarker_only_mean_abs_shap 定位圆心。圆来自每项任务 61 指标模型的前 10 名。
                     三份前 10 名合并去重得到 19 项指标。协变量和 PRS 对应的空白字段代表不适用。

A、B 的来源见 04_data 中的 CatBoost_test_B1000.csv 和补充表 S15，C 见 S14。人数按测试集计算。
若提示数据不一致，请先从原压缩包恢复三个 CSV。直接用 Excel 另存可能改变小数精度或列格式。
