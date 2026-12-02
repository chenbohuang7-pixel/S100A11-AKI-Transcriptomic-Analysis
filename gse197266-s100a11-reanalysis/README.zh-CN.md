# GSE197266 S100a11 完整分析流程

[English](README.md) · [安装](docs/INSTALLATION.md) · [方法](docs/METHODS.md) · [数据来源](docs/DATA_PROVENANCE.md) · [上传 GitHub](docs/UPLOAD_TO_GITHUB.zh-CN.md)

本仓库提供从 **FASTQ → 真正 UMI counts → QC → 双细胞处理 → 全肾聚类 → PT 筛选/聚类 → 损伤状态确认 → pseudobulk → edgeR → 图片与报告** 的统一代码。

**当前状态：代码和本地合成数据软件测试已完成；真实 FASTQ 比对及更正后的生物学分析尚未完成。GitHub CI 已配置，上传后才会触发首次托管运行。仓库不包含可用于投稿的新统计结果。**

## 数据入口

GEO 的 `RNA_data` 文件含标准化小数。此前将其截断成整数的对象不是原始 UMI，相关旧计数模型结果不能继续使用。本代码从 Cell Ranger UMI 输出重新开始，保留来源和哈希。详见[数据来源说明](docs/DATA_PROVENANCE.md)。

## 使用方式

在 Linux/WSL/服务器准备 Python 3.12、R、Cell Ranger 5.0.1 和真实 GRCm38 参考。

```bash
python -m pip install -r requirements.txt
Rscript scripts/install_r_dependencies.R
python run_analysis.py --stage preflight
python run_analysis.py --stage plan
```

填写 `config.json` 的参考路径、参考版本说明、读段角色核验和软件路径，再执行：

```bash
python run_analysis.py --config config.json --stage all --execute
```

没有 `--execute` 时仅显示计划。FASTQ 压缩文件约 291.5 GB，不包含在代码仓库中。

流程有两个科学注释步骤：

1. 全肾聚类后，根据谱系标记和 UMAP 填写 `annotation.pt_kidney_clusters`，再运行 `--stage pt --execute`。
2. PT 聚类后，根据损伤/成熟状态标记填写 `annotation.injury_pt_clusters`，再运行 `--stage statistics --execute`。

不自动沿用旧 Cluster 1，也不单凭 S100a11 表达挑选目标群。已有真实 Cell Ranger 输出时可从 `--stage upstream --execute` 开始。

## 统计与输出

以生物学样本为重复，分别汇总目标状态和其余 PT 的原始 UMI，用配对 edgeR 检验；全部 PT 的损伤对照比较单独建模。目标基因四模型 BH 校正和每个对比的全基因 FDR 分开报告。样本不足或基因被过滤时明确标记未检验，不补造 P 值。

输出包括 QC、双细胞和标记表、原始 pseudobulk counts、设计矩阵、全基因统计、PDF/SVG/PNG、源数据和报告。参数与输入/输出 SHA256 用于避免混用不同分析结果。

## 测试和发布

```bash
python scripts/run_checks.py
```

本地测试覆盖错误输入拒绝、计数守恒、checkpoint、edgeR 设计/BH、样本不足与图片导出；合成测试不代表真实生物学验证。完整执行状态见 [验证说明](docs/VALIDATION.md)。

源码、元数据及说明可直接上传 GitHub。不要上传 `work/`、`downloads/` 或旧失效结果。代码许可证尚未由作者选择，见 [LICENSING.md](LICENSING.md)。
