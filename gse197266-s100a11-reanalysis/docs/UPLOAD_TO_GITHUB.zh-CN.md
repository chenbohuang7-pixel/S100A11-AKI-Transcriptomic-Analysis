# 上传 GitHub

仓库建议名称：`gse197266-s100a11-reanalysis`。

## 网页上传

1. 解压仓库 ZIP。
2. 在 GitHub 创建仓库。
3. 上传解压文件夹**内部的文件和子目录**，使 `README.md` 与 `run_analysis.py` 位于仓库根目录。
4. 包括 `.github/workflows/ci.yml`、`.gitignore` 和 `.gitattributes`；不要仅把 ZIP 本身上传成唯一文件。
5. 上传后检查 Actions 首次测试结果。配置已存在不代表托管 CI 已通过。

## Git 命令上传

在解压的仓库文件夹中运行，先把 `YOUR_ACCOUNT` 替换为实际账号：

```bash
git init -b main
git add .
git commit -m "Add corrected GSE197266 UMI reanalysis workflow"
git remote add origin https://github.com/YOUR_ACCOUNT/gse197266-s100a11-reanalysis.git
git push -u origin main
```

这种方式使用空远程仓库最方便；若 GitHub 端已创建 README/其他提交，需要先同步已有历史。

## 内容范围

本包仅包括源代码、配置示例、公开元数据、说明和测试。不含 FASTQ、参考基因组、工作目录、大型矩阵或失效结果。不需要 Git LFS 才能上传本包。

许可证未由作者选择，因此未添加占位 LICENSE 或擅自授予开源许可。上传本身不需要虚构作者/DOI；决定开放许可后再添加真实 LICENSE，并更新 LICENSING.md。

真实数据分析完成后，另行归档真实参数、环境、参考来源、结果和源数据；如申请 Zenodo DOI，再把实际 DOI 和作者信息加入引用元数据。目前没有伪造 CITATION.cff 或声称存在 DOI。
