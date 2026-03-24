# Lung Tissue Single-Cell RNA Sequencing Analysis | 肺组织单细胞 RNA 测序分析

<div align="center">

**Bioinformatics Research Project | 生物信息学研究项目**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python](https://img.shields.io/badge/Python-3.8+-blue.svg)](https://www.python.org/)
[![Research](https://img.shields.io/badge/Research-Single--Cell%20Genomics-green.svg)]()

**Author | 作者**: YichuanAlex (Zixi Jiang)  
**Email | 邮箱**: jiangzixi1527435659@gmail.com  
**Last Updated | 最后更新**: 2026-03-24

</div>

---

## Overview | 项目概述

**English:**  
This bioinformatics project analyzes single-cell RNA sequencing (scRNA-seq) data from lung tissue samples of patients and healthy controls. The study focuses on Treg cell populations, TCR repertoire analysis, and comparative transcriptomics to understand immune microenvironment differences in lung diseases.

**中文:**  
本生物信息学项目分析来自病人和健康对照肺组织样本的单细胞 RNA 测序（scRNA-seq）数据。研究聚焦于 Treg 细胞群、TCR 库分析和比较转录组学，以了解肺部疾病中的免疫微环境差异。

---

## Research Objectives | 研究目标

**English:**
1. Characterize Treg cell populations in patient vs. healthy lung tissue
2. Analyze TCR clonotype sharing between blood and BALF compartments
3. Identify differentially expressed genes and pathways
4. Investigate Treg functional states and migration patterns

**中文:**
1. 表征病人与健康人肺组织中的 Treg 细胞群
2. 分析血液和 BALF 隔室之间的 TCR 克隆型共享
3. 识别差异表达基因和通路
4. 调查 Treg 功能状态和迁移模式

---

## Methodology | 研究方法

**English:**
- **Data Sources**: scRNA-seq, TCR-seq, BCR-seq from blood and BALF
- **Analysis Pipeline**: Cell Ranger, Seurat, scRepertoire
- **TCR Analysis**: Clonotype tracking, V/J gene usage, CDR3 analysis
- **Visualization**: UMAP, violin plots, heatmaps, clonotype networks

**中文:**
- **数据来源**: 来自血液和 BALF 的 scRNA-seq、TCR-seq、BCR-seq
- **分析流程**: Cell Ranger、Seurat、scRepertoire
- **TCR 分析**: 克隆型追踪、V/J 基因使用、CDR3 分析
- **可视化**: UMAP、小提琴图、热图、克隆型网络

---

## Project Structure | 项目结构

```
肺组织分析/
│
├── dataset/                               # Raw and processed data | 原始和处理后数据
│   └── blood+BALF/                        # Blood and BALF samples | 血液和 BALF 样本
│       ├── BALF/                          # Bronchoalveolar lavage fluid | 支气管肺泡灌洗液
│       │   ├── mRNA/                      # mRNA sequencing | mRNA 测序
│       │   ├── TCR/                       # T cell receptor | T 细胞受体
│       │   ├── BCR/                       # B cell receptor | B 细胞受体
│       │   └── Multi_omic/                # Multi-omics integration | 多组学整合
│       └── blood/                         # Blood samples | 血液样本
│
├── lung_patient_vs_healthy_treg_analysis.py  # Main analysis script | 主分析脚本
├── treg_tcr_analysis.py                   # TCR analysis | TCR 分析
│
└── output/                                # Analysis outputs | 分析输出
└── output_new/                            # Updated outputs | 更新后输出
```

---

## Key Analyses | 关键分析

**English:**
- Cell type identification and annotation
- Differential expression analysis
- TCR clonotype diversity and sharing
- Pathway enrichment analysis
- Cell-cell communication inference

**中文:**
- 细胞类型鉴定和注释
- 差异表达分析
- TCR 克隆型多样性和共享
- 通路富集分析
- 细胞间通讯推断

---

## Installation and Usage | 安装与使用

**English:**
```bash
# Install dependencies (R)
install.packages(c("Seurat", "scRepertoire", "dplyr", "ggplot2"))

# Install dependencies (Python)
pip install pandas numpy matplotlib scanpy

# Run analysis
python lung_patient_vs_healthy_treg_analysis.py
```

**中文:**
```bash
# 安装依赖 (R)
install.packages(c("Seurat", "scRepertoire", "dplyr", "ggplot2"))

# 安装依赖 (Python)
pip install pandas numpy matplotlib scanpy

# 运行分析
python lung_patient_vs_healthy_treg_analysis.py
```

---

## License | 许可证

**English:**
MIT License

**中文:**
MIT 许可证

---

## Contact | 联系方式

**English:**
- **Author**: Zixi Jiang
- **Email**: jiangzixi1527435659@gmail.com
- **GitHub**: https://github.com/YichuanAlex

**中文:**
- **作者**: 江子曦
- **邮箱**: jiangzixi1527435659@gmail.com
- **GitHub**: https://github.com/YichuanAlex

---

## Keywords | 关键词

**English:**  
Single-Cell RNA Sequencing, Treg Cells, TCR Repertoire, Lung Disease, Immunology, Bioinformatics, scRNA-seq

**中文:**  
单细胞 RNA 测序、Treg 细胞、TCR 库、肺部疾病、免疫学、生物信息学、scRNA-seq

---

<div align="center">

**Thank you for your interest in this research!**  
**感谢您对本研究的关注!**

</div>
