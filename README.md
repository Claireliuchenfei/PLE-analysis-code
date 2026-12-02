# PLE — basic analysis code availability

这是用于说明主要分析方法的精简代码包。从已注释、已脱敏的Seurat对象开始，保留核心统计模型、基因集和主要计算步骤。各脚本输出分析表，不要求逐图重现论文排版或全部数值。

## 内容

| 文件 | 内容 |
| --- | --- |
| scripts/00_setup.R | 输入路径、配对分组、组成计算和pseudobulk等必要函数 |
| scripts/01_cell_composition.Rmd | 全PBMC与父谱系内组成、CD8细分比例、患者内配对统计 |
| scripts/02_pseudobulk_and_pathways.Rmd | 中性粒状态身份edgeR、GO/MSigDB富集、PLE前后pseudobulk与MME、Mono/Neu前体比较 |
| scripts/03_functional_scores.Rmd | T细胞AddModuleScore、T/NK均值表达评分、髓系UCell评分及原基因集 |
| scripts/04_trajectory.Rmd | Slingshot核心计算和可选CytoTRACE步骤 |
| scripts/10_CoMMpass_external.Rmd | 外部IA24评分、Cox/KM、Spearman及临床校正示例 |
| scripts/10_CoMMpass_helpers.R | 外部数据读取、原签名定义、标准化和统计函数 |

没有论文整图装配、字体处理、图号检查、自动重建子群UMAP或旧项目文件导入。代码不包括FASTQ处理、上游整合注释和完整的辅助敏感性分析。

## 自测数据输入

将scripts放在你自己的分析项目下。唯一自测队列输入为：

```
tmp/20260730.pbmc.seurat.annotated.rds
```

这个RDS已经有P1–P9匿名患者编号及PLE_before/PLE_after配对分组。
需要RNA assay的counts和data，以及patient、sample、group、cell_type_combined1、cell_type_combined2、nCount_RNA和nFeature_RNA等现有元数据。04额外使用RDS已有的umap；不重算子群降维。

在scripts目录运行对应Rmd。01–03是核心分析，04根据需要运行相应方法的chunk。它们都直接读取总PBMC对象，不需要准备其他谱系RDS。分析表写入output/相应编号目录；04的模型对象放tmp。

原始参考环境为R 4.3.1。主要依赖：Matrix、Seurat、tidyverse、edgeR、clusterProfiler、org.Hs.eg.db、UCell；Hallmark/KEGG基因集使用msigdbr。轨迹分析另用SingleCellExperiment、slingshot和CytoTRACE。已有R431包库时优先使用该库；也可设置PLE_R_LIB_PATH。代码不自动安装或更新R包。

## 方法要点

- 组成分析以患者为配对单位，明确区分总PBMC分母和直接父谱系分母。
- 身份比较使用患者×时间点阻断的pseudobulk edgeR；PLE前后比较采用~patient+group的配对设计。
- 保留主要细胞数阈值、edgeR的QL模型、GSEA排名方法和基因集定义。
- T细胞AddModuleScore保留原七个基因集、四个广义T状态和相应BH检验家族；与均值表达评分、UCell分开处理。
- 04直接利用所提供总对象的UMAP展示Slingshot方法，不承诺逐点还原论文子群UMAP。CytoTRACE按患者×时间点×状态分层抽样，每层最多45个细胞。

此包用于基础code availability。部分探索性图、图形微调、重复QC和完整临床数据清洗已省略，不应将它描述为所有论文结果的一键完整复现包。

## CoMMpass：独立外部模块

10系列不是01–04的运行前提。保留外部分析代码、数据版本和获取说明，原始CoMMpass数据不随包重新分发。

数据版本：MMRF CoMMpass IA24。

- [官方数据入口](https://themmrf.org/for-researchers/data-access-via-virtual-lab/)
- [官方IA24文件获取说明](https://themmrf.github.io/docs-vlab/mmrf-resources/mmrf-commpass/historic-ia/)

默认外部目录为项目内data/external/CoMMpass_IA24/raw_download/clinical，可用PLE_COMMPASS_CLINICAL_DIR指定位置。

| 输入 | 要求 |
| --- | --- |
| MMRF_CoMMpass_IA24_star_geneUnstranded_counts.tsv | IA24 STAR counts；保留原表达列和基因标识 |
| survival_pfs_deid.csv | 当前代码的生存表接口：public_id、survival_time_pfs、censor_pfs、surivival_time_os、censor_os；这不是对平台原始下载文件名的要求 |
| clinical_covariates.csv | 已整理的IA24协变量表：patient_id、age_at_diagnosis、sex、ISS_stage；只用于末尾的临床校正示例 |

当前生存表接口中1为事件、0为删失，OS列名保留既有拼写surivival_time_os。整理外部临床表时应按同一IA24字典对齐事件、时间单位和分期定义。

10提供基础方法代码，不包含对全部临床/FISH原始导出格式的自动清洗。OS最优切点作为探索性分析，连续Cox结果同时保留。外部数据准备好后单独运行10；无需为了检查自测数据脚本而运行它。

本压缩包只包含脚本和说明，数据另按论文的数据共享安排提供。
