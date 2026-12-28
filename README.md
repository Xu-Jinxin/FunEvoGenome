# FunEvoGenome

简体中文 | [English](README.en.md)

FunEvoGenome 是一个基于 [Nextflow DSL2](https://www.nextflow.io/docs/latest/) 的细菌和古菌比较基因组学流程。指定一个 [GTDB](https://gtdb.ecogenomic.org/) 分类群后，可以只分析 GTDB 代表基因组，也可以加入自己的基因组。

流程生成有根物种树、基因组性状表、基因功能注释表和系统发育图，并通过基因树与物种树协调分析推断基因家族的进化事件。

· [快速开始](#快速开始)
· [输入与数据库](#输入与数据库)
· [运行流程](#运行流程)
· [单独运行一个阶段](#单独运行一个阶段)
· [输出与解读](#输出与解读)
· [常见问题](#常见问题)

## 流程概览

第 1 阶段准备共享数据。第 2 至 5 阶段分别接收所需文件，输入就绪后即可独立运行。下文用 **OG** 表示 OrthoFinder 定义的同源基因群（orthogroup），可包含同一基因组的多个基因拷贝。

| 阶段 | 主要分析 | 主要产物 |
| --- | --- | --- |
| [stage1](subworkflows/local/stage_1.nf) | 筛选 GTDB 代表基因组，处理可选的用户基因组，使用 IQ-TREE、Pyrodigal 和 OrthoFinder 建树、预测基因并划分 OG | 代表基因组、有根物种树、基因与蛋白序列、OG 比对及成员映射 |
| [stage2](subworkflows/local/stage_2.nf) | 使用 GenomeSPOT 预测性状，整合基因组质量和分类信息，重建祖先性状 | 基因组特征表和系统发育图 |
| [stage3](subworkflows/local/stage_3.nf) | 使用 dbCAN、antiSMASH、BiG-SCAPE、DefenseFinder 和 CRISPRCasTyper 分析基因簇及防御系统 | 各样本的注释和跨样本的基因簇聚类 |
| [stage4](subworkflows/local/stage_4.nf) | 汇总 Bakta、Baktafold、eggNOG-mapper、dbCAN、CARD、VFDB 和 MEROPS 对 OG 代表蛋白的注释 | 按序列 ID 展开的基因注释表 |
| [stage5](subworkflows/local/stage_5.nf) | 使用 IQ-TREE 推断基因树，使用 ALErax 在固定物种树上进行协调分析 | 基因树自举样本和基因家族协调结果 |

## 快速开始

下载或克隆仓库后，在含有 [main.nf](main.nf) 的项目根目录执行下列命令。示例选择 GTDB 的 `p__Halobacteriota`，按科选取代表基因组。

### 1. 检查运行环境

- Linux、Bash、GNU `getopt`、`awk` 和常用 Unix 工具。
- [Nextflow](https://www.nextflow.io/docs/latest/install.html) 及兼容的 Java。项目启用了 `nf-cgroup-metrics@1.0.1`，首次运行需能下载该插件，离线环境需预先缓存。
- [SingularityCE](https://docs.sylabs.io/guides/latest/user-guide/) 及对所需镜像的访问权限。默认启用 Singularity，镜像版本和数据库挂载方式见 [conf/modules.config](conf/modules.config)。

```bash
java -version
nextflow -version
singularity --version
```

### 2. 预览完整流程

```bash
nextflow run main.nf -preview -with-dag workflow.dot \
    --taxon p__Halobacteriota --level family --outdir results
```

`-preview` 仅生成任务依赖图，不执行分析，也不会验证数据库内容或镜像能否运行。

### 3. 运行

按[输入与数据库](#输入与数据库)准备 `site.config` 和 `databases.yml`。

## 输入与数据库

### 选择基因组

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `--taxon` | 必填 | 在 GTDB 分类字符串中匹配的分类群，保留层级前缀，例如 `p__Halobacteriota` |
| `--level` | 必填 | GTDB 代表选取层级和绘图分组层级，支持 `phylum`、`class`、`order`、`family`、`genus`、`species` |
| `--outdir` | 必填 | 结果发布目录，例如 `results` |
| `--input` | 可选 | 用户基因组目录，例如 `./genomes`。省略时只使用 GTDB 代表基因组 |
| `--genome_extension` | `fna` | 基因组文件扩展名，不含开头的点 |
| `--min_completeness` | `80` | 用户基因组的最低完整度（%），包含边界值 |
| `--max_contamination` | `5` | 用户基因组的最高污染率（%），包含边界值 |

**GTDB 代表基因组**按 `完整度 − 5 × 污染率` 排序，在指定层级的每个分类单元保留得分最高的候选。建议选择比目标分类群更细的层级。OG 筛选要求至少 4 个基因组，样本过少会导致没有可用的 OG。

**用户基因组**放在同一个目录中，每个样本一个未压缩的核酸 FASTA 文件，例如 `genomes/sample_A.fna` 和 `genomes/sample_B.fna`。传入目录路径，路径和文件名应避免空格，样本名还应避免双下划线 `__`。流程用 `__` 分隔基因组 ID 和序列 ID。

用户基因组依次经过 CheckM2 质控、skDER 去冗余（95% ANI）和 GTDB-Tk 分类，保留匹配目标分类群的样本。分析需要将细菌和古菌分开运行，当前用户筛选模块按一组 GTDB-Tk 分类表和比对文件读取输入。

### 配置计算环境

[默认配置](nextflow.config) 中的绝对路径和 Slurm 分区属于原运行环境。请在项目根目录新建 `site.config`，指定可写的镜像缓存目录。集群运行时，提交节点和计算节点需能访问相同的项目、工作目录、缓存和数据库路径。

```groovy
singularity.cacheDir = "${launchDir}/.singularity-cache"

// 使用 Slurm 时取消注释，改为集群实际分区
// process.queue = 'your_partition'
```

运行前请核对[通用资源设置](conf/base.config)和[各任务资源申请](conf/modules.config)。例如，OrthoFinder 默认首次申请 20 个 CPU 和 120 GB 内存，GTDB-Tk 申请 14 个 CPU 和 120 GB 内存。

### 配置数据库

仓库不包含数据库，请自行准备所需数据库和模型，将下列内容保存为 `databases.yml`，按实际目录修改绝对路径。使用 `-params-file databases.yml` 传入数据库参数，让容器挂载路径与任务读取的路径一致。

```yaml
# stage1 的 GTDB 参考数据，stage2 也会读取 metadata
gtdb_auxillary_metadata: /data/db/gtdb/metadata_r232.tsv
# download and gunzip 
# https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/ar53_metadata_r232.tsv.gz
# https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/bac120_metadata_r232.tsv.gz

gtdbtk_genome: /data/db/gtdb/genomic_fasta_reps
# download and gunzip 
# https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/genomic_files_reps/gtdb_genomes_reps_r232.tar.gz

gtdb_tree_db: /data/db/gtdb/trees
# download 
# https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/ar53_r232.tree
# https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/bac120_r232.tree
# https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/genomic_files_reps/ar53_msa_reps_r232.faa.gz
# https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/genomic_files_reps/bac120_msa_reps_r232.faa.gz

gtdbtk_db: /data/db/gtdb/release232
# Reference： https://ecogenomics.github.io/GTDBTk/installing/index.html
# https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz

# stage1 加入用户基因组时需要
checkm2_db: /data/db/checkm2/uniref100.KO.1.dmnd
# Reference：https://github.com/chklovski/CheckM2

# stage2
genomespot_db: /data/db/genomespot/models
# Reference：https://github.com/cultivarium/GenomeSPOT

# stage3
antismash_db: /data/db/antismash
# Reference：https://docs.antismash.secondarymetabolites.org/install/
dbcan_db: /data/db/dbcan
# Reference：https://github.com/bcb-unl/run_dbcan
pfam_db: /data/db/pfam
# Reference：https://www.ebi.ac.uk/interpro/download/Pfam
macsyfinder_models: /data/db/macsyfinder/models
# Reference：https://github.com/mdmparis/defense-finder
cctyper_db: /data/db/cc_typer/data
# Reference：

# stage4
bakta_db: /data/db/bakta/db-light
# Reference：https://github.com/oschwengers/bakta#database
baktfold_db: /data/db/baktfold
# Reference：https://github.com/gbouras13/baktfold
eggNOG_db: /data/db/eggnog
# Reference：https://github.com/eggnogdb/eggnog-mapper
card_db: /data/db/card
# Reference：https://github.com/arpcard/rgi/blob/master/docs/rgi_load.rst
vf_db: /data/db/vfdb/VFDB_setA_pro.dmnd
# Reference：https://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz
merops_db: /data/db/merops/pepunit.dmnd
# Reference：https://www.ebi.ac.uk/merops/download_list.shtml
```


<details>
<summary>核对 GTDB R232 的文件布局和 metadata 列顺序</summary>

[物种树模块](modules/local/gtdb_tree.nf) 按域读取固定的 R232 文件名。细菌使用 `bac120`，古菌使用 `ar53`。请确保 [GTDB 参考数据](https://data.gtdb.ecogenomic.org/releases/) 的组装版本、树梢 ID、比对序列 ID 和 metadata 相互匹配。

```text
/data/db/gtdb/
├── metadata_r232.tsv
├── genomic_fasta_reps/
│   ├── GCA/007/GCA_007122875.1_genomic.fna.gz
│   └── GCF/039/GCF_039641995.1_genomic.fna.gz
└── trees/
    ├── ar53_r232.tree
    ├── ar53_msa_reps_r232.faa.gz
    ├── bac120_r232.tree
    └── bac120_msa_reps_r232.faa.gz
```

例如，[代表筛选脚本](bin/fetch_rep_genome.sh) 会把 `GB_GCA_007122875.1` 映射到上面的 `GCA/007/` 路径。脚本与[基因组汇总脚本](bin/genome_summary.sh) 按固定列号读取带表头的 TSV，使用其他来源的 metadata 前请先核对列顺序。

| 列号（从 1 开始） | 脚本读取的内容 |
| --- | --- |
| 1、3、4 | accession、完整度、污染率 |
| 13、16、17 | 编码密度、GC 含量、基因组大小（bp） |
| 18、19、20 | GTDB 代表基因组 ID、代表标记（`t`）、GTDB 分类 |
| 66 | NCBI 物种名称 |

</details>

## 运行流程

准备好所需数据库后，省略 `--run_stage` 即可运行全部五个阶段。如果此前已运行第 1 阶段，保留原工作目录并加上 `-resume`，Nextflow 会尝试复用输入及配置仍然匹配的任务。

**只使用 GTDB 代表基因组**

```bash
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --taxon p__Halobacteriota --level family --outdir results \
    -resume
```

**加入用户基因组，并绘制最适温度的祖先重建图**

```bash
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --taxon p__Halobacteriota --level family --outdir results_mixed \
    --input /path/to/genomes 
```

在 Slurm 集群上，将 `-profile local,singularity` 改为 `-profile slurm,singularity`，并在 `site.config` 中指定分区。Nextflow 用单短横线传递运行选项，用双短横线传递流程参数。完整参数列表见 [nextflow_schema.json](nextflow_schema.json)。

## 单独运行一个阶段

`--run_stage` 接受 `stage1` 至 `stage5` 中的一个值。每个入口都需要 `--taxon`、`--level` 和 `--outdir`，单跑第 2 至 5 阶段时需提供已有文件。

> [!IMPORTANT]
> 单阶段输入的默认路径从启动目录下的 `./FunEvoGenome/` 开始，修改 `--outdir` 只影响新结果的发布位置。以下示例都从 `results/FunEvoGenome/` 读取第 1 阶段的结果。

### 第 2、3 阶段共用的输入

四个目录通过文件名中的样本 ID 配对。以样本 `A` 为例，需同时存在 `A.fna`、`A.faa`、`A.gff` 和 `A.genes.fa`。缺少任一文件的样本不会进入后续任务。

```bash
base=results/FunEvoGenome/Genome_Prep
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --run_stage stage2 --taxon p__Halobacteriota --level family --outdir traits \
    --species_root_tree "$base/species_rooted.nwk" \
    --genome_dir "$base/rep_genomes" \
    --proteins_dir "$base/pyrodigal/proteins" \
    --gff_dir "$base/pyrodigal/gff" \
    --genes_dir "$base/pyrodigal/genes"
```

- **第 2 阶段**从 `--genome_dir` 的上一级目录查找 `checkm2/quality_report.tsv` 和 `gtdbtk/*.summary.tsv`。两者均缺失时按纯 GTDB 数据处理，只找到一项时会报错。添加 `--plot_genome_features false` 可只预测和汇总性状，此时可省略树文件。
- **第 3 阶段**将上例的 `stage2` 换成 `stage3`，移除 `--species_root_tree` 参数，保留四个目录参数即可。

### 第 4 阶段复用 OG 代表蛋白

```bash
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --run_stage stage4 --taxon p__Halobacteriota --level family --outdir annotations \
    --clean_og results/FunEvoGenome/Genome_Prep/OG.fa \
    --og_seq_map results/FunEvoGenome/Genome_Prep/OG_seq_map.tsv
```

默认读取与 `OG.fa` 同目录的 `OG_seq_map.tsv`。映射表放在其他位置时用 `--og_seq_map` 指定。表头为 `OG` 和 `SeqID`，两列以制表符分隔，代表蛋白的 FASTA ID 应与 `SeqID` 一致。

### 第 5 阶段复用 OG 比对和有根物种树

以下示例使用纯 GTDB 数据，因此传入仓库提供的空 CheckM2 报告。如果第 1 阶段加入了用户基因组，请将 `base` 指向相应结果，并把报告改为 `"$base/checkm2/quality_report.tsv"`。

```bash
base=results/FunEvoGenome/Genome_Prep
nextflow -c site.config run main.nf -profile local,singularity \
    --run_stage stage5 --taxon p__Halobacteriota --level family --outdir evolution \
    --filtered_og_dir "$base/OGfilter" \
    --species_root_tree "$base/species_rooted.nwk" \
    --gtdb_rep_genomes_file "$base/gtdb_rep_genomes/representative_genome.tsv" \
    --checkm2_report_file assets/empty_checkm2_report.tsv
```

## 输出与解读

完整流程在 `--outdir` 下发布两个目录。以下以默认连续性状 `gc_percentage` 和分类层级 `family` 为例，列出主要结果。

```text
results/
├── FunEvoGenome/
│   ├── gtdb_rep_genomes/representative_genome.tsv
│   ├── rep_genomes/
│   ├── species_rooted.nwk
│   ├── pyrodigal/
│   ├── orthofinder/
│   ├── OGfilter/
│   ├── OG.fa
│   ├── OG_seq_map.tsv
│   ├── genomespot/
│   ├── summary/
│   │   ├── genome.feature.summary.tsv
│   │   └── gene.annotation.summary.tsv
│   ├── figure/
│   │   ├── genome_feature.pdf
│   │   ├── tree_oxygen_family.pdf
│   │   └── tree_gc_percentage_family.pdf
│   ├── iqtree_og/
│   └── alerax/
└── GeneCluster_Annotations/
    ├── cgcfinder/
    ├── antismash/
    ├── bigscape/
    ├── defensefinder/
    └── crisprcastyper/
```

> [!WARNING]
> `summary/` 下的两张表和 `figure/` 下的三张图以文件副本发布。多数其他结果是指向 `work/` 的符号链接。清理工作目录前请先将需要长期保存的结果复制为实体文件。续跑还需要保留 `.nextflow/cache/`。

### 两张汇总表

| 文件 | 一行代表什么 | 如何解读 |
| --- | --- | --- |
| `genome.feature.summary.tsv` | 一个匹配到 GenomeSPOT 预测的来源记录 | 18 列，包含 `accession`、物种名、质量、分类及预测的温度、盐度、pH 和氧耐受性。GTDB 和 CheckM2 的同名记录分别保留，缺失分类由 GTDB-Tk 补充。 |
| `gene.annotation.summary.tsv` | 一个映射到保留 OG 的唯一 `seq_id` | `is_representative=yes` 表示该序列来自 `OG.fa`。同组其余成员共享代表蛋白的注释，缺失值用 `-` 表示。 |

生成逻辑分别见[基因组汇总脚本](bin/genome_summary.sh)和[基因注释汇总脚本](bin/gene_summary.sh)。

若要按基因组关联两表，可取 `seq_id` 中第一个 `__` 之前的部分匹配 `accession`。先决定如何处理重复的 `accession`，以免连接后重复计数。

### 性状图与祖先重建

绘图使用相同的树梢顺序和 GTDB 分类背景色。绘图遇到重复的 `accession` 时默认取第一行，两个来源都匹配时优先取 GTDB 记录。

- [基因组特征图](bin/plot_genome_features.R) 展示基因组大小（Mb）、完整度、GC 含量和编码密度。每列独立设置色阶。
- [氧耐受性图](bin/plot_discrete_trait.R) 使用 `ape::ace()` 的等速率模型。匹配的树梢中须同时出现 `tolerant` 和 `not tolerant`。
- [连续性状图](bin/plot_continuous_trait.R) 每次绘制一个 `--continuous_trait`。观测完整且有变化时优先使用 `phytools::fastAnc()`，有缺失值或缺少 `phytools` 时使用脚本内置的布朗运动模型。

<details>
<summary>可选的连续性状和单独重绘示例</summary>

| 类别 | 可选列名 |
| --- | --- |
| 组成与质量 | `gc_percentage`（默认）、`genome_size`、`coding_density`、`checkm2_completeness`、`checkm2_contamination` |
| 温度 | `temperature_optimum`、`temperature_min`、`temperature_max` |
| 盐度 | `salinity_optimum`、`salinity_min`、`salinity_max` |
| pH | `ph_optimum`、`ph_min`、`ph_max` |

已有树和特征表时，可直接用 R 和 `ape`、`phytools` 重绘。独立脚本使用 `--trait` 指定连续变量。

```bash
base=results/FunEvoGenome
Rscript bin/plot_continuous_trait.R \
    --tree "$base/species_rooted.nwk" \
    --data "$base/summary/genome.feature.summary.tsv" \
    --level family --trait temperature_optimum \
    --out "$base/figure/fig3_tree_temperature_optimum_family.pdf"
```

Nextflow 默认用 `quay.io/mahoon/toolkit:0.0.1` 运行两项汇总和绘图。

</details>

### OG 筛选与进化事件

物种树基于 GTDB 标记基因比对重建，并以 GTDB 子树约束拓扑，流程采用参考子树根部较小一侧作为定根组。

[OG 处理模块](modules/local/og_process.nf) 只保留至少出现在 **4 个基因组**中且每个基因组内都**不超过 10 个拷贝**的 OG。这两个阈值在模块中固定，同时影响第 4 和第 5 阶段。

- `OGfilter/*.fa` 保留多序列比对。`OG.fa` 每组取一条去除比对空位的代表蛋白，抽样使用固定种子 `11`。
- [IQ-TREE](modules/local/iqtree_og.nf) 跳过少于 4 条不同序列的比对，其余 OG 各请求 1,000 次超快速自举。只有匹配到 `.ufboot` 的 OG 才进入 [ALErax](modules/local/alerax.nf)。
- ALErax 固定物种树，按最近共同祖先（LCA）设定家族起源。复制、转移和丢失是基于入选家族和模型推断的事件，统计时请注明 OG 筛选范围。

## 常见问题

**为什么没有生成三张图？**  
三张图在同一任务中生成。请确认物种树是枝长有限且为正的有根二叉树，树梢 ID 与 `accession` 一致，氧耐受性有两种状态，且连续性状至少有两个有效观测。若只需表格，使用 `--plot_genome_features false`。

**为什么某些样本缺失？**  
检查 GTDB 代表文件是否存在，以及基因组、蛋白、GFF 和基因序列的文件名前缀是否一致。若看到 `No GenomeSPOT predictions to summarize`，优先核对单阶段输入的四个目录和扩展名。

**任务失败后如何继续？**  
查看启动目录的 `.nextflow.log`，再到报错指向的任务工作目录查看 `.command.sh`、`.command.err` 和 `.command.out`。修正后在相同启动目录重跑原命令并加 `-resume`。

## 项目结构

| 路径 | 用途 |
| --- | --- |
| [main.nf](main.nf) | 完整流程和五个单阶段入口 |
| [subworkflows/local/](subworkflows/local/) | 各阶段的任务连接 |
| [modules/local/](modules/local/) | 单个分析任务及其输入、输出和执行命令 |
| [bin/](bin/) | 基因组筛选、OG 筛选、汇总和绘图脚本 |
| [conf/](conf/) | 资源、容器和数据库挂载配置 |
| [containers/](containers/) | 工具镜像定义和可选绘图配置 |
| [assets/](assets/) | 纯 GTDB 分支使用的空报告和比对文件 |
| [nextflow_schema.json](nextflow_schema.json) | 参数类型、默认值和说明 |

## 反馈与引用

提交 GitHub Issue 时，请提供运行阶段、Nextflow 和 Singularity 版本、去除敏感路径的命令以及首条相关错误。研究中使用本流程时，建议记录仓库提交版本、GTDB 发布版本、数据库版本和筛选参数，并引用实际使用的软件及数据库。


