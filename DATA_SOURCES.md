# 数据来源与使用条款

这个仓库**不包含也不分发任何数据**：没有基因组，没有知识库，也没有由它们算出来的表。
每个使用者在自己的电脑上用 `uv run genomemo setup`（或逐个 `uv run genomemo fetch <name>`）从原始发布方下载，文件留在 `data/` 目录里（不进 git）。
所以下面各数据源的条款，约束的是你自己的下载和使用。

条款摘录于 2026-12-05，引号里是发布方的原文。条款会变，以各自的页面为准；这份文件不是法律意见。
实际用到的版本记录在数据湖的 `sources` 表里（`uv run genomemo sql "SELECT name, version, url FROM sources"`）。

## 一眼看完

| 数据源 | 用来做什么 | 条款要点 | 获取方式 |
|---|---|---|---|
| ClinVar (NCBI) | 变异的临床意义 | NCBI 不限制使用和再分发；请求注明 NLM | `genomemo fetch clinvar`（`--update` 取新一期） |
| gnomAD v4.1 (Broad) | 人群频率、基因约束指标；结构变异位点的人群频率（`gnomad_sv`，1.7 GB，可选） | CC0；请求署名；不得尝试重新识别参与者；工具名里不能带 "gnomAD" | `genomemo fetch gnomad`、`gnomad_constraint`、`gnomad_sv` |
| gnomAD v3.1 线粒体（Broad） | 线粒体变异在人群里的频率：判断一个「致病」记录是不是太常见，以及哪些低比例检出是常见的测序假象 | 同 gnomAD：CC0，请求署名（条款页当时没能打开，见最后一节） | `genomemo fetch gnomad_mt`（5 MB，可选；`genomemo setup` 会一并下载） |
| TogoVar | 上面 gnomAD 频率的精简文件 | 第三方数据按原提供方条款；发表研究时请引用 TogoVar 论文 | 同上 |
| **WBBC**（Westlake BioBank for Chinese） | 汉族人群频率、祖源中的南北位置 | **没有授予再分发许可**；发表时请引用三篇论文 | `genomemo fetch wbbc` |
| 1000 Genomes 30x (IGSR / NYGC) | 祖源和多基因评分的参考人群；同一批 3,202 人的结构变异结果，作为第二套结构变异频率（`1kg_sv`，1.8 GB，可选，下载约一小时） | 无 embargo；要求致谢和引用 | `genomemo fetch 1000g`、`1kg_sv` |
| gnomAD 的 HGDP + 1000 Genomes 合并检出（Broad） | 祖源里可选的「更广的参考人群」：数据里有 4,091 人、80 个人群，用同一套流程检出；用作参考的是其中 3,374 人、78 个人群 | 同 gnomAD：主数据 CC0，请求署名，不得尝试重新识别参与者 | `genomemo fetch hgdp_1kgp`（样本表，6 MB）；`genomemo ancestry build-groups` 再按祖源位点远程读取约 270 MB 的基因型，不下载整份数据 |
| AlphaMissense (Google DeepMind) | 错义变异的致病性预测 | CC BY 4.0（见下面的说明） | `genomemo fetch alphamissense` |
| Ensembl 116、MANE | 基因和转录本模型 | 不限制使用；EMBL-EBI 期望署名 | `genomemo fetch ensembl`、`genelists` |
| GenCC、ClinGen | 基因与疾病的关系、遗传方式、剂量敏感性（基因，以及反复出现的缺失和重复区域）、专家组对每个变异的分类和写明的遗传方式 | CC0；请求署名并注明访问日期 | `genomemo fetch genelists`、`clingen_dosage`、`clingen_regions`、`clingen_erepo` |
| ACMG SF v3.3 | 次要发现基因清单 | 表格未标明许可；引用 ACMG 政策声明 | `genomemo fetch genelists` |
| ACMG 携带者筛查清单（Gregg et al. 2021） | 携带者筛查的 113 个基因（97 个常染色体隐性、16 个 X 连锁） | 论文受版权保护；PubMed Central 的版本声明可用于文本挖掘和合理使用。只取基因名、OMIM 编号、疾病名称和论文表格里的携带率这些事实，引用原文 | 已整理成 `panels/carrier_screening.yaml`（从 PubMed Central 全文读取，只发送文章编号） |
| PharmCAT 3.4.0 | 用药基因分型和指南匹配 | 软件 MPL-2.0；内含 CPIC（CC0）和 PharmGKB/ClinPGx（CC BY-SA 4.0）内容 | `genomemo fetch pharmcat`（从 GitHub 发布页下载，核对 SHA-256） |
| PGS Catalog | 多基因评分的权重文件 | **每个评分各有许可**，写在文件头的 `#license=` 或元数据里；没有单独声明的按目录的默认条款（引用原论文，遵守 EBI 使用条款） | `genomemo prs fetch`（只发送公开的 PGS 编号） |
| GRCh38 参考序列 (NCBI) | 标准化、校验 | NCBI 不限制；请求注明 NLM | `genomemo fetch reference` |
| GIAB 基因组分层文件 v3.6（NIST） | 短读长难以准确定位的区域：片段重复、在基因组别处有近似相同序列的片段。用来给落在这些区域里的罕见变异线索降级。另取一个文件：串联重复和单碱基重复的区段，用来给落在其中、不打乱读码框的插入缺失降级 | NIST 的作品在美国不受版权保护，可自由使用和再分发，改动后需注明；请求注明来源并引用 | `genomemo fetch giab_strat`（36 MB，核对过发布方的 MD5） |
| GIAB v4.2.1 (HG005/6/7) | 仅用于测试 | "There are no restrictions on the use of this data." | `genomemo fetch giab_hg005`（另两个样本手动下载） |
| 1000 Genomes 的 DRAGEN 重分析（Illumina，AWS 开放数据） | 仅用于测试：带 CRAM、X、Y 和线粒体的公开基因组（一位男性，和一位女性） | 1000 Genomes 数据本身无 embargo；这份重分析的登记页许可一栏写的是 "TBD"（见下面的说明） | `genomemo fetch dragen_hg00465`（约 15 GB）；一位女性的同类数据是 `dragen_hg00464`（约 20 GB，带 gVCF） |
| IPD-IMGT/HLA 3.66.0 | HLA 分型用的等位基因序列 | CC BY-ND：可以使用和原样分发，要求引用；**改动后的数据不得分发**（见下面的说明） | 第一次运行 `genomemo reads hla` 时下载，核对 MD5 |
| EBI 的 CRAM 参考序列库 | 读取 CRAM 里比对到 HLA 等附加序列上的读段（只发送序列的校验和） | 公开的参考序列 | HLA 分型时按需取回，缓存在 `data/ref/cram_cache/` |
| PhyloTree 17 Forensic Update 1.3（随 Haplogrep 3 安装） | 线粒体谱系树：母系单倍群 | 树的发布包是 MIT | 安装 Haplogrep 3 时用它的 `trees` 命令从 GitHub 下载一次 |
| YFull YTree v14.01（随 Yleaf 提供） | Y 染色体谱系树和标记位点：父系单倍群 | CC BY 4.0：显示分支名字的地方注明 YFull | 包含在 Yleaf 的代码仓库里 |
| Ensembl REST | rsID → 坐标（只发送 rsID） | 每 IP 每小时 55,000 次请求 | 在线查询，结果缓存在本机 |

## 需要特别注意的几项

### WBBC：不要再分发

WBBC 的网站上没有使用条款、许可或再分发条款，每页页脚是 "© 2020 Westlake University. All Rights Reserved"。
频率文件公开下载，不用登录；下载页写着：

> "Please cite these papers when using WBBC “Sites and allele Frequencies” data for your publications."

没有许可就等于没有再分发的权利。另外，中国的人类遗传资源管理规定是否适用于汇总后的等位基因频率，这里无法判断。
所以这个项目的做法是：

- 每个使用者自己从 wbbc.westlake.edu.cn 下载；
- 由 WBBC 算出来的任何数字（各地区频率、南北位置的参考标记等）只存在使用者自己的 `data/` 里，
  **不出现在代码、测试、文档和公开的截图里**。给这个项目提交代码或截图时请遵守这一条；
- 如果要公开任何由 WBBC 数据得出的数字，请先写信征得 WBBC 的同意（联系方式在它的网站上）。

要求引用的三篇论文：Cong et al., Nat Commun 2022;13:2939（PMID 35618720）；Cong et al., Clin Transl Med 2022;12:e866
（PMID 35538921）；Zhu et al., BMJ Open 2021;11:e045564（PMID 34183340）。

### PharmGKB / ClinPGx：署名 + 相同方式共享

PharmCAT 里的 CPIC 指南内容是 CC0。DPWG 指南和 FDA 说明书的注释来自 PharmGKB/ClinPGx，许可是 CC BY-SA 4.0：

> "ClinPGx/PharmGKB grants use of its data and contents under the Creative Commons Attribution-ShareAlike 4.0 International License."

在你自己的电脑上显示这些文字属于你自己的使用。但只要**公开**含有这些文字的东西（截图、示例报告、翻译），
就要署名 PharmGKB、附许可链接、说明做了哪些改动，并且同样以 CC BY-SA 4.0 发布。
它的条款还写明数据用于研究目的，不得作为商品出售。

`panels/plain_language.yaml` 里对各用药基因表型的中文说明（`pgx_genes` 一节）是这个项目根据指南内容自己写的概括，不是译文，
PharmGKB 也没有为它背书；页面上的指南建议正文显示的是英文原文。这些概括引用了 DPWG 和 FDA 注释里的事实和数字，
它们是否算 PharmGKB 内容的「改编」并不确定。为了稳妥，这一节按 CC BY-SA 4.0 提供并注明了来源，和仓库其余部分的许可分开。

CPIC 的要求：注明来源是 CPIC®，说明指南会更新、以 ClinPGx 上的当前版本为准；不得使用 CPIC 的徽标。
指南的定位是 "intended only to assist clinicians in decision making"：怎么用药由医生决定。

### AlphaMissense：文件头和当前许可不一致

发布方现在的声明（GitHub README、Zenodo 记录 10813168）是：

> "AlphaMissense predictions are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0)"

但实际下载到的 `AlphaMissense_hg38.tsv.gz`（2023 年的文件）开头仍写着 "Licensed under CC BY-NC-SA 4.0 license"。
这个项目只在本机使用这些分数，不再分发。如果你要公开由它得出的数值，请以发布方当前的声明为依据并署名。
发布方同时声明："AlphaMisense has not been validated for, and is not approved for, any clinical use."

### IPD-IMGT/HLA：不分发改动过的数据

它的许可文件（随数据下载，`LICENCE.md`）采用 Creative Commons Attribution-NoDerivs：

> "you are free to copy, distribute, display and make commercial use of the databases in all legislations, provided you give us credit"

同时写明反对镜像，以及：

> "If you intend to distribute a modified version of our data, you must ask us for permission first"

T1K 用的索引是从这份数据裁剪出来的（每个等位基因的外显子加两侧各 200 个碱基），属于改动过的数据。所以这个项目的做法是：
每个使用者自己从发布方下载，在本机生成索引，索引只留在 `data/` 里，不进仓库，也不要转发给别人。

### 1000 Genomes 的 DRAGEN 重分析：许可没有写明

这份数据在 AWS 开放数据登记页上由 Illumina 维护，许可一栏当时写的是 "TBD"，并请使用者引用它给出的说明文字。
IGSR（1000 Genomes 的数据协调方）对 1000 Genomes 数据的说法是 "is now available without embargo"。
这个项目只把它当测试数据用：每个使用者自己下载，不再分发；由它得出的基因型、星号分型和 HLA 类型不写进代码、测试和文档。

仓库里有两处由它算出来的汇总数字，都不含任何一个人的结果：`src/genomemo/reads/genedel.py` 里的校准常数（428 人），
和 `src/genomemo/reads/exoncnv_calibration.tsv`（100 人在每个外显子上的中位读段数、离散程度和定位可靠的比例）。
登记页和 IGSR 的说明都没有明确允许、也没有禁止发表这类统计量（2026-12-09 查看：登记页
https://registry.opendata.aws/ilmn-dragen-1kgp/ 的许可仍是 "TBD"，数据桶顶层没有许可文件；IGSR 的说明页
https://www.internationalgenome.org/IGSR_disclaimer 写的是数据没有 embargo、使用时请引用）。
不想依赖这一点的使用者可以自己重建后一个文件：`genomemo reads exons-count` 和 `genomemo reads exons-calibrate`，
100 份基因组约需下载 600 MB 的读段片段。

## 各数据源要求的署名和引用

- **gnomAD**：This tool includes data from the gnomAD v4.1 release. 引用 Chen et al., Nature 2024
  （doi:10.1038/s41586-023-06045-0）。gnomAD™ 是 The Broad Institute, Inc. 的商标。
- **gnomAD 的 HGDP + 1000 Genomes 合并检出**：Koenig et al., Genome Research 2024;34:796-809（doi:10.1101/gr.278378.123）。
  条款读自 gnomAD 浏览器仓库里政策页的原文（`broadinstitute/gnomad-browser` 的 `browser/about/policies/terms.md`，2026-12-08），
  因为网页本身是脚本渲染的。取下来的基因型只留在 `data/`，不进仓库，也不再分发；谁和谁是近亲这类逐人的结果同样只留在 `data/`。
- **TogoVar**：Mitsuhashi et al., Hum Genome Var 2022;9:44（doi:10.1038/s41439-022-00222-9）。
- **1000 Genomes 高覆盖度数据**：Byrska-Bishop et al., Cell 2022。数据说明要求的致谢：样本来自 Coriell Institute for
  Medical Research 的 NIGMS Human Genetic Cell Repository；数据由 New York Genome Center 生成，
  经费来自 NHGRI Grants 3UM1HG008901-03S1 和 3UM1HG008901-04S2。PLINK 2 格式的文件来自 cog-genomics.org。
- **AlphaMissense**：Cheng et al., Science 2023（doi:10.1126/science.adg7492）。这个项目只保留样本携带的和 ClinVar 收录的错义变异。
- **ClinVar、dbSNP、GRCh38、MANE**：数据来自美国国家医学图书馆（NLM）的 NCBI。
- **Ensembl**：数据来自 EMBL-EBI 的 Ensembl（release 116）。
- **ClinGen Evidence Repository**（`genomemo fetch clingen_erepo`，35 MB，没有版本号，以下载日期为版本）：ClinGen 各专家组
  对变异的分类，一行一条，带所针对的疾病和这种病的遗传方式。ClinGen 的使用条款（2026-12-10 读过）写明它发布的策展内容
  是 CC0 1.0，并请使用者注明 ClinGen 和访问日期。本项目只保留致病和可能致病的分类（`panel_moi`），文件留在 `data/` 下，不进仓库。
- **ClinGen、GenCC**：CC0，访问日期见 `sources` 表。GenCC 的下载不含 OMIM 数据。两者都声明内容
  "not intended for direct diagnostic use or medical decision-making without review by a genetics professional"。
- **ACMG SF v3.3**：Genet Med 2025;27(8):101454（doi:10.1016/j.gim.2025.101454，PMID 40568962）。
  清单由 ACMG 决定，从 ClinGen 的 Secondary Findings 页面链接的表格读取。它是给**临床实验室**报告次要发现用的清单，
  这个项目借用它不代表 ACMG 认可用它做自我筛查。
- **ACMG 携带者筛查清单**：Gregg AR et al., Genet Med 2021;23(10):1793-1806（doi:10.1038/s41436-021-01203-z，PMID 34285390），勘误 PMID 34453133。取第 3 级（Tier 3）的表 1 到表 6。
  它是给美国的临床服务提供者用的实践资源；这个项目借用它的基因清单，不代表 ACMG 认可用它做自我筛查。
- **罕见变异线索里「编码序列之前的起始信号」一类的定义**：Whiffin N et al., Nat Commun 2020;11:2523
  （doi:10.1038/s41467-019-10717-9，PMID 32461616，PMC7253449）。定义读自论文的方法部分和作者公开的 VEP 注释插件的源码
  （一个 Perl 模块）；这里的分类程序 `src/genomemo/utr5.py` 是按这些定义另写的 Python，仓库里没有插件的代码和论文的数据表。
  测试里的 16 个已发表的致病例子取自论文的补充表 1、2 和正文，坐标换算到了 GRCh38。题录核对过 PubMed；全文和补充表是在做
  测量时读的，取下来的文件只留在 `data/`。
- **ACMG 清单里携带率一栏的来历，和「按人群频率加权」那次测量用的文献**（2026-12-10）：
  - 清单论文表 1 到表 4 的携带率，与 Guo MH, Gregg AR, Genet Med 2019;21(9):1940-1947（PMID 30846881）补充表 2 里各人群的最大值
    在 86 个基因上逐一相同（到小数点后六位）。那篇论文用的是 123,136 人的外显子数据库，所以这一栏不含拷贝数变化。
    补充表由程序读取，没有逐格人工复核；摘要核对过 PubMed。
  - 用来对照的两项中国携带者筛查研究：Xi Y et al., Mol Genet Genomic Med 2020;8(9):e1340（PMID 32573981，补充表 S3）；
    Yang Y et al., PLoS One 2026;21(1):e0338642（PMID 41570006，S3 表）。逐基因的携带率由程序从这两张表读取，题录核对过 PubMed。
  - 两个轻型变异的依据见下一条（已知的轻型致病变异清单）。
  - 取下来的文件和逐样本的表只留在 `data/`，仓库里只有汇总数字。
- **已知的轻型致病变异清单**（`panels/mild_alleles.yaml`，2026-12-10；每条的出处和读了多少也写在清单里）：
  - GJB2 的 p.Val37Ile 和 p.Met34Thr：Shen J et al., Genet Med 2019;21(11):2442-2452（PMID 31160754，PMC7235630），ClinGen
    听力损失专家组的共识，读了全文；Wu CC et al., Genet Med 2017;19(1):6-12（PMID 27308839），只读了摘要。清单里
    「到成年早期约 17%」这个估计出自 Chai Y et al., Clin Genet 2015;87(4):350-355（PMID 24654934），没有读原文，是按专家组的转述写的。
  - CFTR 的 5T：Deignan JL et al., Genet Med 2020;22(8):1288-1295（PMID 32404922，PMC8268680），ACMG 的技术标准，读了全文里
    关于 5T 和 TG 重复的段落；Nykamp K et al., Hum Mutat 2021;42(9):1165-1172（PMID 34196078，PMC9292755），548,300
    人的测序研究，读了全文；Groman JD et al., Am J Hum Genet 2004;74(1):176-179（PMID 14685937，PMC1181905）和 Ni WH et al.,
    Asian J Androl 2012;14(5):687-690（PMID 22842702，PMC3734982），都只读了摘要。Nykamp 一文转述的较早数据
    （带这种组合的男性和孩子里各有多大比例出现症状）出自它引用的三项研究，其中两项没有读。
  - ClinVar 的记录名按 variation id 逐条核对过（17023、17000、178713、818605、242535）；清单里的人群频率是 gnomAD v4.1 的。
  - CFTR 那一段的检出记录怎么写，是在 1000 Genomes 的公开 DRAGEN 4.2.7 重分析上看的（3,202 个基因组的合并检出文件，
    以及其中 580 人这一段的读段；来源是上表的「1000 Genomes 的 DRAGEN 重分析」）。逐人的表只留在 `data/`，仓库里只有按大洲人群汇总的人数。
  - 直接从读段数 5T（`genomemo reads cftr-tract`）：方法是本项目自己写的，只调用 samtools。检验用的数据只在本机读取、不进仓库：
    HPRC 第 2 版和 HGSVC3 的组装序列（590 条单倍型这一段的序列；使用条款见下面 CYP21A2 一条）、1000 Genomes 的 DRAGEN 4.2.7
    重分析（281 人这一段的读段和变异记录）、纽约基因组中心的 BWA-MEM 比对（50 人）、1000 Genomes 的外显子组测序比对
    （IGSR 的 GRCh38 版，17 人）。逐人的表只留在 `data/`，模块说明里只有汇总数字。
- **GenCC 里 Supportive 一级的记录**（2026-12-10；规则和数字在 `src/genomemo/screen.py` 的说明里）：GenCC 2026-12 的导出文件里，这一级的 6,538 条记录全部由 Orphanet 提交，Orphanet 也没有提交别的级别。临床筛查只在它们不和 Definitive、Strong、Moderate 三级的记录矛盾时才读。
  规则只读已有的表；测量用的逐条结果留在 `data/results/supportive_rows/`，仓库里只有汇总数字。
- **「带一份不读成只是携带者」的规则**（2026-12-10；规则和数字在 `src/genomemo/screen.py` 的说明里）：规则本身只读已有的表（ClinVar、GenCC、ClinGen 的剂量评分）。
  - 测量时另外读了两份公开文件，只在本机读取、不进仓库：ClinGen Evidence Repository 的导出文件（2026-12-10 下载，
    34 MB；专家组对每个变异写明的遗传方式，当时用来对照，现在是筛查读取的数据源，见上一条）和 ClinVar 的
    `submission_summary.txt.gz`（2026-12-08 版，409 MB；规则运行时不需要它）。仓库里只有汇总数字。
  - ATM 截短变异与乳腺癌风险：Breast Cancer Association Consortium, N Engl J Med 2021;384(5):428-439（PMID 33471991），只读了摘要。
- **携带者筛查里 F8 和 RPGR 两处盲区的数字**（2026-12-10 测量；卡片上的句子在 `src/genomemo/carrier_plain.py`）：
  - F8 倒位占多大比例：Lakich D et al., Nat Genet 1993;5(3):236-241（PMID 8275087）；Feng Y et al., Haemophilia
    2021;27(1):e88-e92（PMID 33245802，PMC7898705）。模块说明里另引 Bagnall RD et al., Blood 2002;99(1):168-174（PMID 11756167）。
  - RPGR 的致病变异有多少在 ORF15：Lin S et al., Ophthalmol Retina 2024;8(7):699-709（PMID 38219857）；Liu X et al.,
    Front Genet 2022;13:999695（PMID 36276946）；Sharon D et al., Am J Hum Genet 2003;73(5):1131-1146（PMID 14564670）。
    用长读长重查的研究：Fabard M et al., Hum Genet 2026;145(1):20（PMID 41686256）。
  - 读了多少：Feng 2021 读的是 PubMed Central 的全文，表里的例数逐个核对过；其余只核对了 PubMed 的题录和摘要里的数字。
  - 测量用的公开数据：HPRC 第 2 版和 HGSVC3 的组装序列（使用条款见下面 CYP21A2 一条），以及 1000 Genomes 的 DRAGEN
    再分析里这两个基因区段的读段和变异记录。取下来的文件只留在 `data/`，仓库里只有汇总数字，没有任何一个样本的结果。
- **PharmCAT**：软件为 MPL-2.0，引用它 README 里列出的论文。PharmCAT 自己的声明：
  "PharmCAT is a research tool and that they are using PharmCAT at their own risk."
- **PGS Catalog**：Lambert et al., Nat Genet 2021;53:420 和 2024（doi:10.1038/s41588-024-01937-x），以及每个评分自己的论文。
  每个评分的许可读自权重文件头或元数据并存入数据湖；只限研究或学术用途的评分不收录（看自己的基因组不算研究）。
  面板 `panels/prs.yaml` 里的 18 个评分各自的论文（PMID）也写在面板里。
- **GIAB**：Zook et al. 以及所用的 release（v4.2.1）。
- **GIAB 基因组分层文件**：Dwarshuis, Kalra, McDaniel et al., The GIAB genomic stratifications resource for human reference
  genomes（bioRxiv 2023.10.27.563846）；所用的 release 是 v3.6。其中的片段重复来自 UCSC 的 genomicSuperDups，
  低可比对区域由 GEM（Derrien et al., PLoS ONE 2012;7:e30377）算出。来源：美国国家标准与技术研究院（NIST）。
- **IPD-IMGT/HLA**：Barker et al., Nucleic Acids Res 2026;54(D1):D1152-D1158；Robinson et al., HLA 2024;103(6):e15549；
  Robinson et al., Tissue Antigens 2000;55:280-287。
- **T1K**：Song et al., Genome Res 2023（PMID 37169596）。**Cyrius**：Chen et al., Pharmacogenomics J 2021（PMID 33462347）。
  **PyPGx**：见它的 README 列出的论文。**mosdepth**：Pedersen & Quinlan, Bioinformatics 2018。
- **SMNCopyNumberCaller**：Chen et al., Genet Med 2020（PMID 32066871）。报告里关于携带率和剩余可能性的数字各自带着 PMID。
- **Gauchian**：Toffoli, Chen et al., Commun Biol 2022;5:670（PMID 35794204；核对了 PMC 上的全文）。
  报告里关于 GBA1 与帕金森病的数字来自 Sidransky et al., N Engl J Med 2009（PMID 19846850）、Mitsui et al., Arch Neurol 2009
  （PMID 19433656）、Rana et al., Genet Med 2013（PMID 22935721）、Balestrino et al., Mov Disord 2020（PMID 32767585）和
  Anheim et al., Neurology 2012（PMID 22282650）；戈谢病的描述来自 GeneReviews（Hughes & Pastores，PMID 20301446）。
  这六篇只核对了 PubMed 上的摘要。
  检验用的数据只在本机读取、不进仓库：1000 Genomes 的 DRAGEN 重分析（含它自带的 GBA 调用结果）、纽约基因组中心的 BWA-MEM 比对、
  人类泛基因组参考联盟（HPRC）第 2 版的组装序列，以及同一批人的 Oxford Nanopore 长读长数据（1KG_ONT_VIENNA）。
  模块里只写了汇总数字，没有任何一个样本的结果。HPRC 数据的使用条款见下面 CYP21A2 一条。
- **CYP21A2（`genomemo reads cyp21a2`）**：方法是本项目自己写的，不用外部工具（只调用 samtools）。
  随代码发布的位点表 `src/genomemo/reads/cyp21a2_sites.tsv` 有 179 行：GRCh38 参考序列里基因和假基因 CYP21A1P 不同的 88 个碱基，
  和 ClinVar（2026-11-29 版）里 CYP21A2 另外 91 个致病单碱基变异；变异名称按 NM_000500.9，旧称取自 ClinVar 记录自己的别名，
  表型分类取自 EMQN 指南的表 6（Baumgartner-Parzer et al., Eur J Hum Genet 2020;28:1341-1367，PMID 32616876；核对了 PMC 上的全文）。
  表里每个位点另有两个比例：公开组装序列里，基因拷贝和假基因拷贝各有多大比例带着各自的碱基（260 份基因拷贝、259 份假基因拷贝）。
  这是汇总数字，不含任何一个人的序列、结果或样本编号。
  检验用的数据只在本机读取、不进仓库：1000 Genomes 的 DRAGEN 重分析（3,202 人各取这一段的读段）、纽约基因组中心的 BWA-MEM 比对（55 人）、
  人类泛基因组参考联盟（HPRC）第 2 版和 HGSVC3 的组装序列。模块里只写了汇总数字，没有任何一个样本的结果。
  这两套组装数据的条款，2026-12-09 读了原文：
  - HPRC 的数据使用说明（humanpangenome.org/data-use，日期 2025-04-14）写明数据属于公有领域，不受专利和版权限制；
    要求使用者不做任何可能重新识别参与者的事，不出售泛基因组参考；并请使用者致谢。按它给的原文：
    "We would like to acknowledge the Human Pangenome Reference Consortium (BioProject ID: PRJNA730823) and its funder,
    the National Human Genome Research Institute (NHGRI)."
  - HGSVC 的数据再利用声明（internationalgenome.org 上的 README_hgsvc_datareuse_statement）按 Fort Lauderdale 原则：
    数据可以使用，全局分析由联盟先发表，联盟的第一篇主要论文发表之后不再有这条限制；声明里没有写许可名称，也没有区分 HGSVC 的各期。
    HGSVC3 的论文已经发表：Logsdon et al., Nature 2025;644:430-441（PMID 40702183）。
  这里用到的只是每个位点上的汇总比例和逐人对照后的汇总数字；别的模块用到这两套数据时同样按这两条处理。
- **整基因缺失（`genomemo reads genedel`）**：方法是本项目自己写的，不用外部工具。等位基因的名字来自 PharmVar 的 CYP2A6 存档表
  （页面注明 2014-01-21 更新）和 PyPGx 0.28.0 的等位基因表；指南情况查的是 FDA 的 Table of Pharmacogenetic Associations、
  DailyMed 上 belzutifan 和 lazertinib 的美国说明书、CPIC 和 ClinPGx 的公开接口（查询日期写在每一行的 `guideline` 里）。
  报告里引用的论文：Lerman et al., Lancet Respir Med 2015（PMID 25588294）、Jakobsson et al., J Clin Endocrinol Metab 2006
  （PMID 16332934）、Strahm et al., Drug Test Anal 2015（PMID 26198073）、García-Closas et al., Lancet 2005（PMID 16112301）、
  Moore et al., Carcinogenesis 2011（PMID 21037224）、Langevin et al., Pharmacogenet Genomics 2010（PMID 20729793）。这六篇只核对了 PubMed 上的摘要。
  模块说明里另外引用的 Sherman et al., Sci Rep 2024（PMID 39354004）核对了 PMC 上的全文。
  报告里的东亚人群频率是从 1000 Genomes 的 DRAGEN 重分析自带的拷贝数结果里数出来的（585 位东亚人）；GSTT1 不在那份结果里，
  用的是检验样本里的计数，并写明不是随机抽样。
  检验用的数据只在本机读取、不进仓库：1000 Genomes 的 DRAGEN 重分析、纽约基因组中心的 BWA-MEM 比对、
  人类泛基因组参考联盟（HPRC）第 2 版和 HGSVC3 的组装序列与结构变异结果、GeT-RM 的共识分型（Pratt et al., J Mol Diagn 2016，
  PMID 26621101）、1000 Genomes 的 aCGH 探针数据（GEO GSE70188）。模块里只写了汇总数字，没有任何一个样本的结果。
  HPRC 和 HGSVC3 数据的使用条款见上面 CYP21A2 一条。
- **整段外显子的缺失和重复（`genomemo reads exons`）**：方法是本项目自己写的，不用外部工具。统计量文件的来源见上面
  「1000 Genomes 的 DRAGEN 重分析」一节。页面上关于 DMD 的一句引用 Bladen et al., Hum Mutat 2015（PMID 25604253）和
  Kong et al., BMC Med Genet 2019（PMID 31412794），两篇都核对了 PubMed 上的摘要。
  检验用的数据只在本机读取、不进仓库：1000 Genomes 的 DRAGEN 重分析（331 人各取基因外显子处的读段片段）、
  纽约基因组中心的 BWA-MEM 比对（30 人）、1000 Genomes 高覆盖度数据的结构变异结果、HGSVC3 和 HPRC 的组装变异结果、
  gnomAD v4.1 的结构变异位点文件。模块里只写了汇总数字，没有任何一个样本的结果。HGSVC3 和 HPRC 数据的使用条款见上面 CYP21A2 一条。
- **读 gVCF 的检验**（`genomemo ingest gvcf`）：检验用的数据只在本机读取、不进仓库，模块里只写了汇总数字。
  - GIAB v4.2.1 的 HG001 和 HG003 标准答案（NIST），条款同上表的 GIAB 一行。
  - DeepVariant 1.10.0 的示例输出（Google，`storage.googleapis.com/deepvariant/case-study-outputs/`）：数据桶里没有许可文件；程序本身是 BSD-3-Clause。
  - DeepVariant 对 1000 Genomes 的检出（Google，`storage.googleapis.com/brain-genomics-public/research/cohort/1KGP/`）：它的 README 没有写许可，
    请使用者引用 Yun et al., Bioinformatics 2020;36(24):5582-5589（doi:10.1093/bioinformatics/btaa1081），并附了 1000 Genomes 高覆盖度数据的致谢。
  - GATK 的测试数据（Broad，`storage.googleapis.com/gatk-test-data/`）：README 只写了「供测试 GATK 及相关工具的公开数据」，没有写许可。
  - 1000 Genomes 的 DRAGEN 重分析：见上面那一节。
  这四处的说明都是 2026-12-09 读的原文。
- **结构变异和拷贝数的导入**（`genomemo ingest sv`）：读的是测序公司自己给的 SV 和 CNV 文件，不调用任何外部工具。
  人群频率来自上表的 gnomAD v4.1 结构变异位点文件和 1000 Genomes 高覆盖度数据的结构变异结果（Byrska-Bishop et al., Cell 2022；
  这份结果把东亚人群记作 ASN），区域来自 ClinGen 的区域清单。这三个文件和已经在用的 gnomAD、1000 Genomes、ClinGen 文件出自同一发布，
  按上表同一行的条款处理，没有再单独查各文件自己的说明。
  检验用的数据只在本机读取、不进仓库：1000 Genomes 的 DRAGEN 重分析自带的 SV 和 CNV 文件（91 人，另有 1,126 人只读了几个基因处的记录）、
  HGSVC3 的长读长组装变异结果（1.0 版，63 人）、1000 Genomes 结构变异结果里同一批人的基因型。模块里只写了汇总数字，没有任何一个样本的结果。
  HGSVC3 数据的使用条款见上面 CYP21A2 一条。
- **结构变异线索**（`genomemo candidates sv`）：只读已经导入的表，以及上表已有的 ClinGen、GenCC、gnomAD 和 1000 Genomes 数据；
  不下载新数据，不调用外部工具。检验用的也是上一条列出的那些公开数据，模块里只写了汇总数字。
- **α-地中海贫血缺失的断点坐标**：ITHANET（IthaGenes）收录的各缺失类型，条目编号写在 `src/genomemo/reads/hba.py` 里。
  检验用的数据只在本机读取、不进仓库：1000 Genomes 的 DRAGEN 重分析、纽约基因组中心的 BWA-MEM 比对、
  以及同一批人的 Oxford Nanopore 长读长数据（1KG_ONT_VIENNA）。模块里只写了汇总数字和 139 个公开样本的平均深度比例。

- **Haplogrep 3**：Schönherr et al., Nucleic Acids Res 2023（PMID 37070190）。**PhyloTree 17 Forensic Update**：
  Dür et al., Int J Mol Sci 2021（PMID 34072215）。**Yleaf**：Ralf et al., Mol Biol Evol 2018（PMID 29518227）。
  **YFull YTree**：注明 YFull 和版本号（v14.01）。检验时对照的父系分型来自 Poznik et al., Nat Genet 2016（PMID 27111036），
  母系对照是 1000 Genomes 第三期的线粒体序列；检验数据只在本机读取，不进仓库，模块里只写了汇总数字。

- **线粒体 DNA**（`src/genomemo/mito.py`）：MT-RNR1 的判读依据是 CPIC 的氨基糖苷类抗生素指南，
  McDermott et al., Clin Pharmacol Ther 2022（PMID 34032273）；等位基因清单和建议文字读自 PharmCAT 3.4.0 的发布包。
  线粒体频率来自 gnomAD v3.1（Laricchia et al., Genome Res 2022，PMID 35074858）。致病与否只看 ClinVar。
  **MITOMAP 没有使用**：它的网站拒绝自动下载，条款（CC BY 3.0，并声明不用于自我诊断）只读到一份存档副本。
  检验用的数据只在本机读取、不进仓库：1000 Genomes 的 DRAGEN 重分析（3,202 人的线粒体检出）、纽约基因组中心的 BWA-MEM 比对、
  1000 Genomes 第三期的线粒体序列。模块里只写了汇总数字。

## 这个项目调用但不附带的软件

bcftools、samtools、htslib（MIT/Expat）；DuckDB（MIT）；PLINK 2（GPLv3）；PharmCAT（MPL-2.0）；
OpenJDK（GPL-2.0 加 Classpath 例外）。它们作为独立程序运行，需要你自己安装。

从读段做分析的几个步骤还会调用下面这些，同样由你自己安装（放在 `data/tools/` 或 PATH 里），本项目不附带、不修改它们：

- **mosdepth**（MIT）：测序深度。
- **Cyrius 1.1.1**（Illumina）：CYP2D6 分型。安装包的许可写的是 PolyForm Strict 1.0.0：允许个人和非商业使用，
  **不允许再分发，也不允许分发改动过的版本**，不包含商业使用。它的源文件头还留着更早的 GPL-3.0 声明，以安装包的许可为准更稳妥。
- **PyPGx 0.28.0**（MIT）：CYP2D6 的第二意见，可选。它内部用 Beagle 做定相，Beagle 的许可没有单独查。
- **T1K 1.0.10**（MIT）：HLA 分型。
- **ExpansionHunter 5.0.0**（Illumina）：重复序列扩增的次数。v5.0.0（2021 年 8 月，也是最后一个发布版）的 LICENSE.txt 是 Apache-2.0，
  但同一个版本的 COPYRIGHT.txt 还留着更早的 GPL-3.0 声明；仓库主分支在 2022 年 12 月把许可改成了 PolyForm Strict 1.0.0
  （只许个人和非商业使用，不许再分发和改动），之后没有再发布。发布包里没有许可文件。安装说明固定在 v5.0.0；
  本项目只把没有改动过的程序当作独立程序调用，不附带、不再分发；程序会读取你装的那份旁边的 LICENSE 文件，没有时记下这个版本标签的许可。
  位点坐标来自它自带的 GRCh38 目录，逐个对着参考序列核对过。
- **重复序列位点的分界**（`panels/repeats.yaml`）：每个位点的「正常、中间范围、外显不全、致病」分界来自 GeneReviews 的相应章节、
  专业指南（EMQN 等）和原始论文，条目里逐条写了出处、读到的方式（全文、只读了摘要、没有核实）和日期。GeneReviews 的网页当时被验证码挡住，
  读的是 NCBI 提供的全书 XML 存档（2026-12-01 的版本）。目录里只有数字和我们自己写的说明，没有照搬原文。
- **WhatsHap 2.8**（MIT，从安装包的元数据里读到的）：读段定相。PyPI 上没有 macOS 的预编译包，安装时会在本机编译（约 1 分钟）。
- **SMNCopyNumberCaller 1.1.2**（Illumina）：SMN1、SMN2 拷贝数。v1.1.2 这个版本（2021 年 7 月）的 LICENSE.txt 是 Apache-2.0；
  仓库主分支在 2022 年 12 月把许可改成了 PolyForm Strict 1.0.0（只许个人和非商业使用，不许再分发和改动），代码没有变。
  安装说明固定在 v1.1.2；程序会读取你装的那份的 LICENSE 文件，并把许可名称和结果记在一起。
- **Gauchian 1.0.2**（Illumina）：GBA1 里被假基因 GBAP1 遮住的变异。v1.0.2 这个版本的 LICENSE.txt 是 GPL-3.0；
  仓库主分支在 2024 年 2 月把许可改成了 PolyForm Strict 1.0.0（只许个人和非商业使用，不许再分发和改动）。
  安装说明固定在 v1.0.2；本项目只把它当作独立程序调用，不导入它的代码；程序同样会读取你装的那份的 LICENSE 文件，
  并把许可名称和结果记在一起。

罕见变异线索里的剪接预测调用下面这个，同样由你自己安装，本项目不附带、不修改它：

- **SpliceAI 1.3.1**（Illumina）：预测一个变异会不会改变剪接。许可分两层，都对着原文核对过（2026-12-08）：
  v1.3.1 这个版本的 LICENSE 和安装包的元数据写的是 GPLv3，没有单独提模型；仓库主分支后来把代码改成了 PolyForm Strict 1.0.0，
  并写明训练好的模型按 CC BY-NC 4.0 提供，「供学术和非商业使用」，商业使用要向 Illumina 另行购买。
  本项目按较严的那一层对待：只在自己的电脑上、对自己的基因组、非商业地运行；只把没有改动过的程序当作独立程序调用，
  不导入它的代码，不附带、不再分发程序和模型，也不发布它打出的分数表。没有安装时这一步跳过，剪接保持「没有评估」。
  Illumina 另外提供预先算好的全基因组分数表，需要注册且同样有非商业限制，本项目没有使用。

母系和父系单倍群还会调用下面两个，同样由你自己安装，本项目不附带、不修改它们：

- **Haplogrep 3 3.3.2**（MIT）：线粒体单倍群。用 PharmCAT 的那个 Java 运行。
- **Yleaf 4.1.7**（GPL-3.0）：Y 染色体单倍群。它的 LICENSE.txt 是 GPL-3.0，而安装脚本的元数据写的是 MIT；以 LICENSE.txt 为准。
  本项目只把它当作独立程序调用：自己读出每个标记位点的状态，再交给它分类。运行时关掉了它的版本检查，它不联网。
- 没有采用 yhaplo（23andMe）：它的许可只授予以发表为目的的非商业研究，个人使用不在其内。

## 没有核实的部分

- ClinVar 自己的使用说明页当时打不开（验证码），上面依据的是 NCBI 的总政策。
- ACMG SF v3.3 论文正文的版权声明没有读到（出版方页面拒绝访问）。
- ACMG 携带者筛查清单：出版方的 PDF 和网页没能打开（验证码），补充材料 Table S1 没有读。清单来自 PubMed Central 的作者稿全文，用两种方式各读了一遍（NCBI 的两个接口），逐格一致，之后又独立重读了一遍，基因和所在的表全部相同。
- DPWG（荷兰 KNMP）原始指南和 FDA 表格、说明书文字各自的条款没有单独查。
- OMIM 的条款没有查。这个项目只把 MIM 编号当标识符用，不使用 OMIM 的文字。
- 1000 Genomes 的 DRAGEN 重分析没有写明许可（见上）。
- PolyForm Strict 的条文没有逐条读，上面对 Cyrius 的概括来自它的安装包元数据和许可名称。
- 报告里 SMN1 一节引用的论文，核对过摘要的是携带率（PMID 21364876、32205292）、方法（32066871）和标记位点（33724218）；
  「两份拷贝之后仍是携带者的可能性」来自 PMID 19625283、21811307 的正文表格，没有逐一对照原表。
- ITHANET 的使用条款没有查；这里只引用了它记录的断点坐标并注明出处。1KG_ONT_VIENNA 数据的使用条款也没有单独查。
- 报告里 α-地中海贫血一节引用的论文，核对过摘要的是 PMID 28424478、15113860、20301608、27080228；
  各类缺失在各省的具体携带率没有写进报告，因为那些数字来自正文表格，没有逐一对照。
- 单倍群：四个许可（Haplogrep 3、PhyloTree FU 的发布包、Yleaf、YFull YTree）是对着各自仓库的许可文件核对的；
  PhyloTree 原始网站（phylotree.org）和 1000 Genomes 第三期线粒体序列的使用条款没有单独查。
  yhaplo 的许可是按许可文件的原文概括的，没有请人做法律上的解读。报告里不引用任何单倍群的人群频率，所以没有这方面的出处。
- 线粒体：gnomAD 的条款页在检查时没能打开，上面按 gnomAD v4.1 那一行已经核对过的条款（CC0）处理，v3.1 的线粒体文件没有单独的许可声明。
  MITOMAP 的条款只读到存档副本，所以没有使用它的数据。两篇论文（PMID 34032273、35074858）只核对了 PubMed 的题录，没有重读正文。
- EBI 的 CRAM 参考序列库的使用条款没有单独查；从它取回的是公开参考序列，发送的只有序列的校验和。
