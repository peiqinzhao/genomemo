# genomemo

中文 | [English](README.en.md)

在自己的电脑上分析自己的全基因组数据：把测序公司给的 VCF 变成一个可以随时提问的本地数据库，配一个本地网页看结果，
还可以让 AI 来查数据、解释结果。

*English: a local, query-first toolkit for exploring your own whole-genome sequencing data. It turns a VCF into a
Parquet lake queried with DuckDB, runs a clinical screen (ClinVar), rare-variant leads, pharmacogenomics (PharmCAT),
a curated trait panel, ancestry and polygenic scores, and shows the results in a local web page with a
plain-language report. An LLM can query the
data through a chat page or an MCP server. The interface and the interpretation text are in Chinese and in English
(switch at the top right of a page; see [README.en.md](README.en.md)); the trait
panel and the frequency sources are chosen for East Asian, especially Han Chinese, genomes. Not a clinical test.*

页面、报告和解读文字有中文和英文两种，在页面右上角切换。中文是原稿；英文由 AI 助手对照中文写出并逐条核对过数字和措辞，
没有经过专业译者或临床人员审校，两者不一致时以中文为准。

![报告首页：用通俗的话说明结果、有多确定](docs/screenshots/report.png)

<table>
<tr>
<td width="50%"><img src="docs/screenshots/traits.png" alt="性状页"><br>性状：每条带证据等级和文献</td>
<td width="50%"><img src="docs/screenshots/chat.png" alt="提问页"><br>提问：AI 先查本机数据再回答，可以追问</td>
</tr>
</table>

![多基因评分：这份基因组在 500 位东亚参考者里的位置](docs/screenshots/prs.png)

*截图里的是公开的测试样本 GIAB HG005（Genome in a Bottle 的汉族男性基准数据），不是任何使用者的基因组。*

## 先读这一段

- **这不是临床检测，也不是医疗器械。** 它是给个人探索自己基因组用的软件，用于学习和研究，没有经过临床验证。
- **「没查到」不等于「没有」。** VCF 只记录和参考基因组不同的位置。某个位置没有记录，只有在它「测得到」时才能说你和参考序列一样，
  否则答案是「无法判断」。这个项目的所有结果都区分这两种情况，无法判断的从不写成「正常」。
- **有些东西它看不到**：大片段的缺失和重复（测序公司另给的结构变异文件可以导入并挑出值得留意的线索，但短读长只找得到真实变化的一半左右）、很长的重复序列扩增的确切长度、
  有近似拷贝的基因（如 PMS2）、F8 基因的两种倒位（重型血友病 A 最常见的病因）、RPGR 基因 ORF15 外显子中段的变异
  （那一段是很长的重复序列，短读长经常读错）。只有变异列表（VCF）、
  没有原始读段（CRAM）时，CYP2D6 和 HLA 分型、SMN1 拷贝数、α-地中海贫血的缺失、GBA1 里被假基因遮住的变异、CYP21A2 的拷贝数、
  CYP2A6 等四个基因的整基因缺失、亨廷顿病和脆性 X 这类重复序列扩增也看不到。
  这些地方没有发现，不代表没有问题：在 GBA1、PMS2、CYP21A2 与假基因几乎相同的区段里，以及 RPGR 的那一段里，没有记录一律读成「无法判断」，读到的致病变异也先归入「检测质量待确认」。
  CYP21A2 即使有读段，也只读得出拷贝数和「是否携带」的线索。
  详见[路线图](ROADMAP.md)。
- **风险是对人群说的，不是对你个人的预测。** 携带某个变异、处在某个分位，多数时候并不意味着会得病。
- **不要根据这里的结果自行开始、停止或调整任何药物。** 任何可能影响医疗决定的发现，先在有资质的临床实验室复核，
  再和医生或遗传咨询师讨论。
- **结果可能让人意外**，比如肿瘤易感、遗传病携带状态、阿尔茨海默病风险（APOE）。后者这类条目在网页上默认折叠，由你决定看不看。
- **AI 的回答可能出错。** 提问页和 MCP 里的回答由语言模型生成；它读到的查询结果（包括基因型）会发给模型提供方。

软件按「现状」提供，不附带任何担保；作者不对依据其输出所做的任何决定负责。代码以 Apache-2.0 许可发布，见 [LICENSE](LICENSE) 和 [NOTICE](NOTICE)。

## 它能回答什么

| 页面 | 内容 |
|---|---|
| 报告（首页） | 给没有遗传学背景的人看的概览。每条先说对你意味着什么，再说有多确定（确定 / 比较确定 / 仅是线索；无法判断的单列）。由固定规则生成，不用 AI，可以打印带给医生 |
| 临床发现 | 你携带的、ClinVar 认定致病或可能致病的变异，按「值得和医生讨论 / 值得留意 / 只是携带者 / 证据有争议」分级。另有「携带者筛查」一节：按 ACMG 推荐的 113 个基因逐个回答是不是携带者，并写明每个基因测到了多少、哪些变异类型看不到。线粒体 DNA 单独一节：那里看的是带有某个变异的拷贝占多大比例。少数已知的轻型致病变异（GJB2 的 p.Val37Ile、p.Met34Thr，CFTR 的 5T）按一张有出处的清单单独解读：带一份不同于通常的携带者，带两份也不是典型疾病的基因型；有读段时，CFTR 的 5T 另外直接从读段数一遍 |
| 罕见变异线索 | ClinVar 没有结论、但预测会破坏蛋白的罕见变异，以及不打乱读码框、只让蛋白多出或少掉几个氨基酸的罕见插入缺失；装了 SpliceAI 时，还包括外显子边界附近、预测会改变剪接的罕见变异。也看基因编码序列开始之前的一段里、凭空多出一个「起始信号」的罕见变异（细胞可能从错误的位置开始读，在一些基因里会让正常蛋白变少）。全部只是线索，不是诊断；落在读段难以准确定位的区域（片段重复等）里的自动降一级 |
| 用药 | 用 PharmCAT 判定用药相关基因，匹配 CPIC、DPWG、FDA 的建议。有原始读段（CRAM）时，CYP2D6 和 HLA-A、HLA-B 用专门工具从读段判定后一并交给它；数据里有线粒体时，MT-RNR1（氨基糖苷类抗生素致聋）也一并交给它 |
| 性状 | 56 个有文献依据的位点和单倍型：酒精代谢、乳糖、咖啡因、ABO 血型（由基因推断，不能代替血型鉴定）、血脂和血糖相关位点、几种常见遗传病位点等，每条带证据等级 |
| 祖源 | 大洲比例、最接近的东亚参考人群、在汉族南北方向上的位置。不到省份。可选的「更广的参考人群」：在 78 个公开参考人群里最接近哪一组，只报分不开的一组人群，不报单个人群。另有母系（线粒体 DNA）和父系（Y 染色体）单倍群：各代表一条祖先线 |
| 多基因评分 | 18 项常见病和性状的评分在东亚参考人群里排在什么位置：心血管和代谢（冠心病、2 型糖尿病、中风、房颤、高血压、肥胖、LDL 胆固醇），癌症（乳腺癌、前列腺癌、结直肠癌、胃癌、食管癌、宫颈癌、卵巢癌），其他（骨质疏松、哮喘、胆结石），以及用来检验流程的身高。全部只是线索，不给个人的患病概率；血压、体重、血脂、骨密度这类能直接测量的，页面写明测出来的数值才是答案 |
| 基因、位点查询 | 任意基因或 rsID 的基因型、覆盖情况、ClinVar 背景和人群频率 |
| 提问 | 直接问问题，AI 查数据后回答，可以追问，回答可以存为笔记 |

人群频率用的是 gnomAD v4.1 和 WBBC（汉族全基因组队列），所以对东亚人群，尤其汉族，最合适。其他人群可以用，
但性状面板的选择和频率的解读没有为他们调整过。

## 隐私

- 所有个人数据（基因组、数据库、分析结果、笔记、聊天记录）都在 `data/` 目录里，这个目录不进 git。
- 程序本身不会把基因型发给任何外部服务。唯一的联网查询是把 rsID 换成坐标，只发送这个公开编号；设置 `GENOMEMO_OFFLINE=1` 可以关掉。
- 网页只和本机通信，不加载任何外部脚本、字体或统计代码；外部链接只在你点击时打开。
- **让 AI 解读是例外，而且是你主动选的**：在 Claude Code 里问、用网页的提问页、通过 MCP 连接聊天应用，这三种方式下
  AI 读到的查询结果都会作为对话内容发给模型提供方。不想这样，就只用网页的其他页面和命令行，它们完全离线。
- 发给 AI 的工具结果里，本机的绝对路径（含用户名）会先被替换掉。

## 快速开始

需要 macOS 或 Linux（Linux 见下面的说明），8 GB 内存可以跑，磁盘约 30 GB（其中 gnomAD 频率 19 GB）。

**1. 安装工具**

```
# macOS
brew install bcftools samtools htslib uv openjdk@21 node
brew install plink-ng          # 只有祖源模块需要
brew install mosdepth          # 只有从 CRAM 计算可评估区域时需要
```

bcftools 需要 1.25 或更新；Node.js 需要 22.22 或更新；Java 17 或更新。

**2. 安装并下载公开数据**

```
uv sync
uv run genomemo setup              # 下载参考序列和知识库（约 23 GB），建好所有样本共用的表；中断后重跑会接着下
uv run genomemo setup --ancestry   # 可选：再下载 1000 Genomes（3.7 GB）并建祖源参考
uv run genomemo prs fetch          # 可选：多基因评分的权重文件（约 150 MB，来自 PGS Catalog）；需要先建好祖源参考
uv run genomemo prs build          # 约 2 分钟，峰值内存约 2.5 GB
```

**3. 用公开的测试基因组试一遍**

```
uv run genomemo fetch giab_hg005   # GIAB 的汉族男性样本 HG005（基准数据，只有 1–22 号染色体）
```

新建 `data/samples.toml`：

```toml
[HG005]
label = "GIAB HG005, test sample"
sex = "male"
vcf = "raw/HG005/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
callable_bed = "raw/HG005/HG005_GRCh38_1_22_v4.2.1_benchmark.bed"
```

```
uv run genomemo pipeline HG005   # 导入、注释、频率、临床筛查、用药、性状、线索、祖源、多基因评分
                                 # 实测约 5 分钟、峰值内存 2.3 GB；建了多基因评分参考的话再多 3 到 4 分钟
```

**4. 打开网页**

```
cd web && npm install && npm run build && cd ..
uv run genomemo serve   # http://127.0.0.1:8765
```

## 加入你自己的基因组

1. 把 VCF（GRCh38）放到 `data/raw/<样本名>/`；有 CRAM 的话连同索引（`.crai`）一起放进去。
2. 在 `data/samples.toml` 里登记 `vcf`、`sex`，再加下面三项里至少一项：
   - `callable_bed`：测序公司给的「哪些区域测得到」的 BED 文件；
   - `gvcf`：测序公司给的 gVCF，要和 VCF 出自同一次检测。程序直接从它读出可评估区域，比从读段推算更准、更快；
   - `cram`：原始读段。没有前两项时，程序从它算出可评估区域；下面「需要读段的分析」也都用它。gVCF 和 CRAM 都有时，两个都登记。
3. 可选：测序公司另给了结构变异（SV）和拷贝数（CNV）的 VCF 时，登记为 `sv_vcf` 和 `cnv_vcf`。程序会导入它们，并挑出值得留意的线索（见下）。
4. `uv run genomemo pipeline <样本名>`。

```toml
[me]
label = "my genome"
sex = "male"
vcf = "raw/me/me.vcf.gz"
cram = "raw/me/me.cram"
# gvcf = "raw/me/me.g.vcf.gz"   # 有 gVCF 的话
```

结构变异和拷贝数文件：`genomemo ingest sv <样本名>` 把两个文件读成表（`sv`、`sv_genes` 等），标出每个事件碰到哪些基因、
在人群里多常见、有多可信；`pipeline` 会自动运行它，每个样本一两秒。人群频率和 ClinGen 区域要先下载并建表（共 3.5 GB，
其中 1000 Genomes 那份很慢，约一小时）：依次 `genomemo fetch clingen_regions`、`genomemo fetch gnomad_sv`、`genomemo fetch 1kg_sv`，
再 `genomemo ingest sv-reference`；不下载也能导入，只是没有频率。
导入之后，`genomemo candidates sv <样本名>`（`pipeline` 会自动运行，不到 1 秒）从中挑出落在已知致病基因编码区、在人群中不常见、
检测比较可靠的缺失、重复和插入，显示在「罕见变异线索」页的「大片段变化」一节和报告里。它们全部只是线索，不是诊断；
在 91 个公开基因组上试过，没有一人得到最高一级的线索。
短读长只找得到一半左右的真实结构变异，所以表里没有记录不说明没有。规则和检验数字见 [ROADMAP.md](ROADMAP.md)。

为什么需要其中一项：VCF 只列出和参考序列不同的地方。没有可评估区域，程序无法区分「和参考序列一样」和「没测到」，
所有「未携带」都会变成「无法判断」。目前只支持 GRCh38，CRAM 必须是按这份参考序列比对的（程序会核对校验和）。

gVCF 由 `genomemo ingest gvcf <样本名>` 读取（`pipeline` 会自动运行；30x 基因组实测 4.5 到 12 分钟，内存 0.35 GB）。
它必须和 VCF 来自同一次检测。程序会核对两个文件是不是同一个人的，对不上就拒绝；同一个人的另一次检测它分辨不出来，
这时两次检测不一致的位置不算可评估。男性的 X、Y 染色体只有一份拷贝，只读 gVCF 时那里的可评估范围
会少约六分之一；同时登记了 CRAM 时由读段补回。线粒体 DNA 的可评估区域在有 CRAM 时也取自读段（线粒体的结果是「占读段的比例」，
要问的是「有没有占 10% 以上却没报出来的碱基」，这只有读段那一步回答）。所以两个文件都登记时，`pipeline` 两步都跑，
从读段推算那一步在 30x 基因组上约 37 分钟。在 DRAGEN、DeepVariant 和 GATK 的公开 gVCF 上实测过，都能直接读。
gVCF 里有一类零散的位置，检测程序自己给的基因型质量分很低，别的都正常。它们不算可评估；但 gVCF 和 CRAM 都登记时，
如果读段里也没有看到别的碱基，单个位点的查询会写明「很可能和参考序列一样，仅是线索」，结论仍是「无法判断」。
用药基因的判定用到这类位置时，结果照常给出，但只算线索，页面和报告会写明原因。
对照 GIAB 的标准答案，每一万个真实变异里被读成「和参考序列一样」的，DRAGEN 约 2 个，DeepVariant 和 GATK 是 13 到 15 个，
其中九成左右落在短读长难以定位的区域。规则和检验数字见 [ROADMAP.md](ROADMAP.md)。

### 剪接预测（可选）

罕见变异线索默认只看外显子两端各两个碱基上的剪接位点。装上 SpliceAI 之后，`genomemo ingest splice`（`pipeline` 会自动运行）
在本机给你携带的、位于致病基因外显子边界附近的罕见变异打分，分数达到 0.2 的列进「罕见变异线索」，最多到「值得留意的线索」一级。
变异不会发到任何地方。第一个基因组约 5 分钟，安装后占 1.3 GB。
临床发现里，一条致病记录如果本身不改变蛋白质的氨基酸（比如同义变异），也会带上这个预测的结果，作为它致病的一种可能解释；
它只是说明，不改变这条发现的级别。

```
uv venv --python 3.11 data/tools/spliceai/venv
uv pip install --python data/tools/spliceai/venv/bin/python spliceai==1.3.1 tensorflow==2.15.1 \
    'numpy<2' setuptools==80.9.0 pandas==2.2.3 biopython==1.86
```

- **许可**：SpliceAI 1.3.1 的代码是 GPLv3，训练好的模型是 CC BY-NC 4.0（只许个人和非商业使用）。本项目不附带它，详见 [DATA_SOURCES.md](DATA_SOURCES.md)。
- **它看不到的**：内含子深处（离外显子超过 50 个碱基）和外显子中不编码蛋白质的部分不评估。内含子深处实测过：每人会多出 28 到 47 条预测，其中已知致病的不到千分之一，所以没有收（数字见 [ROADMAP.md](ROADMAP.md)）。
- **分数低不等于剪接正常**：对照两批有实验结果的公开数据，评估范围内真实的剪接改变它找到 74% 和 38%。
- **多数预测是无害的**：六个公开基因组里，每人有 10 到 18 个达到分数的罕见变异。只有 RNA 检测或临床实验室能确认剪接是否改变。

### 需要读段的分析

| 命令 | 做什么 | 需要的工具 | 实测耗时（30x，8 核笔记本） |
|---|---|---|---|
| `genomemo reads callable <id>` | 算出可评估区域：读段够深、不是深得离谱、读段里没有 VCF 漏报的变异 | mosdepth、bcftools | 37 分钟，最大的进程占 1 GB 内存 |
| `genomemo reads cyp2d6 <id>` | CYP2D6 分型，包括整基因缺失、重复和与假基因 CYP2D7 的杂合 | Cyrius；PyPGx 可选，作为第二意见 | 1 到 3 分钟 |
| `genomemo reads hla <id>` | HLA-A、-B、-C、-DRB1、-DQA1、-DQB1、-DPA1、-DPB1 分型，精确到两段编号 | T1K | 10 到 30 分钟 |
| `genomemo reads smn <id>` | SMN1、SMN2 各有几份拷贝：脊髓性肌萎缩症（SMA）的携带者筛查 | SMNCopyNumberCaller | 半分钟 |
| `genomemo reads hba <id>` | α-地中海贫血的基因缺失：-α3.7、-α4.2、--SEA 等 | 只需要 samtools | 1 秒 |
| `genomemo reads gba1 <id>` | GBA1（戈谢病）：被假基因 GBAP1 遮住、VCF 常常漏掉的致病变异（L444P、重组型等） | Gauchian | 约 1 分钟 |
| `genomemo reads cyp21a2 <id>` | CYP21A2（先天性肾上腺皮质增生症）：基因和假基因 CYP21A1P 合计有几份拷贝，以及有没有携带的迹象（只算线索） | 只需要 samtools | 1 秒 |
| `genomemo reads cftr-tract <id>` | CFTR 内含子 9 的 TG/T 重复：直接从读段数，回答有没有清单上的 5T，不依赖检测程序怎么写这一段 | 只需要 samtools | 不到 1 秒 |
| `genomemo reads genedel <id>` | 东亚人里常见的四个整基因缺失：CYP2A6（\*4）、GSTM1、GSTT1、UGT2B17 各有几份 | 只需要 samtools | 2 秒 |
| `genomemo reads repeats <id>` | 重复序列扩增：亨廷顿病、脆性 X 综合征、强直性肌营养不良等 24 个位点的重复次数 | ExpansionHunter | 13 秒 |
| `genomemo reads exons <id>` | 携带者筛查的 108 个基因里，整段外显子的缺失和重复（例如杜氏肌营养不良的 DMD） | 只需要 samtools | 5 秒 |
| `genomemo reads phase <id>` | 读段定相：挨得很近的两个杂合变异是在同一份拷贝上，还是两份拷贝上各一个 | WhatsHap | 全基因组约 1 小时（三条染色体同时算） |

`genomemo pipeline` 在样本有 `cram` 时会自动跑这几步；哪个工具没装就跳过并提示，对应的结果保持「没能判定」。
CYP2D6 和 HLA-A、HLA-B 的结果会交给 PharmCAT，所以可待因、他莫昔芬、卡马西平、别嘌醇这些药的建议才出得来。
SMN1、α-地中海贫血和 GBA1 的结果出现在报告的「携带者状态」一节：查到的列为携带者；没查到的写明「没有发现」以及这一项查不到什么；
定不出来就是「无法判断」，从不写成正常。GBA1 的致病变异同时是帕金森病的风险因素；这一点单独成条、默认隐藏，
由读报告的人决定看不看，条目里只有人群数字，不给个人概率。
CYP21A2 的结果也在这一节，但读法不同：拷贝数比较可靠；「有携带的迹象」只算线索，写的是「如果属实，这就是携带者的样子」，
不直接写成携带者，要由临床实验室用基因测序加 MLPA 确认；大约每 8 人里有 1 人是「读到了拷贝数，是否携带判断不了」；
「没有看到迹象」也不等于不是携带者。
四个整基因缺失的结果列在报告「用药」一节的末尾，只作为信息，不计入统计：这些缺失在东亚人里很常见，不是疾病，
其中只有 UGT2B17 两份都缺失这一种情况，有一条写给医生的提示（抗肿瘤药 belzutifan，来自 FDA 的表和美国说明书）。
重复序列扩增的结果在报告「与健康相关的发现」一节的末尾：读段完整跨过的等位基因给出次数，更长的只说「至少多少次」；
超出正常范围的一律只算线索（没有经实验室确认的扩增可以用来检验这个方法），「没有看到变长」也写明它排除不了什么。
24 个位点里有 16 个对应目前没有办法阻止病程的成年发病神经系统疾病（如亨廷顿病），这些位点无论结果如何都默认隐藏，由读报告的人决定看不看。
整段外显子的缺失和重复的结果在临床发现页的「携带者筛查」和报告的「携带者状态」一节：看到可信的缺失（两个以上外显子）时，
这个基因标为「说不清」，写明「如果是真的，这就是携带者的样子」，并请临床实验室用 MLPA 或 qPCR 确认，不直接写成携带者；
多出的拷贝和证据较弱的缺失只是一条备注，因为测序深度分不出多出的那份在不在基因里。什么都没看到时写的是「读了多少个外显子，
没有看到拷贝数变化」和检出下限：模拟少一份拷贝时，两个外显子找到 70%，三到五个 97%，整个基因 99%，单个外显子只有 16% 且只算线索。
测序公司的结构变异文件里报告的、去掉了整个编码外显子的缺失，现在也同样把基因标为「说不清」。
读段定相的结果由临床筛查、罕见变异线索和性状面板使用：同一个隐性遗传基因里有两个致病变异时，能分清「在同一份拷贝上，只是携带者」
和「两份拷贝上各一个，符合发病条件」。它只在可靠的范围内下结论（相距不到 500 个碱基的两个单碱基变异）；
含插入缺失或相距更远的只给一句提示，判定仍是「相位未知」。同一个基因里的两个变异通常相距更远，所以多数时候答案还是未知。

这些结果是从读段推断的，不是临床检测：报告里最多标「比较确定」，涉及用药决定前需要由临床实验室确认。
准确度是在公开样本上测的，写在各模块文件开头（`src/genomemo/reads/*.py`）：从读段算出的可评估区域对 SNV 接近直接读 gVCF 的结果，
对插入缺失差一些（所以有 gVCF 时优先用它）；CYP2D6 和 HLA 各自对照了公开的参考分型；SMN1 对照了公开样本的实验室结果（MLPA）；
α-地中海贫血的缺失对照了同一批人的长读长测序；GBA1 对照了公开样本的完整组装序列和一篇论文里经长读长确认的结果；
CYP21A2 对照了 280 位公开样本的完整组装序列：拷贝数有 279 位一致；携带的迹象弱得多，规则先定死、再看留作检验的那一半，
10 位携带者找到 8 位，145 位非携带者里有 1 位被错判，没有实验室确诊的携带者可以对照；
整基因缺失对照了公开样本的完整组装序列和 GeT-RM 的实验室分型。
重复序列的次数对照了公开样本的长读长组装序列和三口之家。
整段外显子的缺失和重复是先把规则定死、再在没参与定规则的公开基因组上检验的：165 人里可信一档没有误报、较弱一档 2 条，
另外新取的 66 人里是 0 条和 1 条；没有经实验室（MLPA）确认的携带者可以对照，多出的拷贝也没有独立的答案。
后七项都在两种比对软件（DRAGEN、BWA-MEM）的数据上各跑了一遍。读段定相对照的是一个公开三口之家里父母的基因型。

外部工具由你自己安装，本项目不附带也不修改它们（Cyrius 的许可只允许个人和非商业使用，见 `DATA_SOURCES.md`）：

```
# Cyrius（装进独立环境）
uv venv data/tools/cyrius/venv && uv pip install --python data/tools/cyrius/venv/bin/python cyrius==1.1.1
# T1K（从源码编译，需要 C++ 编译器和 zlib；放到 data/tools/t1k/<版本>/，或用 GENOMEMO_T1K 指向 run-t1k）
git clone --branch v1.0.10 https://github.com/mourisl/T1K && cd T1K && make genotyper analyzer fastq-extractor
# SMNCopyNumberCaller（v1.1.2 这个版本是 Apache-2.0；主分支后来改成了只许非商业使用的许可）
git clone --depth 1 --branch v1.1.2 https://github.com/Illumina/SMNCopyNumberCaller data/tools/smncopynumbercaller/v1.1.2
uv venv --python 3.13 data/tools/smncopynumbercaller/venv
uv pip install --python data/tools/smncopynumbercaller/venv/bin/python numpy scipy statsmodels pysam
# Gauchian（v1.0.2 这个版本是 GPL-3.0；主分支后来改成了只许非商业使用的许可）
git clone --depth 1 --branch v1.0.2 https://github.com/Illumina/Gauchian data/tools/gauchian/v1.0.2
uv venv --python 3.13 data/tools/gauchian/venv
uv pip install --python data/tools/gauchian/venv/bin/python numpy scipy statsmodels pysam
# ExpansionHunter 5.0.0（这个版本的 LICENSE.txt 是 Apache-2.0；macOS 版是 x86_64 程序，Apple 芯片上需要 Rosetta 2；Linux 用 linux_x86_64 的包）
mkdir -p data/tools/expansionhunter
curl -L -o data/tools/expansionhunter/eh.tar.gz https://github.com/Illumina/ExpansionHunter/releases/download/v5.0.0/ExpansionHunter-v5.0.0-macOS.tar.gz
tar xzf data/tools/expansionhunter/eh.tar.gz -C data/tools/expansionhunter
# WhatsHap（MIT；PyPI 上没有 macOS 的预编译包，会在本机编译，需要 C++ 编译器）
uv venv --python 3.13 data/tools/whatshap/venv
uv pip install --python data/tools/whatshap/venv/bin/python whatshap==2.8
```

HLA 分型第一次运行时会下载 IPD-IMGT/HLA 的等位基因库，并按校验和从 EBI 取回 CRAM 参考序列里的 HLA 等附加序列
（只发送公开序列的校验和，不发送任何读段；`GENOMEMO_OFFLINE=1` 时跳过这些序列）。

想先看效果，可以用一份公开的、带 CRAM 的基因组：`uv run genomemo fetch dragen_hg00465`（1000 Genomes 的一位南方汉族男性，
Illumina 公开的 DRAGEN 重分析，约 15 GB），然后照上面的方式登记 `vcf` 和 `cram`。同一套数据里一位女性的基因组是
`dragen_hg00464`（约 20 GB，带 gVCF；登记时写 `sex = "female"`，并加上 `gvcf`）。

### 祖源：更广的参考人群（可选）

```
uv run genomemo fetch hgdp_1kgp        # 样本表和质控文件，6 MB
uv run genomemo ancestry build-groups  # 只做一次：按位点远程读取约 270 MB 的基因型，再建参考；约 15 分钟，峰值内存约 2.5 GB
uv run genomemo ancestry groups <id>   # 每个样本约 40 秒；参考建好以后 `genomemo pipeline` 会自动跑
```

祖源页原有的三层结果只用 1000 Genomes 的人，东亚只有 5 个参考人群。这一步换用 gnomAD 把人类基因组多样性计划（HGDP）和
1000 Genomes 合在一起、用同一套流程检出的公开数据：78 个参考人群，其中东亚 24 个，包括 HGDP 采样的 14 个中国少数民族。
它回答一个问题：在这些参考人群里，这份基因组在遗传上最接近哪一组。它要先建好祖源参考（`setup --ancestry`），
原有的三层结果和多基因评分的参考人群都不受它影响。

- **只说「一组」，不说单个人群。** 遗传上分不开的人群合成一组（78 个人群归为 49 组，东亚的 24 个归为 14 组）。
  把参考个体逐个拿出来检验，单个人群只认对 74%（东亚 61%），按组是 96%。
- **更严格的一次检验**：参考只留 HGDP 的人，让 1000 Genomes 里与之同名的 6 个人群（628 人）来比。596 人说得出名字，
  其中 590 人落在对应的那一组；另外 32 人是「无法判断」。
- **参考里没有的人群认不出来，结果本身也看不出来。** HGDP 没有采样的越南京族 101 人里，47 人是「无法判断」，
  其余 54 人被归到了邻近的 3 组。这套数据里没有朝鲜族、藏族、壮族、回族、满族等人群。
- **它不是民族、国籍或籍贯的判定**，说的只是和哪些参考个体最相似，也没有任何人自报的族群可以对照。报告里最多标「比较确定」；
  大洲层面是混合来源的基因组只算「仅是线索」。

### 母系和父系（单倍群）

```
uv run genomemo ancestry haplogroups <id>   # 母系约 1 秒，父系约 15 秒；`genomemo pipeline` 会自动跑
```

线粒体 DNA 只由母亲传给孩子，Y 染色体只由父亲传给儿子。按它们带的变异，可以把一个人放到人类谱系树的某一支上，
这一支的名字叫单倍群。结果在祖源页的「母系和父系」一节，报告里也有两行。

- **它只代表一条祖先线**（母亲的母亲的母亲……，或父亲的父亲的父亲……），是成千上万位祖先里的一条。
  它说明不了民族、各种血统的比例或祖籍，也与健康无关。
- **需要的数据**：母系要 VCF 里有线粒体（chrM）的变异和可评估区域；父系只有男性样本有，默认从 CRAM 读，没有 CRAM 时从 VCF 读。
  只覆盖 1 到 22 号染色体的数据（如 GIAB 的基准文件）两条线都是「无法判断」。
- **把握程度**：分类是软件按谱系树推断的，没有实验室结果可对照，报告里最多标「比较确定」。
  父系只报告到至少两个位点支持的那一层，更细的一层作为线索附在旁边。检验数字见[路线图](ROADMAP.md)。
- **名字跟着谱系树的版本走**：同一支在不同的树里名字可能不同，页面上会写明用的是哪棵树、哪个版本。

两个工具由你自己安装（没装的那条线显示「未运行」，另一条照常）：

```
# Haplogrep 3（MIT；用 PharmCAT 的那个 Java 运行）。第二行会从 GitHub 下载公开的谱系树，只需一次
mkdir -p data/tools/haplogrep3/3.3.2 && curl -L https://github.com/genepi/haplogrep3/releases/download/v3.3.2/haplogrep3-3.3.2-linux.tar.gz | tar xz -C data/tools/haplogrep3/3.3.2
(cd data/tools/haplogrep3/3.3.2 && java -jar haplogrep3.jar trees)
# Yleaf（GPL-3.0；自带 YFull 的谱系树）
git clone --depth 1 --branch v4.1.7 https://github.com/genid/Yleaf data/tools/yleaf/v4.1.7
uv venv --python 3.13 data/tools/yleaf/venv
uv pip install --python data/tools/yleaf/venv/bin/python numpy pandas networkx
```

运行时两个工具都不联网：读段和基因型不离开本机。

### 线粒体 DNA

```
uv run genomemo mito run <id>   # 不到 1 秒；`genomemo pipeline` 会自动跑，并排在用药分析之前
```

线粒体 DNA 只从母亲遗传，每个细胞里有成百上千份拷贝。所以这里的每个结果都是「带有某个变异的读段占多大比例」，
不是别处的「一份或两份」，显性、隐性、携带者这些说法在这里也不适用。这一步做三件事：

- **MT-RNR1**：带有 m.1555A>G 等变异的人，用氨基糖苷类抗生素（庆大霉素、阿米卡星等）后发生耳聋的风险明显增加。
  结果交给 PharmCAT 匹配 CPIC 的建议，显示在用药页。「没有发现这些变异」不等于没有风险，CPIC 的指南自己也这样写。
- **致病变异**：ClinVar 认定致病的线粒体变异，连同它的占比，显示在临床发现页的「线粒体 DNA」一节和报告里。
  只在一部分拷贝里出现的变异不是诊断：血液里的比例既不能确诊，也不能排除，发病与否取决于受累组织里的比例。
- **两种版本并存的位置**（异质性）：有原始读段时会回到读段，把它和测序假象分开。没有致病记录的混合位置只是信息，不算健康发现。

要知道的限制：

- **需要的数据**：VCF 里有线粒体（chrM）的变异和可评估区域。只覆盖 1 到 22 号染色体的数据（如 GIAB 的基准文件）是「无法判断」。
- **占比低于 10% 的变异不评估**：那个范围里测序假象太多，这份数据分不清真假。线粒体 DNA 的大片段缺失和拷贝数也看不到。
- **把握程度**：最多标「比较确定」（几乎全部拷贝都带有、ClinVar 证据充分的致病变异除外）。检验用的公开样本里没有 m.1555A>G
  或 m.1494C>T 的携带者，所以「查出这两个变异」这件事没有被实际检验过；公开样本的 DNA 来自细胞系而不是血液；
  也没有实验室测得的比例可以对照。检验数字见[路线图](ROADMAP.md)。
- **可选的数据**：`uv run genomemo fetch gnomad_mt`（gnomAD v3.1 的线粒体频率，5 MB，`genomemo setup` 会一并下载）。
  没有它时，「在人群里太常见，不像致病」这条规则不生效。

## 让 AI 回答问题

**网页的「提问」页。** 需要一个 Claude Console 账户（和 claude.ai 的订阅分开，按用量计费）。任选一种方式提供凭证：

```
ant auth login                # 浏览器登录，不用手动创建密钥
export ANTHROPIC_API_KEY=...  # 或者用密钥，设置后重启 genomemo serve
```

凭证只留在本机，不进浏览器，也不写进这个项目。默认模型是 Claude Opus 5.5、思考深度「标准」，开始一个对话前可以在页面上改；
也可以用 `GENOMEMO_CHAT_MODEL`、`GENOMEMO_CHAT_EFFORT` 改默认值。实测一个问题大约 0.03 到 0.2 美元（用到祖源、多基因评分这类返回内容多的工具时更贵），每条回答下面会显示实际花费。
对话保存在 `data/chats/`。

**Claude 桌面版或其他支持 MCP 的应用。** 不需要 API 账户，用的是那个应用自己的额度。
把 `<项目路径>` 换成这个仓库的绝对路径，`<样本名>` 换成默认要查的样本，`<uv 路径>` 换成 `command -v uv` 的输出：

```
# Claude Code
claude mcp add --env GENOMEMO_DEFAULT_SAMPLE=<样本名> --transport stdio --scope local genomemo -- \
  uv --directory <项目路径> run genomemo mcp
```

```json
// Claude 桌面版的 claude_desktop_config.json
{"mcpServers": {"genomemo": {
  "command": "<uv 路径>",
  "args": ["--directory", "<项目路径>", "run", "genomemo", "mcp"],
  "env": {"GENOMEMO_DEFAULT_SAMPLE": "<样本名>"}}}}
```

如果应用找不到 bcftools 等工具，在 `env` 里加上 `PATH`。

**在 Claude Code 里直接问。** 在这个仓库目录下打开 Claude Code 就行，`CLAUDE.md` 里写了它该遵守的规则。
这是三种方式里唯一能写代码、加数据源、查文献的，适合深入的问题。

三种方式共用同一套查询工具（`src/genomemo/tools.py`）和同一套规则。回答过的问题可以存成笔记，在网页的「已回答的问题」里回看。

## 它由什么组成

```mermaid
flowchart TB
  subgraph IN["输入（只读）"]
    RAW["你的基因组 VCF / CRAM<br/>data/raw/"]
    KB["公开知识库 data/sources/<br/>ClinVar · gnomAD · WBBC · Ensembl · 1000 Genomes<br/>PharmCAT · AlphaMissense · GenCC · ClinGen"]
  end

  subgraph LAKE["数据湖 data/lake/（Parquet 文件，用 DuckDB 查询）"]
    CALLS["calls 你携带的变异<br/>callable 哪些区域测得到"]
    ANN["注释表<br/>clinvar · freq · genes · csq · gene_moi …"]
    RES["分析结果<br/>findings · candidates · pgx_* · traits · ancestry"]
  end

  MODS["分析模块<br/>screen 临床筛查 · candidates 罕见变异线索<br/>pgx 用药 · traits 性状 · ancestry 祖源"]

  RAW -- "genomemo ingest sample<br/>bcftools 标准化" --> CALLS
  KB -- "genomemo setup（genomemo fetch · genomemo ingest）" --> ANN
  CALLS --> MODS
  ANN --> MODS
  MODS --> RES

  subgraph QUERY["查询层：所有出口共用，规则只写一遍（没查到 ≠ 没有）"]
    CORE["genotype.py 读基因型<br/>queries.py 基因与变异 · report.py 大白话报告"]
    TOOLS["tools.py<br/>带类型的查询工具 + 只读 SQL 沙箱"]
  end

  LAKE --> CORE
  CORE --> TOOLS

  subgraph LOCAL["完全离线的出口"]
    CLI["命令行 genomemo"]
    WEB["本地网页 127.0.0.1:8765<br/>报告 · 临床发现 · 线索 · 用药 · 性状 · 祖源 · 查询"]
  end

  subgraph AI["让 AI 解读的出口（查询结果会发给模型提供方）"]
    CC["Claude Code<br/>通过命令行查询，能写代码、加数据源"]
    CHAT["网页的提问页 chat.py<br/>后端跑工具调用循环"]
    MCP["MCP 服务 genomemo mcp"]
  end

  CORE --> CLI
  CORE --> WEB
  CLI --> CC
  TOOLS --> CHAT
  TOOLS --> MCP
  CHAT <-- "问题 + 工具结果 / 回答 + 工具调用请求" --> API["Claude API"]
  MCP <-- "MCP 协议" --> APP["Claude 桌面版等应用"]

  NOTE["笔记 data/notebook/<br/>每个回答过的问题一篇"]
  CC --> NOTE
  CHAT -- "存为笔记" --> NOTE
  NOTE --> WEB
```

- **数据湖**：Parquet 文件，每个目录是一张表，用 DuckDB 查询。`calls` 是你携带的变异，`callable` 是哪些区域测得到，
  其余是知识库和分析结果。每张表的来源和版本记录在 `sources` 里。
- **核心原则写在一个地方**：所有基因型读取都走同一个函数（`genotype.py`），命令行、网页、AI 工具都绕不过它。
- **变异的身份**是 (染色体, 位置, 参考碱基, 变异碱基)，全部按 `bcftools norm` 标准化，正链，GRCh38。

## 常用命令

```
uv run genomemo samples                    # 已登记的样本
uv run genomemo tables                     # 数据湖里有哪些表
uv run genomemo fetch                      # 公开数据源清单；uv run genomemo fetch <name> 下载一个
uv run genomemo pipeline <id>              # 一个样本的全部步骤
uv run genomemo rs rs671                   # 按 rsID 查基因型
uv run genomemo site chr12:111803962 G A   # 按坐标查基因型
uv run genomemo gene BRCA1 -s <id>         # 一个基因的整体情况
uv run genomemo sql "SELECT ..."           # 直接用 SQL 查
uv run genomemo serve                      # 本地网页
uv run genomemo mcp                        # MCP 服务
uv run pytest                              # 测试（只用合成数据）
```

单独的步骤：`genomemo reads callable|cyp2d6|hla|smn|hba|gba1|genedel|repeats|exons|phase`、`genomemo ingest sample|gvcf|csq|csq-all|freq|alphamissense|clinvar|genes|genelists|constraint|regions|sv|sv-reference`、`genomemo screen`、
`genomemo candidates run|sv`、`genomemo carrier run|validate`、`genomemo mito run`、`genomemo pgx run`、`genomemo traits run|validate`、`genomemo mild validate`、`genomemo ancestry build|run|build-groups|groups|haplogroups`、`genomemo prs fetch|validate|build|run`。

可以用环境变量调整：`GENOMEMO_DATA`（数据目录，比如放到外接硬盘）、`GENOMEMO_DUCKDB_MEMORY`（如 `8GB`）、`GENOMEMO_DUCKDB_THREADS`、
`GENOMEMO_JAVA`、`GENOMEMO_JAVA_XMX`，以及外部工具的位置 `GENOMEMO_CYRIUS`、`GENOMEMO_PYPGX`、`GENOMEMO_T1K`、`GENOMEMO_SMNCOPYNUMBERCALLER`、`GENOMEMO_GAUCHIAN`、`GENOMEMO_EXPANSIONHUNTER`、`GENOMEMO_WHATSHAP`、`GENOMEMO_HAPLOGREP`、`GENOMEMO_YLEAF`，以及可选数据的位置 `GENOMEMO_GNOMAD_MT`。读段定相同时算几条染色体由 `GENOMEMO_PHASE_JOBS` 决定（每条最多约 2 GB 内存）。内存和线程数默认按机器自动取值（DuckDB 用 40% 的内存）。

## 在 Linux 上

这个项目目前只在 macOS（Apple Silicon）上开发和测试过。代码里没有只能在 macOS 上运行的部分，但下面几点要注意：

- 发行版自带的 bcftools 往往太旧（需要 1.25）。用 conda（`bioconda::bcftools=1.25`，samtools、htslib 同理）、
  Linux 上的 Homebrew，或从 htslib.org 的源码编译。bgzip 和 tabix 属于 htslib。
- Node.js 需要 22.22 或更新，旧的发行版要用 NodeSource 或 nvm。
- Java：`apt install openjdk-21-jre-headless` 之类即可，或用 `GENOMEMO_JAVA` 指定。
- PLINK 2：从 cog-genomics.org 下载，或 conda 的 `bioconda::plink2`。
- 在容器里，内存和 CPU 的自动取值看到的是宿主机，请显式设置 `GENOMEMO_DUCKDB_MEMORY` 和 `GENOMEMO_DUCKDB_THREADS`。
- 截图和提问页的浏览器测试需要 Chrome 或 Chromium（`CHROME_PATH`）以及中文字体。

如果你在 Linux 上跑通了或遇到问题，欢迎反馈。

## 数据来源与许可

这个仓库不包含任何数据，每个数据源由你自己从原始发布方下载，各有各的条款，见 [DATA_SOURCES.md](DATA_SOURCES.md)。
其中要特别注意：WBBC 的数据没有授予再分发许可，由它算出的数字不要公开；用药页面上 DPWG 和 FDA 的指南文字来自
PharmGKB/ClinPGx（CC BY-SA 4.0），公开含有这些文字的截图时要署名并以相同方式共享。

This tool includes data from the gnomAD v4.1 release.

## 目录

```
src/genomemo/   代码
panels/            人工整理的面板：性状位点、通俗说明用语（不含任何基因型）
web/               前端（Vite + React）
tests/             测试（只用合成数据）
data/              原始数据、参考数据、数据湖、笔记、聊天记录（不进 git）
CLAUDE.md          项目约定：数据规范、每张表的含义、回答问题时的措辞规则
ROADMAP.md         路线图
CONTRIBUTING.md    参与贡献前必读的规则
LICENSE, NOTICE    Apache-2.0 许可；用药说明一节另按 CC BY-SA 4.0
DATA_SOURCES.md    数据来源与使用条款
```
