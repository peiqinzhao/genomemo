# 参与贡献

欢迎提问题、报错和提交改动。这个项目处理的是人的基因组数据，所以有几条规则比一般项目严格，请先读完。
完整的约定在 `CLAUDE.md`（数据规范、每张表的含义、措辞规则），下面是提交前必须满足的部分。

## 绝不提交的东西

- **任何人的基因型。** 代码、测试、文档、提交说明、issue 和截图里都不能有，包括公开样本（HG005、HG00465 等）的具体基因型、
  星号分型和 HLA 类型。写验证结果时只写汇总数字（多少个一致），不写哪个样本是什么类型。
  测试只用合成数据（`tests/synthetic_lake.py`）。唯一的例外是 README 用的演示图（`docs/screenshots/`）：
  只能用 `cd web && npm run demo-shots` 从公开的 GIAB 测试样本生成，脚本会拒绝其他样本，也会拒绝画面里出现
  WBBC 或指南原文的图；提交前要逐张看过。英文那一套用 `npm run demo-shots -- --lang en` 生成，放在 `docs/screenshots/en/`。
- **`data/` 目录和 `web/screenshots/` 目录。** 它们已经被忽略；截图里是渲染出来的基因型。
- **个人信息。** 姓名、邮箱、主目录路径、账户信息。`tests/test_no_personal_info.py` 会扫描所有会被发布的文件。
- **由 WBBC 数据算出的数字**（各地区的频率、祖源页上的参考标记位置等）。WBBC 没有授予再分发许可，见 `DATA_SOURCES.md`。
- **从其他项目复制的文字或表格**，尤其是 GPL 项目（如 OwnGenome）和其他基因组应用的解读文字。想法可以借鉴，文字要自己写。
- **凭证。** 这个项目不保存任何密钥。

## 写解读内容时

- 性状面板（`panels/traits.yaml`）的每一条都从原始文献整理，带 PMID 和证据等级；改动后 `uv run genomemo traits validate` 必须通过。
- 药名只收录能在药监部门文件里确认的中文通用名，并在旁边注明出处；确认不了就保留英文名，不要凭记忆写。
- 用药说明按指南原文（CPIC、DPWG、FDA 说明书）写；几家说法不一致时分别写明是谁的意见，不要把最轻的那个说成共识。
- 「没查到」不等于「没有」：读基因型一律通过 `genomemo.genotype`，无法判断的结果不能写成阴性。
- 面向读者的文字先说对他意味着什么，再说有多确定；术语第一次出现时要解释。
- 读者看得到的文字都有中文和英文两份，中文是原稿：后端写 `T("中文", "English")`，前端写 `t("中文", "English")`，
  面板的英文放在 `panels/en/` 下的同名文件里（只放文字，位置、等位基因和等级一律以中文文件为准）。
  改一种语言时，另一种在同一次提交里一起改；两边的数字和谨慎程度必须一致。译文要对着中文逐条读过，不要直接贴翻译工具的结果。

## 改代码时

```
uv run pytest            # 全部通过
uv run ruff check src tests
cd web && npm run build  # 类型检查
npm run i18n-check       # 页面文字：中英文都在、数字一致（后端和面板用 uv run python -m genomemo.i18n <文件>）
npm run shots            # 改了页面时：所有页面的无头浏览器检查（需要本机有数据和正在运行的 genomemo serve）
```

- 改分级或判读规则时，规则写在对应模块的文档字符串里（`screen.py`、`candidates.py`、`report.py`、`mito.py`、`reads/*.py`），并配一条测试。
- 接入读段分析的外部工具时：工具由使用者自己安装（`data/tools/` 或 PATH），仓库里不附带、不修改它的代码；
  许可写进 `DATA_SOURCES.md`；工具得不出可靠结果时，对应的基因保持「没能判定」并写明原因，绝不写成阴性或正常；
  在公开样本上对照参考答案做验证，把方法和汇总数字写进模块的文档字符串。
- 新的状态、分级或理由字符串，要在 `web/src/lib/labels.ts` 里加中文和英文。
- 改 SQL 沙箱时，在 `tests/test_sql_sandbox.py` 里加一条对应的攻击测试。
- 写数据表时不要先清空目录再往里写，也不要把临时文件放在表的目录里：每个页面请求都会打开所有的表，写到一半的表会让所有页面报错。
  用 `genomemo.staging`（`stage` 写完后 `publish`，或 `with staging.replacing(...)`）；`tests/test_staging.py` 会检查。
- 新的数据源加进 `fetch.py` 的目录，并在 `DATA_SOURCES.md` 里写明它的条款。

## 许可

这个项目以 Apache-2.0 许可发布（见 `LICENSE`）。你提交的改动按同一许可提供；
`panels/plain_language.yaml` 的 `pgx_genes` 一节按 CC BY-SA 4.0（原因见 `NOTICE` 和 `DATA_SOURCES.md`）。

## 报告安全问题

这个工具在本机运行一个能读基因组的服务。如果你发现能让别的网站或程序读到数据、或让 SQL 工具越权的问题，
请不要公开提 issue，先私下联系维护者（联系方式见仓库主页）。
