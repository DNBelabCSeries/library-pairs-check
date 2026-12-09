# library-pair-check

用于 **DNBelab C4 样本和 C6 混合建库批次**的 cDNA / oligo FASTQ 配对检查。

输入沿用 `dnbc4tools_py` 的 `--fastqs` 目录约定：每个样本一个目录，里面有 `cDNA/` 与 `oligo/` 两个 FASTQ 子目录。工具自动发现所有样本，把每个样本的 cDNA 与**同一样本及其它所有样本**的 oligo 交叉比较，检查目录约定的配对是否得到 barcode 证据支持，并给出疑似跨样本错配 / 样本交换的线索。**不能据此证明同一供者、同一生物学样本或同一批细胞，也没有经过真实数据校准的自动匹配阈值。**

与 `dnbc4tools_py` 的关系：目录别名、FASTQ 扩展名和 R1/R2 文件名识别按它的 `infrastructure/filesystem/fastq_detector.py`、`fastq_naming.py` 约定实现；它一次只处理一个 `--fastqs` 根、样本名来自 `--name`，且 cDNA↔oligo 的配对只是目录约定，没有 barcode 层面的校验。本工具把多个样本根并列扫描、用目录名作样本名，并补上缺失的文库配对判定。

## 构建

```bash
cargo build --release --locked
./target/release/library-pair-check --help
```

每个文库只扫描包含微珠 barcode 的一个物理读段。C4 读取 R1，C6 默认读取 R2。配对检查基于 barcode 的 reads 计数。支持标准四行 FASTQ、CRLF、普通文本和 gzip（根据文件头识别，支持 concatenated gzip）。不支持换行包装的 FASTQ。

## 输入目录

```
/data/project/                       # --input 指向这里
├── SampleA/
│   ├── cDNA/                        # 也接受 cdna / CDNA
│   │   ├── SampleA_L001_R1_001.fastq.gz
│   │   ├── SampleA_L001_R2_001.fastq.gz
│   │   └── SampleA_L002_R1_001.fastq.gz
│   └── oligo/                       # 也接受 Oligo / OLIGO
│       ├── SampleA_L001_R1_001.fastq.gz
│       └── SampleA_L001_R2_001.fastq.gz
├── SampleB/
│   ├── cDNA/...
│   └── oligo/...
└── ...
```

- `--input DIR` 可重复：每个值可以是「含多个样本目录的根」，也可以直接是「单个样本目录」；样本名取目录名，必须唯一。
- 每个样本目录必须同时存在 `cDNA/` 与 `oligo/`；子目录只扫描一层，文件按名称排序。
- FASTQ 扩展名：`.fastq.gz`、`.fq.gz`、`.fastq`、`.fq`。R1 / R2 由**目录项文件名**的 token 判定（`_R1_`、`_R1`、`_1`、`R1`、`_read1` 及对应 R2），同时命中时取位置靠后的 token；单个无法判定的 FASTQ 视为 R1，多个无法判定则报错。
- 允许符号链接（集群数据常见）：按链接名判断 R1/R2，报告与去重使用解析后的规范路径，链接目标文件名可以不同；悬空链接跳过。若两个文库的链接指向同一真实文件，会因规范路径重复而报错。
- 同一文库目录下选定 mate 的所有文件（多个 lane）合并为一个文库 profile。另一 mate 只记录路径。程序不校验 R1/R2 是否成对。
- 同一个规范路径不能在多个样本 / 文库中重复出现；硬链接造成的内容重复不检测。输出文件不能覆盖任何输入 FASTQ。

## 运行

```bash
./target/release/library-pair-check \
  --input /data/project \
  --output pairing-output
```

默认**统计所选 FASTQ 文件的全部 reads**。若只想快速预览，用 `--reads N` 将每个文件的扫描量限制在最多 N 条：

```bash
./target/release/library-pair-check \
  --input /data/project --reads 1000000 \
  --output preview-output
```

`--reads N` 可以加快大文件的预览。到达上限时，程序检查 EOF，文件恰好 N 条且 EOF 已验证时也按完整扫描处理。未读到 EOF 的文件只统计前缀，结果受记录顺序影响，未读尾部不做完整的 gzip 校验或 FASTQ 解析。在这类预览中，数量充足且存在明确领先候选时，排名状态为 `cosine_preferred_sampled_unconfirmed`，`preferred_oligo` 留空，领先者仍可在 `results[].metric_leaders.count_cosine` 查看。`--reads 0` 与不传该参数等价。默认每个 barcode 至少需要 3 条 reads，每库至少需要 100 个达标 barcode。N 只有几百条时容易出现 `insufficient_data`，一般建议 N ≥ 1000。

只有一对输入时，数量充足且有交集也会返回 `single_candidate_unresolved`；程序不会仅因唯一候选而确认配套。

所有 cDNA × 所有 oligo 都会比较，不做强制一对一分配。每个文件独立检测 barcode 结构、独立执行 reads 上限；同一文件内部应保持结构一致。低质量、稀疏文库或 barcode 支持量不足会导致假阴性证据；多组学丰度不同也可能让指标冲突，不能将不一致等同于错配。

## 参数

| 参数 | 默认 | 说明 |
|---|---|---|
| `--input DIR` | 必填，可重复 | 样本根目录或单个样本目录 |
| `--output DIR` | 必填 | 输出目录（不存在时自动创建）；生成 `report.json`、`pairs.tsv` 和 `report.html`，**成功后替换已有同名文件** |
| `--chemistry c4\|c6` | `c4` | 选择 C4 样本或 C6 混合批次 |
| `--read-order r2r1\|r1r2` | C6 默认 `r2r1` | 物理读段到逻辑读段的顺序，仅用于 C6 |
| `--reads N` | `0` = 全部 | 每个所选 FASTQ 最多统计前 N 条。未完整扫描时，结果对记录顺序敏感 |
| `--threads N` | `min(CPU 核数, 文件数, 8)` | 并行扫描的 FASTQ 文件数上限；`1` 为串行 |
| `--min-support N` | `3` | 完整 barcode 至少多少条 reads 才参与比较 |
| `--cdna-layout` / `--oligo-layout` | `auto` | `auto` / `standard` / `dark`，见「Barcode 提取」 |

以下阈值**内置固定、不可配置**：barcode 每个碱基最低 Phred+33 = 20（Q20）、Top barcode 集合 10000 个、参与排名的最低达标 barcode 数 100。

## 并行与资源

- 并行粒度是**文件**：所有样本的 cDNA / oligo 文件一起进入同一个有界线程池，不再按样本排队。每个文件独立完成结构检测、扫描和局部计数，局部计数通过零容量有界通道交给主线程合并（每个工作线程最多保留一份局部表，首份表直接接管；整数加法，与到达顺序无关），文件统计按原顺序写回报告，最后统一做 `--min-support` 过滤、范数与 Top-N。因此 `--threads 1` 与多线程的报告（除 `timings` 外）完全一致，集成测试覆盖全量与 `--reads N` 两种模式。
- **单个 FASTQ 内部仍串行**：gzip/DEFLATE 是有状态顺序流，不能按字节切给多线程。想更快可用 `--reads N`，或把超大文件按记录块拆成多个文件以利用文件级并行。
- 内存来自每个在跑文件的局部计数表和所有文库的合并表：随并发数、样本数、观察到的不同 barcode 数增长。理论 barcode 组合数为 C4 的 \(1536^2\) 和 C6 的 \(384^3\)，超大文件全量计数时计数表可能明显大于抽样时代；内存吃紧就降低 `--threads`，或用 `--reads N` 限制输入量。报告中给出的 `timings` 可帮助定位耗时来源。
- 实测（Apple M3 / 8 核、8 个 gzip lane 文件共 400 万条 R1、全量、热缓存）：`--threads 1` 0.81 s / 12 MiB，`--threads 4` 0.29 s / 24 MiB，`--threads 8` 0.23 s / 34 MiB（v0.3 抽样实现的数字，量级仍可参考）。收益取决于文件数；单个大文件仍受单流 gzip 限制。

## 阶段计时

JSON 顶层写入 `timings`，终端 `stdout` 底部汇总总耗时与吞吐量（正常运行时 `stderr` 保持静默，仅在出错时输出）：

| 字段 | 含义 |
|---|---|
| `discover_seconds` | 样本目录与 FASTQ 发现 |
| `scan_wall_seconds` | 全部扫描、局部合并与 profile 组装的墙钟时间（包含 `merge_seconds`，不可相加） |
| `merge_seconds` | 局部计数合并、支持量过滤、范数与 Top-N；是 `scan_wall_seconds` 的重叠子集 |
| `compare_seconds` | 所有 cDNA × oligo 的全交叉指标计算（多样本时并行） |
| `rank_seconds` | 每个 cDNA 的多指标排名与 `results` 组装 |
| `total_seconds` | 从启动到构造报告前，不含 JSON 序列化与落盘 |
| `threads` / `scanned_records` / `records_per_second` | 线程数、总扫描 FASTQ 记录数、整体吞吐 |

`timings.files[]` 是每个文件的细分：`detect_seconds`（结构检测）、`read_seconds`（打开、解压、解析、barcode 提取与计数）、`scan_seconds`（该文件总耗时）、`scanned_records`。并行时各文件 `scan_seconds` 会重叠，其和大于 `scan_wall_seconds`。

判断瓶颈：

- `scan_wall_seconds` 占绝对大头：用 `pigz -dc <R1> | wc -l` 或 `cat <R1> > /dev/null` 测裸读。裸读就慢说明瓶颈在共享存储 I/O 或单流 gzip 解压，加线程无用；裸读明显更快则是解析开销。
- `compare_seconds` 大：样本数或每库 barcode 种类多，瓶颈在全交叉比较（目前串行）。
- `records_per_second` 与本机单线程基线（合成数据约 5–6 M records/s）对比，可判断是 CPU 还是 I/O 限制；文件很小时固定开销会拉低该值，不必解读。

`timings` 只是诊断数据，不参与结果一致性：除该字段外，`--threads 1` 与多线程的报告完全一致。

## C6 混合文库

每个输入目录代表一个**混合建库批次**，其下各有 `cDNA/` 和 `oligo/`。可输入多个批次进行交叉比较。

```bash
./target/release/library-pair-check --chemistry c6 \
  --input /data/c6_pools --output c6_output
```

默认 `--read-order r2r1`，选择文件名标记为物理 R2 的 reads 作为逻辑 R1。旧批次的逻辑 R1 对应物理 R1 时，使用 `--read-order r1r2`。同一次运行的所有批次使用同一读段顺序。每个文库独立探测暗反应布局，也可通过 `--cdna-layout` 和 `--oligo-layout` 指定。

| C6 逻辑 R1 布局 | CB1 | CB2 | CB3 |
|---|---:|---:|---:|
| `standard`（无暗反应） | 1–10 | 14–23 | 27–36 |
| `dark`（暗反应） | 1–10 | 11–20 | 21–30 |

坐标从 1 起算。三段分别使用从 `dnbc4tools_py/config/multi/` 导入的 384 项白名单，对应 `assets/c6_barcode_segment_1.txt` 至 `assets/c6_barcode_segment_3.txt`。对完整 30 bp 微珠 barcode 按 reads 计数，使用原始 cosine 排序。池内 Sample Barcode 拆分由 C6 流程处理。

C6 的 JSON 增加 `chemistry`、`read_order` 和文库的 `r1_files`。文库 `files[]` 列出实际扫描的文件，`r1_files` 和 `r2_files` 分别记录发现的物理 mate，`whitelist_segments` 表示每段的白名单大小。C6 的随机交集背景为 JSON 的 `null`、TSV 的 `NA`。只有一批时输出配对指标和 `single_candidate_unresolved` 状态（双方数量达标且有交集时）。

## 配对判定

目录结构给出「预期配对」：`<sample>/cDNA` ↔ `<sample>/oligo`。barcode 证据给出「实际领先候选」。二者对照形成每个样本一行：

| `results[].assessment` | 含义 |
|---|---|
| `expected_pair_supported` | 原始 `count_cosine` 有唯一领先的同名 oligo，且相关候选均完整扫描；仍未校准 |
| `suspected_cross_sample_pairing` | 领先候选属于别的样本，目录约定疑似错位 |
| `unresolved` | 证据不足 / 并列 / 未完整扫描，没有唯一领先候选 |
| `expected_candidate_missing` | 该样本没有对应的 oligo 文库 |

`results[]` 还记录预期配对与优先配对的共有 barcode 数及 `count_cosine`、跨样本候选中共有 barcode 最多者（无共有 barcode 时为空；只是计数观察，不是排名结论）、以及各自对应的 `expected_pair_baseline` / `preferred_pair_baseline`（仅在 `preferred_oligo` 非空时填充；另有描述性的 `count_cosine_leader` 与 `count_cosine_leader_baseline`）。`pairs[]` 中 `expected_pair=true` 表示同一目录内的组合。除 `cosine_preferred_unvalidated` 状态外，`preferred_oligo` 一律为空。终端汇总表中疑似错配标记为 `SUSPECTED_MISMATCH`。

## Barcode 提取与过滤

| 结构 | CB1（1-based） | CB2（1-based） |
|---|---|---|
| `standard`：无暗反应 | R1 7–16 | R1 23–32 |
| `dark`：暗反应 | R1 1–10 | R1 11–20 |

两边分别提取完整 `CB1 + CB2`，不先使用候选 oligo 校正 cDNA。固定要求 barcode 的每个碱基 Phred+33 ≥20、两段各自精确命中内置白名单；含 N、低质量、过短和白名单外的记录分别统计。不进行错配纠正，避免人为增加交集。

白名单来自本地 `dnbc4tools_py/config/cellbarcode/cell_barcode_1536.txt.gz`，以文本形式随项目保存在 `assets/barcode_whitelist.txt`（1536 段 10 bp barcode）。C4 的 scRNAv1HT 无暗反应结构以及自定义文库结构暂未支持。

默认 `auto` 对每个文件前最多 1 万条记录同时测试两种坐标。最高命中率需 ≥10%，命中数需 ≥`min(20, 探测记录数)`，且至少是另一种结构的 3 倍。证据不足时明确报错，不静默选择结构。这些是结构检测规则，不是样本配对阈值。确认结构后可手工指定：

```bash
--cdna-layout standard --oligo-layout dark
```

## 指标与解释

默认每个文库内完整 barcode 至少有 3 条有效 reads 才参与比较（`--min-support`）；同一样本的多个 lane 支持量会相加。每个输入文件的布局、扫描记录数、是否读到 EOF、有效记录数与各类拒绝计数都写入 JSON。`record_limit_reached=true` 表示扫描在 `--reads N` 上限处结束且 EOF 未验证，此时 `input_fully_scanned=false`，涉及预览数据的候选结论视为未确认。恰好 N 条且验证了 EOF 时，`record_limit_reached=false`。

| JSON 指标 | 定义 |
|---|---|
| `shared_barcodes` | 两边支持量达标的完整 barcode 交集数量 |
| `barcode_jaccard` | 全量交集数量 / 并集数量（仅描述性保留，不参与诊断告警） |
| `top_barcode_jaccard` | 双方 Top-10,000 高丰度 barcode 集合的交集 / 并集（抗深测序饱和，用于诊断） |
| `cdna_barcode_coverage` | 交集数量 / cDNA 达标 barcode 数量 |
| `oligo_barcode_coverage` | 交集数量 / oligo 达标 barcode 数量 |
| `cdna_read_coverage` | 交集 barcode 的 cDNA reads / 全部达标 barcode 的 cDNA reads |
| `oligo_read_coverage` | 相反方向的 reads 覆盖率 |
| `count_cosine` | 两边完整 barcode read 计数向量的余弦相似度；整体倍数缩放不改变该值 |
| `log_count_cosine` | 对达标 barcode 计数作 `ln(1+count)` 后的余弦；缺失 barcode 为 0，降低极高计数支配，但不具备深度缩放不变性 |
| `abundance_overlaps[]` | Top 100 / 1000 / 10000 的交集除以较小集合大小；边界同分全部纳入，附实际集合大小 |

分母为零的指标为 JSON `null`、TSV `NA`。

### 丰度决定候选，集合指标单独诊断

只对两边各至少有 100 个达标 barcode 的组合排名；所有四个指标都保留各自的 `metric_leaders`。**候选选择由原始计数的 `count_cosine` 单独决定**，`log_count_cosine`、Jaccard 与 reads 覆盖率作为多尺度稳健性诊断。差值 ≤1e-12 视为并列。

- `cosine_preferred_unvalidated`：至少两个合格候选，`count_cosine` 有唯一领先者，其共有达标 barcode 至少 100，且所有合格候选完整扫描；填充 `preferred_oligo`，仍未校准。
- `cosine_preferred_sampled_unconfirmed`：同样有唯一领先者、共有数量达标，但存在未完整扫描的合格候选；不填充优先候选。
- `insufficient_shared_barcodes`：唯一领先者的共有 barcode 不足 100；数量保护，不是匹配阈值。
- `tied_candidates`、`single_candidate_unresolved`、`insufficient_data`、`no_shared_barcodes` 保留原有边界。

`diagnostics.log_cosine_agrees` / `diagnostics.overlap_agrees` / `diagnostics.coverage_agrees` 表示 `count_cosine` 领先者是否在对应诊断指标的领先集合中（其中 `overlap_agrees` 使用抗饱和的 `top_barcode_jaccard`，全量 `barcode_jaccard` 仅作描述性展示不参与判定）。诊断指标并列且包含它时为 true，表示兼容；没有唯一领先者时为 null。诊断冲突写入 `diagnostics.warnings`：`log_cosine_disagrees_with_count_cosine` / `top_jaccard_disagrees_with_count_cosine` / `read_coverage_disagrees_with_count_cosine`，同时在终端汇总表的 `Warnings` 列展示，诊断指标不否决原始丰度候选。

`informative_metrics` 继续描述四指标中哪些能区分候选；`ranking_basis` 为 `abundance_only`、`no_discriminating_abundance_metrics` 或 `descriptive_only`。`count_cosine_margin` 为第一名与第二名差值，`count_cosine_ratio` 为相对优势倍数（$S_1 / S_2$）；`log_count_cosine_margin` 和 `coverage_margin` 仅作诊断。

深测序时 cDNA 可能覆盖绝大部分 barcode 空间，游离环境 RNA 会大幅抬高对数余弦的非对角背景。Raw count cosine 凭借二次加权天然具有抗环境底噪的优势，因此作为主判指标更稳健；同时对数与集合诊断继续监控离群点。

只有一对输入时仍保持 `single_candidate_unresolved`、`preferred_candidate=null`。C4 提供基于 1536² 白名单空间的 `random_baseline` 超几何随机背景零模型，计算期望交集、富集倍数与 Z-score，为单样本质控提供解释性参考。额外报告 `minimum_shared_barcodes` / `maximum_shared_barcodes`、`maximum_fold_enrichment` 和 `overlap_is_deterministic`。例如一侧占用97%的空间时，最大富集倍数只有约1.03，不能要求达到2倍；不使用固定Z值或富集倍数作错配告警。完全覆盖导致方差为0时Z-score为null/NA，单对会提示 `random_baseline_no_discrimination`。这些边界不改变cosine排名或单对无法确认的状态。

## 输出与验证

`stdout` 会即时打印并刷新 `[Progress]` 行，依次提示发现输入、扫描、比较和写入报告。长时间扫描时约每 30 秒显示已完成文件数、累计 reads 和扫描耗时。C6 同时显示实际扫描的物理 mate。累计 reads 在扫描中分批更新，扫描完成时显示精确总数。

运行结束后，`stdout` 输出配对汇总表，C4 首列为 `Sample`，C6 为 `Pool`。其余列为 `Assessment`、`Expected`、`Preferred`、`ExpCos`、`PrefCos`、`Ratio` 和 `Warnings`。`Ratio` 比较合格候选中前两名的原始计数 cosine。若选出了首选、其 cosine 大于 0 且第二名为 0，则显示 `only`。样本或池超过 10 个且存在非 `OK` 结果时，还会输出 `Attention`，最多展开 20 条。末尾的 `Summary` 分别统计 `unresolved` 和 `expected candidate missing`，并显示 chemistry/read-order 及输出路径。正常运行时 `stderr` 保持静默，出错时输出错误信息。

`--output DIR` 会生成 `report.json`、`pairs.tsv`（全量配对矩阵）和 `report.html`（交互式热图及文库 QC）。JSON 现在使用 `schema_version: 11`。`results[].metric_leaders.top_barcode_jaccard` 是 Top-10,000 Jaccard 的领先候选，`diagnostics.overlap_agrees` 也按这一指标解释。全量 Jaccard 仍可在 `pairs[].barcode_jaccard` 查看。读取 schema 10 的脚本需更新字段映射。

在 Unix 上，三份报告按 `0666` 和进程的 `umask` 创建。例如，`umask 022` 生成 `0644`，`umask 027` 生成 `0640`，共享访问还要求读者能进入输出目录。

程序先写好三份临时文件，再把已有报告移入输出目录下的 `.library-pair-check-publish/` 备份目录。发布成功后删除备份，发布失败时回滚已经替换的文件。同一个输出目录同时只允许一次发布。三份文件依次切换，读取方应等程序成功退出。若扫描前发现 `.library-pair-check-publish` 已存在，运行会提前退出。确认没有其他进程正在发布后，检查目录内的备份，恢复所需报告，再移走该目录后重试。

在 `pairs.tsv` 筛选 `preferred_pair=true` 可查看程序最终选中的候选，与 JSON 的 `results[].preferred_oligo` 一致。`expected_pair=true` 表示目录名称预期的配对。`pairing_status` 是该行 cDNA 的判定状态，暂无首选时它的所有候选行均为 `preferred_pair=false`。程序选中的候选仍是未校准的配对证据。

```bash
cargo test --locked
cargo clippy --all-targets --locked -- -D warnings
cargo fmt --check
```

测试覆盖正确/错配候选、跨样本交换、`--reads` 截断、目录别名与多 lane、R2 忽略、低质量、零分母、重复输入、损坏 FASTQ/gzip、旧参数拒绝与输出覆盖。输入错误以非零退出；配对不确定是正常报告结果，不会以错误退出。

## 模拟数据演示

以下目录必须尚不存在：

```bash
cargo run --example make_demo -- /tmp/library-pair-demo
cargo run --release -- --input /tmp/library-pair-demo --output /tmp/library-pair-demo/out
```

演示生成 `SampleA`、`SampleB`、`SampleC` 三个样本目录，各 120 个完整 barcode、每个 3 条 reads；A/B 的 oligo 文件互相交换，C 正确配对。预期 A、B 为 `suspected_cross_sample_pairing`，C 为 `expected_pair_supported`。这只是实现验证，不代表真实样本的指标分布。

## 版本变化

- v1.0+（性能、内存与展示优化）：Gzip 解压后端由 `miniz_oxide` 切换为纯 Rust SIMD 加速的 `zlib-rs`；白名单映射为紧凑连续 `u32` 编码并支持大小写不敏感查表，C4 高复杂度文库自动切换为 9 MiB 稠密计数数组，稀疏文库采用 `FxHashMap<u32, u32>`；`auto` 探测改为单次读取，文件按大小降序并按文库分组调度且完成后立即过滤释放 singleton；`compare()` 使用静态 log 权重查表并行化执行；`results[]` 新增双向互换（`mutual_swap_with`）与多对一共享目标（`shared_preferred_oligo_with`）拓扑检测，终端新增 `ExpCos`/`PrefCos` 对比列、TTY 配色、异常病因提示；统一 `--output DIR` 直接输出 `report.json`、`pairs.tsv` 与 `report.html`（自包含交互式热图报告）。

- v0.10：重构终端与 JSON 输出。正常运行时 `stderr` 保持静默（仅在致命错误时输出）；`stdout` 改为对齐的每样本配对汇总表与总计摘要；全量 $N \times N$ TSV 矩阵改为通过可选 `--tsv PATH` 导出。JSON schema 升为 10：新增顶层 `summary`，合并 `rankings[]` + `pairings[]` 为 `results[]`（区分 `expected_pair_baseline` 与 `preferred_pair_baseline`），合并 `samples[]` + `cdna[]` + `oligo[]` 为 `libraries[]`，清理 `consensus_leaders` / `abundance_candidate` / `overlap_candidate` / `log_cosine_candidate` / `metric_orders` / `top_barcode_overlap` / `cdna_sample` / `oligo_sample` 等冗余字段，统一警告命名为 `*_disagrees_with_count_cosine`，并将 `settings` 与 `limitations` 移至报告末尾。

- v0.9：修复深测序单对的固定低富集阈值误报；背景新增理论上限与可行交集范围，完全饱和时明确标记无区分力，终端未定义Z-score显示NA。校验白名单规模与组合空间一致，并对全部编码验证位图与HashSet等价。保留v0.8的raw cosine主判定，其他指标作诊断。JSON schema升为9，TSV列与v0.8相同。性能实测与验证见 [`docs/optimization-v0.9.md`](docs/optimization-v0.9.md)。

- v0.8：白名单查找改用 128 KiB 静态位图（Bitset）替代 `HashSet<u32>`，直接索引位图以避免哈希计算；引入 1536²（2,359,296）白名单组合空间的超几何随机背景基准（`RandomBaseline`），计算期望交集、标准差、富集倍数与 Z-score，为单样本质控提供定量参考基准；TSV 输出新增 `expected_random_shared`、`fold_enrichment`、`z_score` 三列，终端打印配对基准摘要；曾加入的固定低富集告警已在v0.9移除。JSON schema 升为 8。详见 [`docs/baseline-v0.8.md`](docs/baseline-v0.8.md)。

- v0.7：候选选择仅由原始与log cosine共同决定，Jaccard和reads覆盖率改为诊断。新增丰度候选、集合候选、一致性字段和终端告警；状态改为 `abundance_agree_unvalidated` / `abundance_agree_sampled_unconfirmed` / `conflicting_abundance_metrics`。JSON schema升为7，所有配对数值计算保持不变。验证见 [`docs/decision-v0.7.md`](docs/decision-v0.7.md)。

- v0.6：保留原始 cosine，新增 log-count cosine、包含边界并列的 Top 100/1000/10000 重合、丰度集中度与候选区分依据；log cosine 加入共同领先规则。JSON schema 升为 6，TSV 新增 `log_count_cosine` 列。单对仍只报告证据；指标冲突或数据不足不确认。验证见 [`docs/abundance-v0.6.md`](docs/abundance-v0.6.md)。

- v0.5：有界结果通道与首表接管降低内存峰值；配对遍历较小计数表，排名与摘要只扫描对应 cDNA 的候选行；增加共有 barcode 至少 100 的数量保护和 `insufficient_shared_barcodes` 状态。JSON schema 升为 5，新增 `pairs[].sufficient_shared_barcode_count`。单对仍为 `single_candidate_unresolved`，没有新增匹配概率或已校准阈值。优化实测见 [`docs/optimization-v0.5.md`](docs/optimization-v0.5.md)。

- v0.4：CLI 大幅简化。删除蓄水池抽样与 `--sampling` / `--max-records-per-file` / `--seed`，改为单一 `--reads N`（默认 `0` = 全部 reads，否则每个文件只读前 N 条）；删除 `--min-base-quality`（固定 Q20）、`--top-barcodes`（固定 10000）、`--min-distinct-barcodes`（固定 100）、`--force`（默认覆盖输出）。JSON `schema_version` 升为 4，`settings` 只剩 `reads_per_file` 与 `min_support`，`files[]` 去掉 `sampled_records` / `sampling_seed` / `scanned_valid_records`，`timings.files[]` 去掉 `accumulate_seconds`。旧参数与 schema 3 报告不兼容。
- v0.3：CLI 从 `--cdna NAME=PATH` / `--oligo NAME=PATH` 改为样本目录 `--input DIR`；JSON `schema_version` 升为 3，新增 `samples[]`、`pairings[]`、`pairs[].expected_pair`、`rankings[].expected_candidate` 等字段。另支持 FASTQ 符号链接、文件级并行的 `--threads` 与 `timings` 阶段计时。
- v0.2：从单向覆盖率排名改为多指标一致性，默认抽样改为全流蓄水池。速度、峰值内存实测见 [`docs/assessment-2026-11-06.md`](docs/assessment-2026-11-06.md)，行为与迁移说明见 [`docs/changes-v0.2.md`](docs/changes-v0.2.md)；这两份文档描述旧版输入模型。

保留旧报告作为结果记录，不应将跨版本的排序差异直接解释为样本变更。余弦范数与点积使用整数累计后转浮点，最后几位可能不同。

解析缓冲区循环复用；Top-N 使用有界堆（O(K) 额外空间）；每文库范数仅计算一次；过滤后在表明显稀疏时收缩 HashMap。不是将完整 FASTQ 读入内存。

## 基准

`python3 benchmarks/run_macos.py [--output-dir DIR]` 会生成样本目录结构的合成 R1 数据，依赖已构建的 release 二进制与 macOS `/usr/bin/time -l`，结果保留在目录内。脚本固定 `--threads 1`、使用默认全量 reads，测的是单线程单文件吞吐，便于与历史数据比较；文件级并行的收益见「并行与资源」。基准脚本测量的是实现性能，不作生物学验证。
