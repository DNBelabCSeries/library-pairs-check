# v0.8 白名单位图查找与单样本统计背景基准

> 历史v0.8设计记录；固定低富集告警已在v0.9取消，当前行为见optimization-v0.9.md。

针对 v0.7 及历史版本中「单样本场景缺乏定量参考基准」与「白名单哈希查找开销」两项问题完成优化与功能升级。

---

## 一、 白名单查找 Bitset 优化

### 1. 原理
DNBelab C4 结构的 CB1 与 CB2 各由 10 bp 碱基构成。将 A/C/G/T 双位编码后，10 bp 的数值空间严格介于 $0 \sim 4^{10}-1$（即 $0 \sim 1,048,575$）。

* **旧实现**：使用 `HashSet<u32>`，每条 read 提取左右两个片段需进行两次哈希计算（SipHash/DefaultHasher）与哈希表桶跳转。
* **新实现**：采用 **128 KiB 紧凑位图**（`Box<[u64; 16384]>`）。
  * 内存大小：$16,384 \times 8 = 131,072$ 字节（128 KiB），是否常驻缓存取决于硬件和并发工作集。
  * 查找指令：`word = key >> 6`，`bit = key & 63`，通过索引、移位和按位与判断，避免哈希查找；仍存在边界检查，实际收益以端到端基准为准。

---

## 二、 单样本统计背景基准（Random Baseline）

### 1. 问题背景
在多样本（$\ge 2$ 样本）场景中，程序可以通过横向对比 cDNA 与多个 oligo 候选的相对丰度指标选出优先配对。但在实际生产交付中，常常仅有**单个样本**需要进行质控验收。

因缺少横向竞争候选，单对模式在逻辑上必须保持 `status = single_candidate_unresolved` 且 `preferred_candidate = null`，以防将自然交集误判为肯定配对。但这导致交付质控时缺乏可解释的定量依据。

### 2. 零假设数学模型
基于 DNBelab C4 预置白名单空间构建超几何分布随机背景基准：

* **白名单全组合空间**：
  $$N_{\text{total}} = 1536 \times 1536 = 2,359,296$$
* **达标 Barcode 集合**：
  设 cDNA 的达标 Barcode 数为 $K = |A|$，oligo 的达标 Barcode 数为 $n = |B|$，实际观察到的共有达标 Barcode 数为 $k$。
* **零假设（$H_0$）下的期望与方差**：
  假定 cDNA 与 oligo 独立且在全空间内均匀抽取，共有 Barcode 数量服从超几何分布：
  * **随机期望交集**：
    $$\mu = \frac{K \cdot n}{N_{\text{total}}}$$
  * **方差与标准差**：
    $$\sigma^2 = \frac{K \cdot n \cdot (N_{\text{total}} - K) \cdot (N_{\text{total}} - n)}{N_{\text{total}}^2 \cdot (N_{\text{total}} - 1)}$$
    $$\sigma = \sqrt{\sigma^2}$$
  * **技术富集倍数（Fold Enrichment）**：
    $$\text{Fold} = \frac{k}{\mu} \quad (\mu > 0)$$
  * **技术离散度 Z-Score**：
    $$Z = \frac{k - \mu}{\sigma} \quad (\sigma > 0)$$

### 3. 结果解释与安全边界
* **单样本质控参考（v0.9修正）**：
  * 富集倍数上限为 `N_total / max(K,n)`。高占用率文库即使完全配套也不可能达到很大的富集倍数，不存在已验证的“正常必须大于50倍”规则。
  * 原先固定 `Z < 3` 或 `Fold < 2` 的低富集告警已移除。背景只作解释性统计，不能直接判定异常/错配。
  * 完全覆盖导致交集不随机、方差为0，此时Z-score未定义，报告NA；v0.9新增理论边界和无区分力提示。
* **严谨性申明**：
  * 随机背景基准假设 Barcode 独立均匀使用。真实文库存在序列合成偏好、CB1/CB2 关联、PCR 扩增倾斜及环境游离 RNA 背景，因此该基准**仅作为解释性技术对照，不能直接作为生物学匹配概率或 p 值**。
  * 单候选模式依然保持 `status = single_candidate_unresolved`，避免绝对假阳性。

---

## 三、 输出规范与接口变更

1. **版本与 Schema**：
   * 工具版本：`0.8.0`；
   * JSON `schema_version`：`8`。
2. **新增字段**：
   * `pairs[].random_baseline` 与 `pairings[].random_baseline`：
     ```json
     {
       "total_combinations": 2359296,
       "expected_shared_barcodes": 0.4238,
       "standard_deviation": 0.6510,
       "z_score": 153.2,
       "fold_enrichment": 235.9
     }
     ```
3. **TSV 输出扩展**：
   标准输出 TSV 末尾追加三列：
   `expected_random_shared`, `fold_enrichment`, `z_score`。
4. **终端摘要提示**：
   单样本与多样本在 stderr 打印行均输出对应基准摘要：
   `[baseline: exp=0.0, z=1536.0, fold=19660.8x]`。
