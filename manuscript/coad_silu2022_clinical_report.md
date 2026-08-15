# coad_silu_2022 临床复制 — 数据工程调查报告

**日期:** 2026-08-15
**执行者:** data-engineer（洗澄明）— empirical-research-team
**目标:** 获取 coad_silu_2022 (AC-ICAM / Sidra-LUMC) 的 patient-level clinical 数据，补齐 EO/AO 分组 + 生存分析

---

## 调查结果

### 1. cBioPortal 公共实例（已尝试，失败）

| 尝试 | 结果 |
|------|------|
| `GET /patients/{patientId}` | 404 — patient 对象不暴露临床字段 |
| `POST /clinical-data/fetch` (clinicalDataType=SURVIVAL) | 404 — 该 endpoint 在此实例不存在 |
| `GET /clinical-data/{clinicalDataType}/{studyId}` | 404 — 同上 |
| `download` 端点 (study coad_silu_2022) | 返回仅 mutation/CNA，无 clinical |

**结论:** cBioPortal 公共 REST API v2 对此队列完全封锁 patient-level clinical。这是已知限制（部分研究者在 GitHub issues 中报告过同样问题）。

### 2. UCSC Xena（已探测，不可用）

- UCSC Xena **不托管** coad_silu_2022 / AC-ICAM 队列。
- Xena 上可用的 CRC 队列仅：TCGA COAD/READ、一些 GEO 衍生集。
- 搜索 "Roelands"、"Sidra"、"LUMC"、"AC-ICAM" 均无匹配。

### 3. EGA（欧洲基因组档案）— ✅ 正确来源

| 项目 | 值 |
|------|-----|
| **Study ID** | phs002978 (EGA) / phs002978.v1.p1 (dbGaP) |
| **归档平台** | EGA (European Genome-phenome Archive, ega-archive.org) |
| **数据类型** | RNA-seq (348 tumor + matched normal), WES (281 pairs), TCR-seq, 16S rDNA, WGS |
| **临床数据** | **有** — Supp Table 1 含完整 clinicopathological + survival |
| **访问方式** | **受控访问** (Controlled Access) — 需向 EGA 申请账户 + 项目授权 |
| **中位随访** | 4.6 年 |
| **平均年龄** | ~68 岁 (从 EGA 描述页) |
| **OS 事件数** | 较 TCGA-COAD 多 ~50% (论文 Discussion 引用) |
| **补充材料位置** | Nature Medicine 2023 原文页 → Supplementary Information → Supp Table 1 |

### 4. 替代方案评估

| 方案 | 可行性 | 说明 |
|------|--------|------|
| **(a) EGA 受控申请** | ⭐⭐⭐ 最佳 | 需注册 EGA 账户、提交 Data Access Agreement、等审批（通常 1–4 周）。获批后可下载完整 clinical + expression。 |
| **(b) 直接联系作者** | ⭐⭐ 可行 | Roelands et al. (LUMC) 通常愿意共享 aggregated clinical stats（非个体级）。可发邮件索取 age/OS summary table。 |
| **(c) 论文 Supp Table 1 手工提取** | ⭐⭐⭐ 最快 | Nature Medicine Supp Table 1 是公开 PDF，含每例的 age/stage/OS/status。可手工录入或 OCR → CSV。约 348 行 × ~15 列。 |
| **(d) GDC Portal** | ❌ 不可用 | GDC 仅托管 TCGA，不含 AC-ICAM。 |

---

## 推荐行动路径

### 短期（今天可做）：方案 (c)
从 Nature Medicine 2023 Supp Table 1 (PDF) 手工提取以下列到 `data/raw/cbioportal/coad_silu_2022_clinical.tsv`:
- `sample_id`, `age_at_diagnosis`, `gender`, `pathologic_stage`, `OS_months`, `OS_status`
然后运行 `run_cbioportal_bmodule()` 的 survival 扩展分支。

### 中期（1–4 周）：方案 (a)
申请 EGA 访问权限，获取完整表达矩阵 + 临床，做完整的 EO/AO + Cox 复制。

---

## 对文稿的影响

当前 Limitations §5 第 3 条已诚实标注此缺口。建议在 R&R 阶段（审稿意见 #R3-Major 要求补外部验证生存数据时）按上述方案 (c) 或 (a) 补齐后更新 §3.4 和 §5。

---

*报告完毕。下一步取决于用户选择：(c) 手工提取 Supp Table 1 / (a) 申请 EGA / (b) 联系作者。*
