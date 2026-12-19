# hMPV Pre-F × I53-50 60 聚体自组装纳米颗粒疫苗计算设计管线

> 🌐 **语言切换**：[English](README.md) | **简体中文**  
> 📂 **计算蛋白与疫苗设计作品集（`Rainbow-Maidang`）**：[1. 蛋白热稳定性改造管线](https://github.com/Rainbow-Maidang/ProteinMPNN-Stability-Pipeline) · [2. 病毒表位从头支架设计](https://github.com/Rainbow-Maidang/hMPV-Epitope-Scaffold-Design) · **3. 60 聚体纳米颗粒疫苗设计（当前）**

[![Python](https://img.shields.io/badge/Python-3.10+-blue.svg)](https://www.python.org/)
[![PyRosetta](https://img.shields.io/badge/PyRosetta-4-orange.svg)](https://www.pyrosetta.org/)
[![RFdiffusion](https://img.shields.io/badge/RFdiffusion-C3%20Symmetry-green.svg)](https://github.com/RosettaCommons/RFdiffusion)
[![SolubleMPNN](https://img.shields.io/badge/SolubleMPNN-C3%20Tied-teal.svg)](https://github.com/dauparas/ProteinMPNN)
[![AlphaFold3](https://img.shields.io/badge/AlphaFold3-5--Seed%20Audit-purple.svg)](https://alphafoldserver.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **端到端基于结构的计算纳米颗粒疫苗设计流水线**：将 20 个融合前稳定化人偏肺病毒 F 糖蛋白三聚体（**hMPV Pre-F**，共 60 拷贝，采用第 2 代结晶验证构型 `DS-CavEs2 / 7SEM` 与 `5WB0`）精准展示在双组分正二十面体自组装纳米颗粒 **I53-50**（`7SGE`）表面，对标临床 C3-to-C3 纳米颗粒疫苗范式（*Cell* 2019 `DS-Cav1-I53-50`、阿斯利康 `IVX-A12`、`SKYCovione`）。
>
> *本仓库全部结构模板与序列均严格来源于公开 RCSB PDB 数据库（`7SGE`、`5WB0`、`7SEM`、`7TL0`、`7TJQ`、`1GCM`），不含任何未公开实验数据。*

---

## 三维结构封面展示

| 完整 180 链 60 聚体纳米颗粒（`45.51 nm`，`dZ = 18 Å, dTheta = 30°`） | 双端锚定 AF3 盲测对比：AI 冠军三脚架（`V5_1_s5`, `ipTM=0.80`） vs *Cell* 2019 对照（`V3`, `ipTM=0.71`） |
| :---: | :---: |
| ![60-mer 纳米颗粒封面图](figures/chimerax_60mer_cover.png) | ![AI 刚性三脚架 vs 经典对照](figures/chimerax_v5_vs_v3_tripod.png) |
| *20× hMPV Pre-F 三聚体（宝石蓝）、20× I53-50A（翡翠青）、12× I53-50B（珍珠银）；三大中和抗体全长 Fab 实现 60/60 满载零碰撞* | *AlphaFold 官方离散 pLDDT 着色：AI 冠军三脚架实现 0 黄 0 橙完整 C3 收敛，经典半刚性对照 V3 发生 2+1 拆裂（`68.4 Å`）与大片无序橙环* |

---

## 项目核心亮点与工程突破

1. **Phase 1–2｜正二十面体 60 聚体空间几何审计与淋巴结粒径优化（132 组位姿全扫描）**：
   - 精准量化了 `I53-50A` 融合界面的两大隐藏几何约束：**`ΔR = 20.49 Å`** 的 C3-to-C3 径向错配（`I53-50A` N 端半径 `28.76 Å` vs Pre-F C 端 `8.27 Å`），以及比 N 端高出 **`+7.0 Å`** 的 `Res 105` 中心穹顶（在 `dZ = 6–15 Å` 时会导致严重穿模，`DomeClr = 1.3–3.4 Å`）。
   - 锁定黄金均衡位姿 **`dZ = 18 Å, dTheta = 30°`**：整颗 60 聚体外径 **`45.51 nm`**（稳稳落在 `25–50 nm` 最佳淋巴结引流窗口），穹顶净空 `4.16 Å`，相邻含糖抗原最小间距 **`58.34 Å`**，Site III 表位间距 **`8.91 nm`**（落入 `5–10 nm` B 细胞受体高效交联区）。
2. **Phase 3｜拥挤 60 聚体表面 70 Å 全长 Fab 中和抗体可及性审计**：
   - 将真实 70 Å 全长 Fab（`7SEM`，`RMSD = 0.49 Å`）嫁接至 **SAN32-2（Site Ø）**、**SAN27-14（Site V）** 与 **MPE8（Site III）** 三大强中和表位，证实黄金位姿下三类抗体均可实现 **0 碰撞与 60/60（100%）满载同步结合**。
3. **Phase 4A｜哺乳动物分泌表达改造：PyRosetta 对称三聚体去游离 Cys 能量扫描**：
   - 消除 `I53-50A` 表面游离半胱氨酸（`C79`、`C103`）以防止内质网错误二硫键交联聚沉，同时完整保留内源真二硫键 `C168–C206`（`2.04 Å`）。
   - PyRosetta 固定骨架对称三聚体扫描从 5 组方案中独立重现出唯一稳定化组合 **`C79A/C103A`（三聚体 `-0.22 REU` / 单亚基 `-0.07 REU`）**，与 *Cell* 2019 报道的 `I53-50A1.1` 完全一致。
4. **Phase 4B｜三轮 RFdiffusion C3 对称几何边界消融（`v1` → `v2` → `v3`）**：
   - **v1（截断半桶 `1..125` + `24 aa`）**：`0/12` 通过 —— 全尺寸后验审计捕获 **12/12 向下钻入缺失 TIM-桶内腔穿模**（`Z_min = -20.2 Å`，`I53_Cl = 27–45`）。
   - **v3（完整桶体 `1..206` + `45 aa`）**：`0/8` 通过 —— 底部 0 碰撞，但在紧凑 `dZ = 18 Å` 颈环中长度过载，**8/8 向上顶撞未建模的 Pre-F 主体**（`Z_max = 29.4–40.3 Å`）。
   - **v2（完整桶体 `1..206` + `20 aa` C3 刚性三脚架）**：**`8/8 (100%)` 零碰撞通过**（`MotifRMSD = 0.15–0.18 Å`，α-螺旋占比 `75–85%`，严格位于 `Z = [+0.3, +17.4] Å` 安全走廊内，上下双零碰撞）。
5. **Phase 4C–5｜C3 对称绑定 SolubleMPNN 与双端锚定 `GCN4-pII` AlphaFold3 六组终极对决**：
   - 揭示了 **AlphaFold3 在病毒融合蛋白全长预测中的 MSA 构象劫持盲区**：深度野生型多序列比对会压倒少数点突变，将 `5WB0` 与晶体学证实的 2 代 `7SEM DS-CavEs2` 均强行拉向热力学极小值的融合后（Post-F）长矛。
   - 构建零病毒 MSA 干扰的**双端真实 C3 锚定颈环测试装置**：实测 `5WB0` 茎段三维 `Cα-Cβ` 七肽重复相位，将平行 C3 卷曲螺旋帽 `GCN4-pII`（`1GCM`）无缝对相嫁接至 `453..472` 顶部。
   - 在全部 5 个 AF3 随机种子复核中，AI 刚性三脚架冠军 **`V5_1_s5`（`ENKKKTKILETLEKNKEKFE`）** 全面横扫 3 种经典人工接头：**`ipTM = 0.80`（5 种子 `0.792 ± 0.004`）**、**全链 0 黄 0 橙（`0/0`）**、接头 `pLDDT = 86.8 / 81.2`、顶部 `Apex-iPAE = 7.38 Å` —— 显著超越 *Cell* 2019 `V3_HelixExt16`（`0.71`，`2+1` 拆裂至 `68.4 Å`）、`V1_Flex12`（`0.73`，拆裂至 `77.2 Å`）及人工刚性 `V4_RigidEAAAK15`（`0.74`，`64` 个发黄折弯残基）。

---

## 核心数据可视化总览

### 1. Phase 2–5 全流程四面板汇总大图（300 DPI）
![全流程汇总大图](figures/hmpv_i53_50_pipeline_summary.png)

### 2. Phase 5 双端锚定 AlphaFold3 细粒度三面板对比（300 DPI）
![Phase 5 AF3 细粒度对比](figures/phase5_gcn4_af3_showdown.png)

---

## 定量实验结果

### Phase 4A：PyRosetta 对称三聚体去游离 Cys 能量扫描（`I53-50A`）
| 变体 | 79 位 | 103 位 | 三聚体 ΔΔG (REU) | 单亚基 ΔΔG (REU) | 稳定性评估 |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `WT_7SGE` | `C` | `C` | `+0.00` | `+0.00` | 野生型基准（含 2 个游离 Cys） |
| `C79A_C103A` | `A` | `A` | `-0.22` | `-0.07` | **唯一稳定化突变（强烈推荐）** |
| `C79S_C103S` | `S` | `S` | `+12.71` | `+4.24` | 偏不稳定 |
| `C79A_C103S` | `A` | `S` | `+5.12` | `+1.71` | 可接受 |
| `C79S_C103A` | `S` | `A` | `+7.13` | `+2.38` | 可接受 |
| `C79V_C103A` | `V` | `A` | `+55.47` | `+18.49` | 偏不稳定 |

### Phase 4B：三轮 RFdiffusion C3 几何边界消融对比
| 轮次 | 输入骨架上下文 | 扩散接头长度 | 全尺寸零碰撞通过率 | 接头 Z 轴区间（Å） | 核心失效 / 成功机制 |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **v1** | 截断半桶（`1..125`） | `24 aa` | `0 / 12` | `[-20.2, +12.0]` | 向下钻入缺失下桶腔 `126..206`（`I53_Cl = 27–45`） |
| **v2** | **完整桶体（`1..206`）** | **`20 aa`** | **`8 / 8 (100%)`** | **`[+0.3, +17.4]`** | **上下界黄金窗口（`75–85%` 螺旋，上下双零碰撞）** |
| **v3** | 完整桶体（`1..206`） | `45 aa` | `0 / 8` | `[+0.2, +40.3]` | 底部 0 碰撞，但在 `dZ = 18 Å` 处向上顶撞 Pre-F 主体（`Head_Cl = 6–48`） |

### Phase 5：双端锚定 `GCN4-pII` AlphaFold3 六组终极对比（`n = 5` 种子）
| 构型 | 类型 | AF3 Top-0 `ipTM` | 5 种子 `ipTM`（均值±标准差） | `pTM` | 跨域 `mPAE` | 顶部链间 `iPAE` | 接头 `pLDDT`（均值/最低） | `<70 / <50` 残基数 | 顶部最大间距 | 拓扑结论 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `GCN4_V3_HelixExt16` | 人工经典 | 0.71 | 0.698 ± 0.012 | 0.75 | 26.30 Å | 22.85 Å | 57.5 / 21.0 | 123 / 36 | 68.4 Å | 2+1 三聚体拆裂 |
| `GCN4_V1_Flex12` | 人工经典 | 0.73 | 0.596 ± 0.150 | 0.76 | 24.99 Å | 22.51 Å | 35.9 / 22.1 | 115 / 48 | 77.2 Å | 2+1 三聚体拆裂 |
| `GCN4_V4_RigidEAAAK15` | 人工经典 | 0.74 | 0.740 ± 0.000 | 0.76 | 26.22 Å | 12.09 Å | 69.7 / 59.9 | 64 / 0 | 15.1 Å | 中段发黄折弯 |
| `GCN4_V5_0_s7` | AI 设计 | 0.73 | 0.732 ± 0.004 | 0.76 | 25.19 Å | 8.27 Å | 77.6 / 70.9 | 0 / 0 | 15.2 Å | 完整 C3 三脚架 |
| `GCN4_V5_7_s1` | AI 设计 | 0.78 | 0.774 ± 0.005 | 0.80 | 20.62 Å | 7.45 Å | 86.0 / 80.1 | 0 / 0 | 15.1 Å | 完整 C3 三脚架 |
| **`GCN4_V5_1_s5`** | AI 设计 | **0.80** | **0.792 ± 0.004** | 0.81 | **20.51 Å** | **7.38 Å** | **86.8 / 81.2** | **0 / 0** | 15.0 Å | **完整 C3 三脚架** |

### 最终定版 2 代纳米颗粒候选疫苗序列与成药性证书（`DS-CavEs2 — AI 三脚架 — I53-50A_C79A_C103A`）
| 候选构型 | AI 刚性三脚架接头（`20 aa`） | 单体分子量 | 60 聚体总分子量（180 链+糖链） | 等电点 `pI` | pH 7.4 净电荷 | 接头 `GRAVY` | Cys / 真二硫键 / 游离 | 接头 Met / 脱酰胺 |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CHAMPION_V5_1_s5`** | `ENKKKTKILETLEKNKEKFE` | `74.1 kDa` | `5.72 MDa` | `5.88` | `-4.8` | `-1.915` | `20 / 10 对 / 0 游离` | `0 / 0` |
| **`BACKUP_V5_7_s1`** | `LKDKEKRRLEELGELSKTNE` | `74.0 kDa` | `5.72 MDa` | `5.63` | `-6.8` | `-1.790` | `20 / 10 对 / 0 游离` | `0 / 0` |

完整定版 FASTA 序列见 [`results/FINAL_CHAMPION_hMPV_DSCavEs2_I53_50A.fasta`](results/FINAL_CHAMPION_hMPV_DSCavEs2_I53_50A.fasta)。

---


### Phase 5B 方法学对照：全长含糖 15 模型原子级实证 AF3 的 MSA Post-F 坍缩盲区

为严格回应“为何必须使用零病毒 MSA 干扰的 **`GCN4-pII` 双端锚定法** 而非直接跑全长 Pre-F 复合物来评判接头刚性”，我们对终版全长含糖融合三聚体（`3×F2 + 3×[DS-CavEs2_F1—Linker—I53-50A_C79A_C103A] + 9 条真实核心 N-糖链`，`2,085 tokens`）及全长 `7SEM MPE8 Fab`（`2,529 tokens`）补跑了 3 组共 15 个模型的原子级诊断（完整数据见 [`results/phase5b_full_length_af3_diagnostic.csv`](results/phase5b_full_length_af3_diagnostic.csv)）：

| 全长含糖 AF3 任务（每组 5 模型） | vs Pre-F (`5WB0`) | vs Post-F (`5L1X`) | `T127C–N153C` | `T365C–V463C` | `I53-50A C168–C206` | `F472` 边长 | 完整 `I53-50A` 三聚体 (`<2.5 Å`) | 同轴倾角 | `MPE8 Fab` `ipTM` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `full_dscaves2_backup_v5_7_s1_9gly` | `49.9–50.5 Å` | **`0.67–1.05 Å`** | `38.2–40.7 Å` | `117.8–118.7 Å` | **`1.72–1.95 Å`** | `22.2–22.7 Å` | 2/5 (最佳 1.84 Å) | `1.2–1.9°` | `—` |
| `full_dscaves2_champion_v5_1_s5_9gly` | `50.1–50.2 Å` | **`0.70–1.06 Å`** | `38.3–39.1 Å` | `117.5–119.1 Å` | **`1.77–1.95 Å`** | `22.0–23.0 Å` | 1/5 (最佳 2.13 Å) | `1.0–2.5°` | `—` |
| `full_dscaves2_champion_v5_1_s5_plus_mpe8_fab` | `50.0–50.3 Å` | **`0.62–1.30 Å`** | `38.3–40.8 Å` | `117.5–118.5 Å` | **`1.59–1.98 Å`** | `22.2–22.9 Å` | 0/5 (受 +8.2 Å 外扩反拉) | `1.2–3.7°` | `0.10 (5/5 拒绝结合)` |

- **同一模型内的铁证对照**：全部 15/15 模型均完好保留了 `I53-50A` 自身的内源二硫键（`C168–C206 = 1.59–1.98 Å`），却强行扯断了晶体学证实的 `DS-CavEs2` 工程二硫键（`T127C–N153C = 38.2–40.8 Å`，`T365C–V463C = 117.5–119.1 Å`），使 15/15 全量坍缩至热力学最低能态 Post-F（与 `5L1X` 的 `CA RMSD = 0.62–1.30 Å`）。
- **完整自洽的力学因果链**：Post-F 坍缩摧毁了 Pre-F 特异的 Site III 表位，因此 `MPE8 Fab` 准确拒绝结合（`ipTM = 0.10`，5/5）；同时将 C 端茎部 `F472` 三角边长从 Pre-F 的 `14.3 Å` 撑爆至 `22.0–23.0 Å`（`+8.2 Å`）。这一人为 `+8.2 Å` 外扩冲击也诚实解释了为何在全长坍缩模型中 `V5_1_s5` 仅 `1/5` 种子（`2.13 Å`）、`V5_7_s1` 有 `2/5` 种子（`1.84–1.89 Å`）维持完整 `I53-50A` 三聚体（同轴倾角仍稳守 `1.0°–2.5°`），二者互为互补主/备候选。

---

## 运行环境与可移植配置

仓库内全部 `scripts/*.py` 均已去除个人服务器硬编码路径，统一通过环境变量 `HMPV_NP_PROJ`（默认当前目录 `.`）定位工作区：

```bash
pip install -r requirements.txt
export HMPV_NP_PROJ=/path/to/your/workspace
```

*（外部计算引擎依赖：Phase 4A 需 `PyRosetta-4`，Phase 4B 需 `RFdiffusion`，Phase 4C 需 `ProteinMPNN/SolubleMPNN`，Phase 5 使用 `AlphaFold Server`。）*

---

## ChimeraX 三维可视化复现命令

解压并用 **UCSF ChimeraX** 打开 `structures/hMPV_PreF_I53_50_60mer_optimal.cif.gz`（Windows 下建议放纯英文目录），在底部命令栏运行：

```text
hide #1 atoms; hide #1 cartoons; molmap /F* 6 gridSpacing 1.8; molmap /A* 6 gridSpacing 1.8; molmap /B* 6 gridSpacing 1.8; color #2 #2563EB; color #3 #14B8A6; color #4 #CBD5E1; set bgColor white; lighting soft; graphics silhouettes true width 1.2 depthJump 0.05; view
```

复现 **AI 冠军三脚架（`V5_1_s5`）vs *Cell* 2019 对照（`V3_HelixExt16`）** 官方离散 `pLDDT` 同框对比图：

```text
open structures/GCN4_V5_1_s5_champion_af3_model0.pdb
open structures/GCN4_V3_HelixExt16_ctrl_af3_model0.pdb
matchmaker #2 to #1; tile; hide atoms; cartoon; color bfactor palette 0,#ff7d45:49.99,#ff7d45:50,#ffdb13:69.99,#ffdb13:70,#65cbf3:89.99,#65cbf3:90,#0053d6:100,#0053d6; set bgColor white; lighting soft; graphics silhouettes true width 1.2 depthJump 0.05; view
```

---

## 作者

**Zuut（`Rainbow-Maidang`）** — 计算疫苗与从头蛋白质设计开源作品集。
