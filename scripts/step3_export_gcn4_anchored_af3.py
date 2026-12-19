import os
import csv
import json
import re
import numpy as np
from Bio.PDB import PDBParser

PROJ = os.environ.get("HMPV_NP_PROJ", ".")
V2_DIR = f"{PROJ}/03_linker_design/rfdiff_c3_tripod_v2"
MPNN_WORK = f"{V2_DIR}/02_mpnn"
REF_PDB = f"{V2_DIR}/junction_c3_fullI53A.pdb"
MPNN_CSV = f"{MPNN_WORK}/v2_mpnn_candidates.csv"
OUT_JSON = f"{PROJ}/05_af3_validation/af3_gcn4_anchored_collar_showdown.json"

with open(f"{MPNN_WORK}/meta_refs.json") as f:
    meta = json.load(f)
STALK_SEQ = meta["stalk_seq"]      # 453..472 (20 aa)
I53A_SEQ = meta["i53a_mam_seq"]    # I53-50A_C79A_C103A (206 aa)

# 1. 从真实 Z 轴对齐晶体坐标中测量 453..472 每个残基侧链 Cβ 的径向朝向
#    inward = r_CA - r_CB > 0 表示侧链朝向 C3 中心轴（即卷曲螺旋疏水核心 a/d 位）
parser = PDBParser(QUIET=True)
st = parser.get_structure("ref", REF_PDB)
ch_a = list(st[0])[0]
stalk_res = [r for r in ch_a if r.id[0] == " " and 1 <= r.id[1] <= 20]
assert len(stalk_res) == 20, f"茎段残基数异常: {len(stalk_res)}"

inward_vals = []
for r in stalk_res:
    ca = r["CA"].coord
    r_ca = float(np.hypot(ca[0], ca[1]))
    if "CB" in r:
        cb = r["CB"].coord
        r_cb = float(np.hypot(cb[0], cb[1]))
        inward_vals.append(r_ca - r_cb)
    else:
        inward_vals.append(0.0)

# 枚举 453 位作为七肽重复 a..g (0..6) 的全部 7 种可能相位，选出 a/d 朝内投影总分最高的真实相位
REG_NAMES = ["a", "b", "c", "d", "e", "f", "g"]
phase_scores = []
for p0 in range(7):
    ad_score = sum(inward_vals[i] for i in range(20) if (p0 + i) % 7 in (0, 3))
    phase_scores.append((ad_score, p0))
phase_scores.sort(reverse=True)
best_score, best_p0 = phase_scores[0]

print("=== [1/2] 真实三维晶体坐标七肽重复 (Heptad Register) 相位实测 ===")
for sc, p0 in phase_scores[:3]:
    mark = " <-- 锁定真实相位" if p0 == best_p0 else ""
    print(f"  假设 Res453 = '{REG_NAMES[p0]}' 位 | a/d 朝内投影总分 = {sc:+.2f} A{mark}")

reg_str = "".join(REG_NAMES[(best_p0 + i) % 7] for i in range(20))
ad_res = [f"{STALK_SEQ[i]}{453+i}({REG_NAMES[(best_p0+i)%7]})" for i in range(20) if (best_p0 + i) % 7 in (0, 3)]
print(f"  453..472 序列: {STALK_SEQ}")
print(f"  453..472 相位: {reg_str}")
print(f"  朝内核心 a/d : {', '.join(ad_res)}")

# 2. 按实测相位无缝裁剪经典 GCN4-pII (1GCM, idx 0=R 为 g 位，idx 1=M 为 a 位，I5/I9/I12/I16/I19/I23/I26/I30 全疏水核心)
#    在 24..30 aa 区间内选定精确长度 L，使 (L + 6) % 7 == best_p0，保证接缝连续无甘氨酸中断
GCN4_PII_30 = "RMKQIEDKIEEILSKIYHIENEIARIKKLI"
match_L = [L for L in range(24, 31) if (L + 6) % 7 == best_p0][0]
GCN4_CAP = GCN4_PII_30[:match_L]
gcn4_reg = "".join(REG_NAMES[(i + 6) % 7] for i in range(match_L))
print(f"\n  无缝对相 GCN4-pII 帽 ({match_L} aa): {GCN4_CAP}")
print(f"  GCN4-pII 相位验证        : {gcn4_reg} | {reg_str[:7]}...")
assert (match_L + 6) % 7 == best_p0 and "C" not in GCN4_CAP

# 3. 从 SolubleMPNN 候选表中提取 3 条 0-Met 差异化 AI 三脚架优胜接头 (0_s7, 7_s1, 1_s5)
mpnn_map = {}
with open(MPNN_CSV) as f:
    for r in csv.DictReader(f):
        mpnn_map[(r["Backbone"], r["Sample"])] = r["Linker20"]

targets = [
    ("GCN4_V1_Flex12",       "GGSGGSGGSGGS"),
    ("GCN4_V3_HelixExt16",   "GGSGGSGGSEKAAKAE"),
    ("GCN4_V4_RigidEAAAK15", "GSEAAAKEAAAKGSG"),
    ("GCN4_V5_0_s7",         mpnn_map[("c3_full_l20_0", "s7")]),
    ("GCN4_V5_7_s1",         mpnn_map[("c3_full_l20_7", "s1")]),
    ("GCN4_V5_1_s5",         mpnn_map[("c3_full_l20_1", "s5")]),
]

af3_jobs = []
print("\n=== [2/2] 导出 6 组双端 C3 锚定 (GCN4-pII + 453..472 + Linker + I53-50A) AF3 批处理 JSON ===")
for name, lnk in targets:
    full_seq = GCN4_CAP + STALK_SEQ + lnk + I53A_SEQ
    cys_n = full_seq.count("C")
    nglyc_n = len(re.findall(r"N[^P][ST]", full_seq))
    assert cys_n == 2 and nglyc_n == 0, f"{name} 质检异常: Cys={cys_n}, NGlyc={nglyc_n}"
    af3_jobs.append({
        "name": name,
        "modelSeeds": [],
        "sequences": [{"proteinChain": {"sequence": full_seq, "count": 3}}],
        "dialect": "alphafoldserver",
        "version": 1,
    })
    print(f"  - {name:22s} | 单链 {len(full_seq)} aa (三聚体 {len(full_seq)*3} aa) | Linker={lnk:20s} | Cys={cys_n}(0游离) | NGlyc={nglyc_n}")

with open(OUT_JSON, "w") as f:
    json.dump(af3_jobs, f, indent=2)
print(f"\n>>> 已保存: {OUT_JSON}")
