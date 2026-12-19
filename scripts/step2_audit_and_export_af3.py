import csv
import json
import os
import re

PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
V2_DIR = f"{PROJ}/03_linker_design/rfdiff_c3_tripod_v2"
MPNN_WORK = f"{V2_DIR}/02_mpnn"
AF3_JSON = f"{PROJ}/05_af3_validation/af3_decoupled_collar_showdown.json"
OUT_CSV = f"{MPNN_WORK}/v2_mpnn_candidates.csv"

with open(f"{MPNN_WORK}/meta_refs.json") as f:
    meta = json.load(f)
SELECTED = meta["selected"]
STALK_SEQ = meta["stalk_seq"]
I53A_SEQ = meta["i53a_mam_seq"]

# Kyte-Doolittle 亲疏水指数表（负值代表亲水，暴露在纳米颗粒表面的接头应避免过强疏水性）
KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
CHG74 = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}

def calc_gravy(seq):
    return sum(KD.get(a, 0.0) for a in seq) / len(seq)

def calc_chg(seq):
    return sum(CHG74.get(a, 0.0) for a in seq)

def parse_mpnn_fa(fa_path):
    records = []
    header, seq_buf = None, []
    with open(fa_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_buf)))
                header, seq_buf = line[1:], []
            else:
                seq_buf.append(line)
        if header is not None:
            records.append((header, "".join(seq_buf)))
    return records

candidates = []
best_per_backbone = {}

for bb in SELECTED:
    fa_path = f"{MPNN_WORK}/out/seqs/{bb}.fa"
    recs = parse_mpnn_fa(fa_path)
    # 跳过索引 0（原始输入占位序列），只审计索引 1..8 的设计序列
    bb_rows = []
    for hdr, raw_seq in recs[1:]:
        parts = raw_seq.split("/")
        assert len(parts) == 3, f"{bb} 链数不为 3: {len(parts)}"
        # 严格校验 100% C3 对称性 + 固定茎段与 I53-50A_C79A_C103A 零突变
        assert parts[0] == parts[1] == parts[2], f"{bb} 发现 C3 链序列不一致"
        s_a = parts[0]
        assert s_a[:20] == STALK_SEQ, f"{bb} 固定茎段发生漂移"
        assert s_a[40:] == I53A_SEQ, f"{bb} 固定 I53-50A 发生漂移"

        lnk = s_a[20:40]
        m_sc = re.search(r"score=([0-9.]+)", hdr)
        m_id = re.search(r"sample=(\d+)", hdr)
        score = float(m_sc.group(1)) if m_sc else 9.99
        sid = int(m_id.group(1)) if m_id else 0

        gravy = calc_gravy(lnk)
        chg = calc_chg(lnk)
        cys_n = lnk.count("C")
        pro_n = lnk.count("P")
        nglyc_n = len(re.findall(r"N[^P][ST]", s_a[17:43]))  # 跨接缝扫描意外 N-糖基化基序
        deam_n = sum(lnk.count(mot) for mot in ("NG", "NS", "DG"))

        # 严格可开发性质检：0 Cys, 0 跨接缝 N-糖基化, 0 脱酰胺, 0 螺旋内脯氨酸, 亲水/温和 GRAVY <= 0.25
        strict_ok = (cys_n == 0 and nglyc_n == 0 and deam_n == 0 and pro_n == 0 and gravy <= 0.25)
        soft_ok = (cys_n == 0 and nglyc_n == 0)

        row = {
            "Backbone": bb,
            "Sample": f"s{sid}",
            "Linker20": lnk,
            "MPNN_Score": round(score, 4),
            "GRAVY": round(gravy, 3),
            "Chg74": round(chg, 1),
            "Cys": cys_n,
            "NGlyc": nglyc_n,
            "Deam": deam_n,
            "Pro": pro_n,
            "QC": "STRICT_PASS" if strict_ok else ("SOFT_PASS" if soft_ok else "FAIL"),
            "FullSeq": s_a,
        }
        candidates.append(row)
        bb_rows.append(row)

    # 每条骨架内部按严格质检优先 -> MPNN_Score 从低到高（越低结构契合越好）-> 亲水优先排序
    bb_rows.sort(key=lambda r: (0 if r["QC"] == "STRICT_PASS" else (1 if r["QC"] == "SOFT_PASS" else 2), r["MPNN_Score"], r["GRAVY"]))
    best_per_backbone[bb] = bb_rows[0]

# 保存全部 32 条候选序列 CSV
with open(OUT_CSV, "w", newline="") as f:
    fields = [k for k in candidates[0].keys() if k != "FullSeq"]
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for r in candidates:
        w.writerow({k: r[k] for k in fields})

print("=== 4 条差异化骨架的 Top 1 C3 对称 SolubleMPNN 优胜序列（已 100% 校验 C3 一致 & 固定区零突变） ===")
hdr = f"{'Backbone':15s} | {'ID':3s} | {'Linker20 (AI C3 Tripod)':22s} | {'Score':>6s} | {'GRAVY':>6s} | {'Chg':>5s} | {'C/G/D/P':>7s} | {'QC'}"
print(hdr)
print("-" * len(hdr))
ranked_winners = [best_per_backbone[bb] for bb in SELECTED]
for r in ranked_winners:
    flags = f"{r['Cys']}/{r['NGlyc']}/{r['Deam']}/{r['Pro']}"
    print(f"{r['Backbone']:15s} | {r['Sample']:3s} | {r['Linker20']:22s} | {r['MPNN_Score']:6.3f} | {r['GRAVY']:6.3f} | {r['Chg74']:+5.1f} | {flags:>7s} | {r['QC']}")

# 导出 6 组解耦颈环 AlphaFold3 对比批处理 JSON（3 组人工经典接头对照 + 3 组 AI 刚性三脚架 Top 3）
af3_jobs = []
benchmarks = [
    ("Collar_V1_Flex12",       "GGSGGSGGSGGS"),
    ("Collar_V3_HelixExt16",   "GGSGGSGGSEKAAKAE"),
    ("Collar_V4_RigidEAAAK15", "GSEAAAKEAAAKGSG"),
]
for jname, lnk in benchmarks:
    seq = STALK_SEQ + lnk + I53A_SEQ
    af3_jobs.append({
        "name": jname,
        "modelSeeds": [],
        "sequences": [{"proteinChain": {"sequence": seq, "count": 3}}],
        "dialect": "alphafoldserver",
        "version": 1,
    })

# 从 Top 4 差异化骨架中取排名前 3 的 AI 刚性三脚架（含紧锁三脚架与高螺旋宽裕支腿）
for r in ranked_winners[:3]:
    jname = f"Collar_V5_{r['Backbone']}_{r['Sample']}"
    af3_jobs.append({
        "name": jname,
        "modelSeeds": [],
        "sequences": [{"proteinChain": {"sequence": r["FullSeq"], "count": 3}}],
        "dialect": "alphafoldserver",
        "version": 1,
    })

with open(AF3_JSON, "w") as f:
    json.dump(af3_jobs, f, indent=2)

print(f"\n>>> 已导出 32 条序列总表: {OUT_CSV}")
print(f">>> 已导出 6 组解耦颈环 AlphaFold3 对比 JSON (每组 ~714-738 aa，无 MSA 构象劫持): {AF3_JSON}")
print("    包含任务:")
for j in af3_jobs:
    s = j["sequences"][0]["proteinChain"]["sequence"]
    print(f"    - {j['name']:32s} | 单链 {len(s)} aa (三聚体 {len(s)*3} aa) | 总Cys={s.count('C')} (仅168-206二硫键)")
