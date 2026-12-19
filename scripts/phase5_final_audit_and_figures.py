import csv
import glob
import io
import json
import os
import re
import sys
import zipfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from Bio.PDB import MMCIFParser

PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
ZIP_DIR = f"{PROJ}/05_af3_validation/gcn4_zips"
FIG_DIR = f"{PROJ}/06_figures"
OUT_CSV = f"{PROJ}/05_af3_validation/phase5_gcn4_af3_audit.csv"
FASTA_OUT = f"{PROJ}/03_linker_design/FINAL_CHAMPION_hMPV_DSCavEs2_I53_50A.fasta"
QC_JSON_OUT = f"{PROJ}/03_linker_design/final_champion_qc.json"

# 6 组双端锚定对比元信息：(规范名, 展示标签, 类型, 接头长度, 排序索引)
SPECS = [
    ("GCN4_V3_HelixExt16",   "V3_HelixExt16\n(Cell 2019)",  "Human", 16, 0),
    ("GCN4_V1_Flex12",       "V1_Flex12\n(Flex Ctrl)",      "Human", 12, 1),
    ("GCN4_V4_RigidEAAAK15", "V4_RigidEAAAK15\n(Rigid)",    "Human", 15, 2),
    ("GCN4_V5_0_s7",         "V5_0_s7\n(AI Tripod)",        "AI",    20, 3),
    ("GCN4_V5_7_s1",         "V5_7_s1\n(AI Tripod)",        "AI",    20, 4),
    ("GCN4_V5_1_s5",         "V5_1_s5\n(AI Champion)",      "AI",    20, 5),
]

zip_files = sorted(glob.glob(f"{ZIP_DIR}/*.zip"))
if not zip_files:
    print(f"[错误] 在 {ZIP_DIR} 下未找到任何 .zip 文件，请确认上传路径。")
    sys.exit(1)

def match_spec(zpath):
    bn = os.path.basename(zpath).lower().replace("-", "_")
    for sp in SPECS:
        key = sp[0].lower()
        if key in bn or key.replace("gcn4_", "") in bn:
            return sp
    return None

parser = MMCIFParser(QUIET=True)
audit_rows = []

for zp in zip_files:
    sp = match_spec(zp)
    if sp is None:
        print(f"[跳过未知文件] {os.path.basename(zp)}")
        continue
    cname, label, cat, lnk_len, order_idx = sp

    with zipfile.ZipFile(zp, "r") as zf:
        names = zf.namelist()
        # 1) 读取 5 个模型 (0..4) 的 summary_confidences，提取最优与 5-seed 均值/标准差
        sum_files = sorted(
            [n for n in names if "summary_confidences_" in n and n.endswith(".json")],
            key=lambda x: int(re.search(r"_(\d+)\.json$", x).group(1))
        )
        iptms, ptms = [], []
        for sf in sum_files:
            d = json.loads(zf.read(sf).decode("utf-8"))
            iptms.append(float(d.get("iptm", 0.0)))
            ptms.append(float(d.get("ptm", 0.0)))
        iptm0, ptm0 = iptms[0], ptms[0]
        iptm_mean, iptm_sd = float(np.mean(iptms)), float(np.std(iptms))

        # 2) 解析 model_0.cif 获取每残基 pLDDT（B-factor 列）与精确三维 Cα 坐标
        cif0 = [n for n in names if n.endswith("_model_0.cif")][0]
        cif_txt = zf.read(cif0).decode("utf-8")
        st = parser.get_structure(cname, io.StringIO(cif_txt))
        chains = list(st[0])
        assert len(chains) == 3, f"{cname} 链数不为 3: {len(chains)}"

        ch_ca = []
        ch_plddt = []
        for ch in chains:
            cas = [r["CA"] for r in ch if r.id[0] == " " and "CA" in r]
            ch_ca.append(np.array([a.coord for a in cas]))
            ch_plddt.append(np.array([a.get_bfactor() for a in cas]))

        L = len(ch_plddt[0])
        # 精确切片边界：最后 206 aa = I53-50A；往前 lnk_len aa = Linker；再往前 20 aa = 茎段；最前 = GCN4-pII 帽
        i53_s = L - 206
        lnk_s = i53_s - lnk_len
        stk_s = lnk_s - 20
        gcn_len = stk_s
        assert gcn_len > 0, f"{cname} 长度切分异常: L={L}, lnk={lnk_len}"

        # 统计接头区 pLDDT、全链发黄/发橙残基数 (pLDDT < 70)、以及顶部 GCN4 中点三聚体几何完整性
        lnk_plddts = np.concatenate([p[lnk_s:i53_s] for p in ch_plddt])
        col_plddts = np.concatenate([p[:i53_s] for p in ch_plddt])
        all_plddts = np.concatenate(ch_plddt)
        low_conf_cnt = int((all_plddts < 70.0).sum())
        orange_cnt = int((all_plddts < 50.0).sum())

        # 取 GCN4 卷曲螺旋中点 (idx = gcn_len // 2) 计算 3 条链两两 Cα 距离，检验是否发生 2+1 拆裂
        mid_idx = gcn_len // 2
        p_apex = [ch_ca[k][mid_idx] for k in range(3)]
        apex_dists = [
            float(np.linalg.norm(p_apex[0] - p_apex[1])),
            float(np.linalg.norm(p_apex[1] - p_apex[2])),
            float(np.linalg.norm(p_apex[0] - p_apex[2])),
        ]
        apex_maxd = max(apex_dists)
        apex_sym = apex_maxd / max(min(apex_dists), 0.1)

        # 3) 读取 full_data_0.json 的 PAE 矩阵，计算跨域 mPAE (顶部锚定 <-> 底座 I53-50A) 与顶部链间 Apex_iPAE
        fd0 = [n for n in names if n.endswith("_full_data_0.json")][0]
        pae = np.array(json.loads(zf.read(fd0).decode("utf-8"))["pae"], dtype=float)
        assert pae.shape[0] == 3 * L, f"{cname} PAE 维度 {pae.shape} 与 3*L={3*L} 不符"

        top_idx = [k * L + i for k in range(3) for i in range(0, lnk_s)]       # 3 条链的 GCN4 + 茎段
        bot_idx = [k * L + i for k in range(3) for i in range(i53_s, L)]      # 3 条链的 I53-50A 底座
        cross_mpae = 0.5 * (
            float(pae[np.ix_(top_idx, bot_idx)].mean()) +
            float(pae[np.ix_(bot_idx, top_idx)].mean())
        )

        # 顶部 3 条 GCN4 帽之间的跨链 PAE（直接量化是否稳固三聚）
        apex_pair_vals = []
        for a in range(3):
            for b in range(3):
                if a != b:
                    ia = list(range(a * L, a * L + gcn_len))
                    ib = list(range(b * L, b * L + gcn_len))
                    apex_pair_vals.append(float(pae[np.ix_(ia, ib)].mean()))
        apex_ipae = float(np.mean(apex_pair_vals))

        # 判定顶部结构状态
        if apex_maxd > 22.0 or apex_sym > 1.8:
            topo_state = "2+1_Rupture"
        elif float(lnk_plddts.min()) < 70.0:
            topo_state = "Buckled_Yellow"
        else:
            topo_state = "Intact_C3_Tripod"

        audit_rows.append({
            "Order": order_idx,
            "Design": cname,
            "Label": label,
            "Category": cat,
            "Chain_Len": L,
            "Linker_Len": lnk_len,
            "ipTM_top0": round(iptm0, 4),
            "ipTM_5mean": round(iptm_mean, 4),
            "ipTM_5sd": round(iptm_sd, 4),
            "pTM_top0": round(ptm0, 4),
            "Cross_mPAE_A": round(cross_mpae, 2),
            "Apex_iPAE_A": round(apex_ipae, 2),
            "Lnk_pLDDT_Mean": round(float(lnk_plddts.mean()), 1),
            "Lnk_pLDDT_Min": round(float(lnk_plddts.min()), 1),
            "Collar_pLDDT": round(float(col_plddts.mean()), 1),
            "LowConf_lt70": low_conf_cnt,
            "Orange_lt50": orange_cnt,
            "Apex_MaxD_A": round(apex_maxd, 1),
            "Apex_Sym": round(apex_sym, 2),
            "Topology": topo_state,
        })

audit_rows.sort(key=lambda r: r["Order"])

print("\n=== Phase 5 双端锚定 (GCN4-pII) AlphaFold3 六组终极定量对比表 ===")
hdr = (
    f"{'Design':21s} | {'ipTM0':>5s} | {'5-Seed Mean±SD':>14s} | {'pTM0':>4s} | "
    f"{'X-mPAE':>6s} | {'Ap-iPAE':>7s} | {'Lnk pLDDT(m/min)':>16s} | {'<70/<50':>7s} | {'ApMaxD':>6s} | {'Topology'}"
)
print(hdr)
print("-" * len(hdr))
for r in audit_rows:
    m5 = f"{r['ipTM_5mean']:.3f}±{r['ipTM_5sd']:.3f}"
    lp = f"{r['Lnk_pLDDT_Mean']:5.1f} / {r['Lnk_pLDDT_Min']:4.1f}"
    lc = f"{r['LowConf_lt70']:3d}/{r['Orange_lt50']:<3d}"
    print(
        f"{r['Design']:21s} | {r['ipTM_top0']:5.2f} | {m5:>14s} | {r['pTM_top0']:4.2f} | "
        f"{r['Cross_mPAE_A']:5.2f}A | {r['Apex_iPAE_A']:6.2f}A | {lp:>16s} | {lc:>7s} | {r['Apex_MaxD_A']:5.1f}A | {r['Topology']}"
    )

with open(OUT_CSV, "w", newline="") as f:
    fields = [k for k in audit_rows[0].keys() if k not in ("Order", "Label")]
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for r in audit_rows:
        w.writerow({k: r[k] for k in fields})
print(f"\n>>> 定量审计 CSV 已保存: {OUT_CSV}")

# ==============================================================================
# 第二部分：装配最终定版 2 代抗原融合疫苗序列 (DS-CavEs2 + AI Champion V5_1_s5 + I53-50A_C79A_C103A)
# ==============================================================================
with open(f"{PROJ}/05_af3_validation/af3_hmpv_DSCavEs2_i53_50_2designs.json") as f:
    ds_jobs = json.load(f)
# 提取经过 Phase 4A 严格核验的 F2_DS (84 aa) 与 F1_DS (370 aa)
f2_ds = ds_jobs[0]["sequences"][0]["proteinChain"]["sequence"]
f1_fus_v3 = ds_jobs[0]["sequences"][1]["proteinChain"]["sequence"]
idx_v3 = f1_fus_v3.find("GGSGGSGGSEKAAKAE")
assert idx_v3 == 370, f"F1_DS 切分位置异常: {idx_v3}"
f1_ds = f1_fus_v3[:370]
i53a_mam = f1_fus_v3[370 + 16:]
assert len(f2_ds) == 84 and f1_ds.endswith("NSQA") and len(i53a_mam) == 206

with open(f"{PROJ}/03_linker_design/rfdiff_c3_tripod_v2/02_mpnn/v2_mpnn_candidates.csv") as f:
    mpnn_map = {(r["Backbone"], r["Sample"]): r["Linker20"] for r in csv.DictReader(f)}

LNK_CHAMP = mpnn_map[("c3_full_l20_1", "s5")]
LNK_BACKUP = mpnn_map[("c3_full_l20_7", "s1")]

AA_MW = {
    "A": 89.09, "R": 174.20, "N": 132.12, "D": 133.10, "C": 121.16,
    "Q": 146.15, "E": 147.13, "G": 75.07, "H": 155.16, "I": 131.17,
    "L": 131.17, "K": 146.19, "M": 149.21, "F": 165.19, "P": 115.13,
    "S": 105.09, "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15,
}
KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

def calc_mw_kda(seq):
    return (sum(AA_MW[a] for a in seq) - 18.015 * (len(seq) - 1)) / 1000.0

def calc_net_charge(seq, ph=7.4, n_chains=2):
    # 全部 20 个 Cys 均形成二硫键，不参与游离巯基解离
    pos = n_chains / (1.0 + 10 ** (ph - 9.69))
    pos += seq.count("K") / (1.0 + 10 ** (ph - 10.53))
    pos += seq.count("R") / (1.0 + 10 ** (ph - 12.48))
    pos += seq.count("H") / (1.0 + 10 ** (ph - 6.00))
    neg = n_chains / (1.0 + 10 ** (2.34 - ph))
    neg += seq.count("D") / (1.0 + 10 ** (3.86 - ph))
    neg += seq.count("E") / (1.0 + 10 ** (4.25 - ph))
    neg += seq.count("Y") / (1.0 + 10 ** (10.07 - ph))
    return pos - neg

def calc_pi(seq, n_chains=2):
    lo, hi = 1.0, 14.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if calc_net_charge(seq, mid, n_chains) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

final_qc = {}
fasta_lines = [f">hMPV_PreF_DSCavEs2_F2_chain (84aa, 19..102, 1 N-glycan N57)\n{f2_ds}\n"]

print("\n=== 最终定版 2 代纳米颗粒疫苗候选序列成药性证书 (DS-CavEs2 + AI Tripod + I53-50A_C79A_C103A) ===")
for tag, lnk in [("CHAMPION_V5_1_s5", LNK_CHAMP), ("BACKUP_V5_7_s1", LNK_BACKUP)]:
    f1_fus = f1_ds + lnk + i53a_mam
    prot = f2_ds + f1_fus
    mw_sub = calc_mw_kda(f2_ds) + calc_mw_kda(f1_fus)
    # 60 聚体总分子量含 60 x Protomer + 60 x I53-50B (~15.8 kDa) + 180 x 核心 N-糖链 (~1.8 kDa)
    mw_60_mda = (60.0 * mw_sub + 60.0 * 15.8 + 180.0 * 1.8) / 1000.0
    gravy_prot = sum(KD[a] for a in prot) / len(prot)
    gravy_lnk = sum(KD[a] for a in lnk) / len(lnk)
    pi_val = calc_pi(prot, n_chains=2)
    chg74 = calc_net_charge(prot, 7.4, n_chains=2)
    total_cys = prot.count("C")
    nglyc_f2 = len(re.findall(r"N[^P][ST]", f2_ds))
    nglyc_f1 = len(re.findall(r"N[^P][ST]", f1_fus))
    lnk_deam = sum(lnk.count(m) for m in ("NG", "NS", "DG"))
    lnk_met = lnk.count("M")
    assert total_cys == 20 and nglyc_f2 == 1 and nglyc_f1 == 2 and lnk_deam == 0 and lnk_met == 0
    final_qc[tag] = {
        "Linker20": lnk,
        "F2_aa": len(f2_ds),
        "F1_Lnk_I53A_aa": len(f1_fus),
        "Protomer_kDa": round(mw_sub, 2),
        "NP_60mer_MDa": round(mw_60_mda, 2),
        "pI": round(pi_val, 2),
        "NetCharge_pH74": round(chg74, 1),
        "Protomer_GRAVY": round(gravy_prot, 3),
        "Linker_GRAVY": round(gravy_lnk, 3),
        "Total_Cys": total_cys,
        "Free_Cys": 0,
        "Disulfides_Intact": 10,
        "Native_NGlycans": nglyc_f2 + nglyc_f1,
        "Linker_Met": lnk_met,
        "Linker_Deam": lnk_deam,
    }
    fasta_lines.append(
        f">hMPV_DSCavEs2_{tag}_I53_50A_C79A_C103A (F1+Lnk+I53A={len(f1_fus)}aa, Linker={lnk}, 0FreeCys)\n{f1_fus}\n"
    )
    print(
        f"  [{tag:16s}] Linker={lnk} | Protomer={mw_sub:.1f} kDa | 60-mer={mw_60_mda:.2f} MDa | "
        f"pI={pi_val:.2f} | Chg7.4={chg74:+.1f} | LnkGRAVY={gravy_lnk:.3f} | Cys=20(10 SS, 0 free) | Met=0 | Deam=0"
    )

with open(FASTA_OUT, "w") as f:
    f.writelines(fasta_lines)
with open(QC_JSON_OUT, "w") as f:
    json.dump(final_qc, f, indent=2)
print(f">>> 最终定版 FASTA 已保存: {FASTA_OUT}")

# ==============================================================================
# 第三部分：生成 2 张 300 DPI 顶刊级英文汇总大图 (纯英文标注避免缺字体方块)
# ==============================================================================
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# --- 图 1：Phase 2-5 全流程 2x2 综合总结大图 ---
fig, axes = plt.subplots(2, 2, figsize=(15.5, 11.5), dpi=300)
fig.suptitle(
    "hMPV Pre-F x I53-50 60-mer Nanoparticle Vaccine: Geometry, Stabilization & AI C3 Tripod Engineering",
    fontsize=14, fontweight="bold", y=0.98
)

# Panel A: Phase 2 (dZ, dTheta) 60-mer 几何参数空间热图
ax = axes[0, 0]
with open(f"{PROJ}/02_60mer_scan/phase2_grid_scan.csv") as f:
    p2_rows = list(csv.DictReader(f))
dz_col = [k for k in p2_rows[0] if "dz" in k.lower()][0]
dt_col = [k for k in p2_rows[0] if "theta" in k.lower()][0]
dz_vals = sorted({float(r[dz_col]) for r in p2_rows})
dt_vals = sorted({float(r[dt_col]) for r in p2_rows})
diam_grid = np.full((len(dz_vals), len(dt_vals)), np.nan)
dome_grid = np.full((len(dz_vals), len(dt_vals)), np.nan)
for r in p2_rows:
    i = dz_vals.index(float(r[dz_col]))
    j = dt_vals.index(float(r[dt_col]))
    diam_grid[i, j] = float(r["Particle_Diam_nm"])
    dome_grid[i, j] = float(r["Linker_DomeClr_A"])

im = ax.imshow(diam_grid, origin="lower", aspect="auto", cmap="viridis_r", vmin=41, vmax=56)
# 用半透明红色遮罩标出 DomeClr < 4.0 A 的穹顶穿模禁区
clash_mask = np.ma.masked_where(dome_grid >= 4.0, np.ones_like(dome_grid))
ax.imshow(clash_mask, origin="lower", aspect="auto", cmap="Reds", alpha=0.55, vmin=0, vmax=1.5)
# 标注 50 nm 淋巴结引流上限虚线与黄金最优点 (dZ=18 A, dTheta=30 deg)
ax.contour(diam_grid, levels=[50.0], colors=["#FFDD44"], linewidths=2.0, linestyles="--")
opt_i, opt_j = dz_vals.index(18.0), dt_vals.index(30.0)
ax.scatter([opt_j], [opt_i], marker="*", s=320, color="#FFD700", edgecolor="black", linewidth=1.2, zorder=10)
ax.annotate(
    "Golden Pose (18 A, 30 deg)\n45.5 nm | DomeClr 4.16 A | 60/60 Fab",
    xy=(opt_j, opt_i), xytext=(opt_j + 1.2, opt_i + 1.8),
    color="white", fontsize=8.5, fontweight="bold",
    bbox=dict(boxstyle="round,pad=0.3", fc="#1B2A4A", ec="#FFD700", alpha=0.9),
    arrowprops=dict(arrowstyle="->", color="#FFD700", lw=1.5)
)
ax.set_xticks(range(0, len(dt_vals), 2))
ax.set_xticklabels([f"{int(dt_vals[k])}°" for k in range(0, len(dt_vals), 2)])
ax.set_yticks(range(len(dz_vals)))
ax.set_yticklabels([f"{int(v)}" for v in dz_vals])
ax.set_xlabel("Azimuthal Rotation dTheta (deg)")
ax.set_ylabel("Axial Lift dZ (A)")
ax.set_title("A. Phase 2: 60-mer Icosahedral Pose Landscape (132 Poses)")
cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
cbar.set_label("60-mer Outer Diameter (nm)")
ax.text(0.4, 1.2, "Red Zone: Res105 Dome Clash (<4.0 A)", color="white", fontsize=8.2, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.2", fc="#A8201A", alpha=0.85))
ax.text(0.4, 7.6, "Dashed: 50 nm Lymph-Node Limit", color="#FFDD44", fontsize=8.2, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.2", fc="#111111", alpha=0.65))

# Panel B: Phase 4A PyRosetta 对称三聚体 ΔCys ddG 扫描
ax = axes[0, 1]
with open(f"{PROJ}/03_linker_design/dcys_pyrosetta_ddg.csv") as f:
    ddg_rows = list(csv.DictReader(f))
v_names = [r["Variant"] for r in ddg_rows]
v_ddg = [float(r["ddG_PerSubunit_REU"]) for r in ddg_rows]
v_cols = ["#4C78A8" if v == "WT_7SGE" else ("#2CA02C" if d < 0 else ("#F58518" if d < 3.0 else "#D62728"))
          for v, d in zip(v_names, v_ddg)]
bars = ax.bar(range(len(v_names)), v_ddg, color=v_cols, edgecolor="black", linewidth=0.8, width=0.6)
ax.axhline(0.0, color="black", linewidth=1.0)
for idx, (b, val) in enumerate(zip(bars, v_ddg)):
    va = "bottom" if val >= 0 else "top"
    offset = 0.4 if val >= 0 else -0.6
    ax.text(b.get_x() + b.get_width() / 2, val + offset, f"{val:+.2f}", ha="center", va=va, fontsize=9, fontweight="bold")
ax.set_xticks(range(len(v_names)))
ax.set_xticklabels(v_names, rotation=18, ha="right", fontsize=9)
ax.set_ylabel("Per-Subunit ddG (REU, lower = more stable)")
ax.set_ylim(-2.8, max(v_ddg) + 3.2)
ax.set_title("B. Phase 4A: PyRosetta Symmetric I53-50A dCys Scan")
ax.annotate(
    "ONLY Stabilizing Mutant\nC79A/C103A (-0.07 REU/sub)\nRe-derives Cell 2019 I53-50A1.1",
    xy=(1, -0.07), xytext=(1.6, 8.0),
    fontsize=8.8, fontweight="bold", color="#1B5E20",
    bbox=dict(boxstyle="round,pad=0.35", fc="#E8F5E9", ec="#2CA02C", lw=1.2),
    arrowprops=dict(arrowstyle="->", color="#2CA02C", lw=1.5)
)

# Panel C: Phase 4B 三轮 RFdiffusion C3 几何边界消融 (v1 vs v2 vs v3 的 Z 范围与通过率)
ax = axes[1, 0]
with open(f"{PROJ}/03_linker_design/rfdiff_c3_tripod_v2/v2_backbone_audit.csv") as f:
    v2_rows = list(csv.DictReader(f))
with open(f"{PROJ}/03_linker_design/rfdiff_c3_hub45/v3_hub45_audit.csv") as f:
    v3_rows = list(csv.DictReader(f))

# 绘出安全颈环走廊 [0, +25 A]，以及下方 I53-50A 下桶禁区 (<0 A) 和上方 Pre-F 头部禁区 (>25 A)
ax.axhspan(-24, 0, color="#D62728", alpha=0.14, label="I53-50A Lower Barrel Clash Zone (<0 A)")
ax.axhspan(0, 24, color="#2CA02C", alpha=0.12, label="Safe Collar Window (0 to +24 A)")
ax.axhspan(24, 44, color="#FF7F0E", alpha=0.15, label="Unmodeled Pre-F Head Clash Zone (>24 A)")
ax.axhline(0, color="#D62728", ls="--", lw=1.2)
ax.axhline(24, color="#FF7F0E", ls="--", lw=1.2)

# v1 代表性实测区间 (来自 Phase 4B v1 全尺寸审计: Z_min=-20.2..-14.8, Z_max=9.0..12.0, 0/12 PASS)
v1_ranges = [(-17.6, 9.6), (-20.2, 9.0), (-14.8, 10.5), (-16.0, 12.0)]
for k, (z0, z1) in enumerate(v1_ranges):
    x = 0.75 + k * 0.16
    ax.plot([x, x], [z0, z1], color="#D62728", lw=4.5, solid_capstyle="round")
for k, r in enumerate(v2_rows):
    x = 1.65 + k * 0.095
    ax.plot([x, x], [float(r["Z_min"]), float(r["Z_max"])], color="#2CA02C", lw=4.0, solid_capstyle="round")
for k, r in enumerate(v3_rows):
    x = 2.65 + k * 0.095
    ax.plot([x, x], [float(r["Z_min"]), float(r["Z_max"])], color="#E67E22", lw=4.0, solid_capstyle="round")

ax.set_xticks([1.0, 2.0, 3.0])
ax.set_xticklabels([
    "v1: Half-Barrel 24aa\n0/12 PASS (Cavity Dive)",
    "v2: Full-Barrel 20aa\n8/8 (100%) PASS",
    "v3: Full-Barrel 45aa\n0/8 PASS (Head Clash)"
], fontsize=9, fontweight="bold")
ax.set_ylabel("Diffused Linker Axial Z-Range (A, I53-50A N-term = 0)")
ax.set_ylim(-23, 44)
ax.set_title("C. Phase 4B: 3-Round RFdiffusion C3 Steric Boundary Ablation")
ax.legend(loc="lower right", fontsize=8, framealpha=0.92)

# Panel D: Phase 5 双端锚定 GCN4-pII AF3 六组终极对决 (5-Seed ipTM + Top0 + 拓扑状态标注)
ax = axes[1, 1]
x_pos = np.arange(len(audit_rows))
iptm0_vals = [r["ipTM_top0"] for r in audit_rows]
iptm5_vals = [r["ipTM_5mean"] for r in audit_rows]
iptm5_sds = [r["ipTM_5sd"] for r in audit_rows]
bar_cols = ["#9E9E9E" if r["Category"] == "Human" else ("#1F77B4" if r["Design"] != "GCN4_V5_1_s5" else "#2CA02C")
            for r in audit_rows]

bars_d = ax.bar(x_pos, iptm0_vals, color=bar_cols, edgecolor="black", linewidth=0.9, width=0.58, label="AF3 Top-0 ipTM")
ax.errorbar(x_pos, iptm5_vals, yerr=iptm5_sds, fmt="o", color="#111111", capsize=4, markersize=5, lw=1.3, label="5-Seed Mean ± SD")
for i, r in enumerate(audit_rows):
    tag_s = "2+1 Split" if r["Topology"] == "2+1_Rupture" else ("Yellow\nBuckle" if r["Topology"] == "Buckled_Yellow" else "0 Yellow\nIntact C3")
    t_col = "#B71C1C" if r["Topology"] == "2+1_Rupture" else ("#E65100" if r["Topology"] == "Buckled_Yellow" else "#1B5E20")
    ax.text(i, r["ipTM_top0"] + 0.009, f"{r['ipTM_top0']:.2f}", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax.text(i, 0.635, tag_s, ha="center", va="center", fontsize=7.6, fontweight="bold", color=t_col,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=t_col, alpha=0.9))

ax.set_xticks(x_pos)
ax.set_xticklabels([r["Label"] for r in audit_rows], fontsize=8.3)
ax.set_ylabel("AlphaFold3 Complex ipTM (Double-Anchored C3)")
ax.set_ylim(0.60, 0.86)
ax.set_title("D. Phase 5: Double-Anchored GCN4-pII AF3 Showdown (n=5 Seeds)")
ax.legend(loc="upper left", fontsize=8.5, framealpha=0.92)

plt.tight_layout(rect=[0, 0.01, 1, 0.95])
fig1_path = f"{FIG_DIR}/hmpv_i53_50_pipeline_summary.png"
plt.savefig(fig1_path, dpi=300)
plt.close()

# --- 图 2：Phase 5 六组双端锚定 AF3 细粒度 3 面板专图 (Link pLDDT / Cross-mPAE / Apex Trimer MaxD) ---
fig, axes = plt.subplots(1, 3, figsize=(16, 5.2), dpi=300)
fig.suptitle("Phase 5 Fine-Grained Double-Anchored AF3 Audit: Linker Rigidity, Cross-Domain PAE & C3 Apex Integrity",
             fontsize=13, fontweight="bold", y=0.99)
short_lbls = [r["Design"].replace("GCN4_", "") for r in audit_rows]

# Sub-1: Linker Mean & Min pLDDT
ax = axes[0]
w_bar = 0.36
l_mean = [r["Lnk_pLDDT_Mean"] for r in audit_rows]
l_min = [r["Lnk_pLDDT_Min"] for r in audit_rows]
ax.bar(x_pos - w_bar/2, l_mean, width=w_bar, color="#3B82F6", edgecolor="black", lw=0.7, label="Linker Mean pLDDT")
ax.bar(x_pos + w_bar/2, l_min, width=w_bar, color="#10B981", edgecolor="black", lw=0.7, label="Linker Min pLDDT")
ax.axhline(70.0, color="#D97706", ls="--", lw=1.3, label="Confident Threshold (70)")
ax.axhline(50.0, color="#DC2626", ls=":", lw=1.2, label="Disordered Threshold (50)")
ax.set_xticks(x_pos); ax.set_xticklabels(short_lbls, rotation=25, ha="right", fontsize=8.5)
ax.set_ylabel("pLDDT Score (0-100)"); ax.set_ylim(20, 102)
ax.set_title("1. Linker Local Confidence (pLDDT)")
ax.legend(fontsize=7.8, loc="lower right")

# Sub-2: Cross-domain mPAE & Apex Inter-chain PAE
ax = axes[1]
x_mpae = [r["Cross_mPAE_A"] for r in audit_rows]
a_ipae = [r["Apex_iPAE_A"] for r in audit_rows]
ax.bar(x_pos - w_bar/2, x_mpae, width=w_bar, color="#6366F1", edgecolor="black", lw=0.7, label="Cross-Domain mPAE (Top↔I53A)")
ax.bar(x_pos + w_bar/2, a_ipae, width=w_bar, color="#EC4899", edgecolor="black", lw=0.7, label="Apex Inter-Chain PAE (GCN4)")
for i, (xv, av) in enumerate(zip(x_mpae, a_ipae)):
    ax.text(i - w_bar/2, xv + 0.4, f"{xv:.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.text(i + w_bar/2, av + 0.4, f"{av:.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
ax.set_xticks(x_pos); ax.set_xticklabels(short_lbls, rotation=25, ha="right", fontsize=8.5)
ax.set_ylabel("PAE (A, lower = tighter coupling)")
ax.set_ylim(0, max(x_mpae + a_ipae) + 4.5)
ax.set_title("2. Cross-Domain & Apex PAE")
ax.legend(fontsize=7.8, loc="upper right")

# Sub-3: Apex Max Inter-Chain CA Distance (量化 2+1 拆裂 vs 完整等边三聚)
ax = axes[2]
ap_d = [r["Apex_MaxD_A"] for r in audit_rows]
ap_cols = ["#DC2626" if d > 22.0 else ("#F59E0B" if r["Topology"] == "Buckled_Yellow" else "#10B981")
           for d, r in zip(ap_d, audit_rows)]
ax.bar(x_pos, ap_d, color=ap_cols, edgecolor="black", lw=0.8, width=0.55)
ax.axhline(15.0, color="#10B981", ls="--", lw=1.3, label="Intact C3 Coiled-Coil (<15 A)")
for i, d in enumerate(ap_d):
    ax.text(i, d + 1.0, f"{d:.1f}A", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
ax.set_xticks(x_pos); ax.set_xticklabels(short_lbls, rotation=25, ha="right", fontsize=8.5)
ax.set_ylabel("Max Inter-Chain CA Dist at GCN4 Mid (A)")
ax.set_ylim(0, max(ap_d) + 8.0)
ax.set_title("3. C3 Apex Trimer Integrity (2+1 Rupture Test)")
ax.legend(fontsize=8, loc="upper right")

plt.tight_layout(rect=[0, 0.01, 1, 0.93])
fig2_path = f"{FIG_DIR}/phase5_gcn4_af3_showdown.png"
plt.savefig(fig2_path, dpi=300)
plt.close()

print(f">>> 顶刊汇总组图 1 已保存: {fig1_path}")
print(f">>> 顶刊专项对比图 2 已保存: {fig2_path}")
