import csv
import glob
import itertools
import math
import os
import re
import sys
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.vectors import calc_dihedral

# 路径配置：读取 Phase 4B v2 输入锚点、Phase 2 最优全尺寸复合物与扩散输出的骨架
PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
V2_DIR = f"{PROJ}/03_linker_design/rfdiff_c3_tripod_v2"
REF_PDB = f"{V2_DIR}/junction_c3_fullI53A.pdb"
OPT_PDB = f"{PROJ}/02_60mer_scan/PreF_on_I53_50A_optimal.pdb"
OUT_CSV = f"{V2_DIR}/v2_backbone_audit.csv"

parser = PDBParser(QUIET=True)

# 1. 读取 Z 轴对齐的 C3 输入参考结构（每亚基 20 aa 茎段 + 206 aa 完整 I53-50A = 226 aa，共 678 aa）
st_ref = parser.get_structure("ref", REF_PDB)
ref_ca = [r["CA"] for ch in st_ref[0] for r in ch if r.id[0] == " " and "CA" in r]
if len(ref_ca) != 678:
    print(f"[异常] 参考结构固定残基数={len(ref_ca)}，预期为 678 (226x3)")
    sys.exit(1)
ref_chunks = [ref_ca[k * 226 : (k + 1) * 226] for k in range(3)]

# 2. 将 Phase 2 完整全尺寸结构（含未进入扩散的上部主体 19..452）精确叠合到同一 C3 坐标系
#    通过枚举 3 个亚基的全部 6 种排列，自动消除链顺序差异，确保叠合误差 < 0.05 A
st_opt = parser.get_structure("opt", OPT_PDB)
m_opt = st_opt[0]
opt_units = []
for c_top, c_bot in [("A", "D"), ("B", "E"), ("C", "F")]:
    u_ca = [m_opt[c_top][i]["CA"] for i in range(453, 473)] + [m_opt[c_bot][i]["CA"] for i in range(1, 207)]
    opt_units.append(u_ca)

best_opt_rmsd = 999.0
best_opt_sup = None
for perm in itertools.permutations([0, 1, 2]):
    mov_opt = [a for idx in perm for a in opt_units[idx]]
    sup = Superimposer()
    sup.set_atoms(ref_ca, mov_opt)
    if sup.rms < best_opt_rmsd:
        best_opt_rmsd = sup.rms
        best_opt_sup = sup

# 将最优刚体变换应用到完整结构，并提取未参与扩散的上部主体 (19..452) 全部 Cα 坐标
best_opt_sup.apply(list(st_opt.get_atoms()))
head_xyz = np.array([
    r["CA"].coord
    for c in ("A", "B", "C")
    for r in m_opt[c]
    if r.id[0] == " " and r.id[1] <= 452 and "CA" in r
])
print(f"[校准] 完整上部主体贴回参考坐标系 RMSD = {best_opt_rmsd:.4f} A | 上部主体核查残基数 = {len(head_xyz)}")

# 3. 收集所有已生成的 v2 扩散骨架，按编号自然排序
pdb_files = glob.glob(f"{V2_DIR}/01_backbones/c3_full_l20_*.pdb")
pdb_files.sort(key=lambda p: int(re.search(r"_(\d+)\.pdb$", p).group(1)) if re.search(r"_(\d+)\.pdb$", p) else 999)

if not pdb_files:
    print("[提示] 01_backbones/ 下暂未发现已生成的骨架，可能仍在运行第一条，请稍后复查。")
    sys.exit(0)

def calc_helix_pct(chain_res, start_idx=20, end_idx=40):
    """利用主链 N-CA-C 原子计算接头区 Ramachandran (phi, psi) 处于 alpha-螺旋区的比例"""
    helical = 0
    total = end_idx - start_idx
    for i in range(start_idx, end_idx):
        r_prev, r_cur, r_next = chain_res[i - 1], chain_res[i], chain_res[i + 1]
        if all(a in r_cur for a in ("N", "CA", "C")) and "C" in r_prev and "N" in r_next:
            phi = math.degrees(calc_dihedral(
                r_prev["C"].get_vector(), r_cur["N"].get_vector(),
                r_cur["CA"].get_vector(), r_cur["C"].get_vector()
            ))
            psi = math.degrees(calc_dihedral(
                r_cur["N"].get_vector(), r_cur["CA"].get_vector(),
                r_cur["C"].get_vector(), r_next["N"].get_vector()
            ))
            # 标准右手 alpha-螺旋 Ramachandran 允许区间
            if -100.0 <= phi <= -30.0 and -70.0 <= psi <= -10.0:
                helical += 1
    return 100.0 * helical / total

rows = []
for fp in pdb_files:
    name = os.path.basename(fp).replace(".pdb", "")
    st = parser.get_structure(name, fp)
    all_res = [r for ch in st[0] for r in ch if r.id[0] == " " and "CA" in r]
    if len(all_res) != 738:
        print(f"[跳过] {name}: 残基数={len(all_res)} (预期 738)")
        continue

    # 按每亚基 246 aa 切分：0..19 固定茎段 | 20..39 AI扩散接头 | 40..245 完整 I53-50A
    sub_res = [all_res[k * 246 : (k + 1) * 246] for k in range(3)]
    sub_fixed_ca = [
        [r["CA"] for r in sub_res[k][0:20]] + [r["CA"] for r in sub_res[k][40:246]]
        for k in range(3)
    ]

    # 尝试 3 种 C3 循环移位，将当前扩散骨架精确对齐到参考坐标系
    best_rms = 999.0
    best_sup = None
    for shift in range(3):
        mov_ca = [a for k in range(3) for a in sub_fixed_ca[(k + shift) % 3]]
        sup = Superimposer()
        sup.set_atoms(ref_ca, mov_ca)
        if sup.rms < best_rms:
            best_rms = sup.rms
            best_sup = sup
    best_sup.apply(list(st.get_atoms()))

    # 提取 3 条接头坐标（全部 20 aa 与剔除首尾共价 2 aa 后的内部 16 aa）以及完整 I53-50A 坐标
    lnk_full = [np.array([r["CA"].coord for r in sub_res[k][20:40]]) for k in range(3)]
    lnk_mid = [x[2:-2] for x in lnk_full]
    i53_all = np.vstack([np.array([r["CA"].coord for r in sub_res[k][40:246]]) for k in range(3)])

    # 计算螺旋比例（取 3 条对称链均值，检验 C3 一致性）
    helix_pct = float(np.mean([calc_helix_pct(sub_res[k], 20, 40) for k in range(3)]))

    # 计算接头 Z 轴高度范围（判断是否高于 I53-50A 桶体，避免钻入下桶腔）
    all_lnk_xyz = np.vstack(lnk_full)
    z_min, z_max = float(all_lnk_xyz[:, 2].min()), float(all_lnk_xyz[:, 2].max())

    # 核查碰撞：1) 接头内部 16 aa vs 完整 I53-50A (618 aa)；2) 接头内部 16 aa vs 上部完整主体 (19..452)
    all_mid = np.vstack(lnk_mid)
    d_i53 = np.linalg.norm(all_mid[:, None, :] - i53_all[None, :, :], axis=-1)
    i53_min = float(d_i53.min())
    i53_cl = int((d_i53 < 3.8).any(axis=1).sum())

    d_head = np.linalg.norm(all_mid[:, None, :] - head_xyz[None, :, :], axis=-1)
    head_min = float(d_head.min())
    head_cl = int((d_head < 3.8).any(axis=1).sum())

    # 统计三脚架互锁接触 (L-L) 与贴靠 I53-50A 支撑接触 (L-I53)，距离窗口 Cα 4.5-8.5 A
    other_lnk = np.vstack([lnk_full[1], lnk_full[2]])
    d_ll = np.linalg.norm(lnk_full[0][:, None, :] - other_lnk[None, :, :], axis=-1)
    con_ll = int(((d_ll >= 4.5) & (d_ll <= 8.5)).sum())

    d_li_0 = np.linalg.norm(lnk_mid[0][:, None, :] - i53_all[None, :, :], axis=-1)
    con_li = int(((d_li_0 >= 4.5) & (d_li_0 <= 8.5)).sum())

    # 综合打分与分级状态
    ok = (best_rms <= 1.5 and i53_cl == 0 and head_cl == 0)
    score = (helix_pct * 1.2 + con_ll * 1.5 + con_li * 0.6 - best_rms * 20.0) if ok else -999.0
    if ok and helix_pct >= 45.0:
        status = "PASS(刚性三脚架)"
    elif ok:
        status = "PASS(混合/偏柔)"
    else:
        status = "FAIL(碰撞/偏移)"

    rows.append({
        "Design": name,
        "MotifRMSD": round(best_rms, 3),
        "Helix_pct": round(helix_pct, 1),
        "Z_min": round(z_min, 1),
        "Z_max": round(z_max, 1),
        "I53_Min": round(i53_min, 2),
        "I53_Cl": i53_cl,
        "Head_Min": round(head_min, 2),
        "Head_Cl": head_cl,
        "Con_LL": con_ll,
        "Con_LI53": con_li,
        "Score": round(score, 1),
        "Status": status,
    })

rows.sort(key=lambda r: r["Score"], reverse=True)

print("\n=== Phase 4B v2 (完整 206aa I53-50A 桶体) C3 接头骨架全尺寸审计表 ===")
hdr = f"{'Design':15s} | {'RMSD':>5s} | {'Helix%':>6s} | {'Z_range(A)':>13s} | {'I53Min/Cl':>10s} | {'HdMin/Cl':>9s} | {'Con(LL/LI)':>10s} | {'Status'}"
print(hdr)
print("-" * len(hdr))
for r in rows:
    z_str = f"[{r['Z_min']:5.1f},{r['Z_max']:5.1f}]"
    i_str = f"{r['I53_Min']:4.2f}/{r['I53_Cl']:<3d}"
    h_str = f"{r['Head_Min']:4.2f}/{r['Head_Cl']:<2d}"
    c_str = f"{r['Con_LL']:3d} / {r['Con_LI53']:<3d}"
    print(f"{r['Design']:15s} | {r['MotifRMSD']:5.2f} | {r['Helix_pct']:5.1f}% | {z_str:>13s} | {i_str:>10s} | {h_str:>9s} | {c_str:>10s} | {r['Status']}")

with open(OUT_CSV, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

n_pass = sum(1 for r in rows if r["Status"].startswith("PASS"))
print(f"\n>>> 审计汇总: 共核查 {len(rows)} 条，零碰撞通过 {n_pass}/{len(rows)} 条 | CSV 已保存: {OUT_CSV}")
