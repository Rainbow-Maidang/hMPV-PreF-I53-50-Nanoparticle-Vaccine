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

PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
V2_DIR = f"{PROJ}/03_linker_design/rfdiff_c3_tripod_v2"
V3_DIR = f"{PROJ}/03_linker_design/rfdiff_c3_hub45"
REF_PDB = f"{V2_DIR}/junction_c3_fullI53A.pdb"
OPT_PDB = f"{PROJ}/02_60mer_scan/PreF_on_I53_50A_optimal.pdb"
OUT_CSV = f"{V3_DIR}/v3_hub45_audit.csv"

parser = PDBParser(QUIET=True)

# 1. 读取 C3 对齐参考坐标（每亚基 20 aa 茎段 + 206 aa 完整 I53-50A = 226 aa，共 678 aa）
st_ref = parser.get_structure("ref", REF_PDB)
ref_ca = [r["CA"] for ch in st_ref[0] for r in ch if r.id[0] == " " and "CA" in r]
assert len(ref_ca) == 678, f"参考固定残基数异常: {len(ref_ca)}"

# 2. 将未进入扩散的上部完整主体 (19..452) 精确贴回同一 C3 坐标系，核查 45 aa 扩域后是否向上顶撞
st_opt = parser.get_structure("opt", OPT_PDB)
m_opt = st_opt[0]
opt_units = [
    [m_opt[ct][i]["CA"] for i in range(453, 473)] + [m_opt[cb][i]["CA"] for i in range(1, 207)]
    for ct, cb in [("A", "D"), ("B", "E"), ("C", "F")]
]
best_opt_rms, best_opt_sup = 999.0, None
for perm in itertools.permutations([0, 1, 2]):
    mov_opt = [a for idx in perm for a in opt_units[idx]]
    sup = Superimposer()
    sup.set_atoms(ref_ca, mov_opt)
    if sup.rms < best_opt_rms:
        best_opt_rms, best_opt_sup = sup.rms, sup
best_opt_sup.apply(list(st_opt.get_atoms()))
head_xyz = np.array([
    r["CA"].coord
    for c in ("A", "B", "C")
    for r in m_opt[c]
    if r.id[0] == " " and r.id[1] <= 452 and "CA" in r
])
print(f"[校准] 完整上部主体贴回参考系 RMSD = {best_opt_rms:.4f} A | 核查上部残基数 = {len(head_xyz)}")

# 3. 收集所有 45 aa 扩散骨架 (c3_hub45_0..7.pdb)
pdb_files = glob.glob(f"{V3_DIR}/01_backbones/c3_hub45_*.pdb")
pdb_files.sort(key=lambda p: int(re.search(r"_(\d+)\.pdb$", p).group(1)) if re.search(r"_(\d+)\.pdb$", p) else 999)
if not pdb_files:
    print("[提示] 01_backbones/ 下暂无已完成骨架，可能仍在运行，请稍后复查。")
    sys.exit(0)

def calc_helix_pct(chain_res, start_idx=20, end_idx=65):
    """用主链 Ramachandran (phi, psi) 二面角严格统计 45 aa 适配域中的 alpha-螺旋比例"""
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
            if -100.0 <= phi <= -30.0 and -70.0 <= psi <= -10.0:
                helical += 1
    return 100.0 * helical / total

rows = []
for fp in pdb_files:
    name = os.path.basename(fp).replace(".pdb", "")
    st = parser.get_structure(name, fp)
    all_res = [r for ch in st[0] for r in ch if r.id[0] == " " and "CA" in r]
    if len(all_res) != 813:
        print(f"[跳过] {name}: 残基数={len(all_res)} (预期 813 = 271x3)")
        continue

    # 按每亚基 271 aa 切分：0..19 固定茎段 | 20..64 扩散 45 aa 适配域 | 65..270 完整 I53-50A
    sub_res = [all_res[k * 271 : (k + 1) * 271] for k in range(3)]
    sub_fixed_ca = [
        [r["CA"] for r in sub_res[k][0:20]] + [r["CA"] for r in sub_res[k][65:271]]
        for k in range(3)
    ]

    best_rms, best_sup = 999.0, None
    for shift in range(3):
        mov_ca = [a for k in range(3) for a in sub_fixed_ca[(k + shift) % 3]]
        sup = Superimposer()
        sup.set_atoms(ref_ca, mov_ca)
        if sup.rms < best_rms:
            best_rms, best_sup = sup.rms, sup
    best_sup.apply(list(st.get_atoms()))

    hub_full = [np.array([r["CA"].coord for r in sub_res[k][20:65]]) for k in range(3)]
    hub_mid = [x[2:-2] for x in hub_full]  # 剔除首尾共价 2 aa 后的内部 41 aa，用于精确碰撞检测
    i53_all = np.vstack([np.array([r["CA"].coord for r in sub_res[k][65:271]]) for k in range(3)])

    helix_pct = float(np.mean([calc_helix_pct(sub_res[k], 20, 65) for k in range(3)]))

    all_hub_xyz = np.vstack(hub_full)
    z_min, z_max = float(all_hub_xyz[:, 2].min()), float(all_hub_xyz[:, 2].max())
    radii = np.hypot(all_hub_xyz[:, 0], all_hub_xyz[:, 1])
    r_min, r_max = float(radii.min()), float(radii.max())

    # 1) 碰撞检测：适配域内部 41 aa vs 完整 I53-50A (618 aa) & 未建模上部主体 (1266 aa)
    all_mid = np.vstack(hub_mid)
    d_i53 = np.linalg.norm(all_mid[:, None, :] - i53_all[None, :, :], axis=-1)
    i53_min, i53_cl = float(d_i53.min()), int((d_i53 < 3.8).any(axis=1).sum())

    d_head = np.linalg.norm(all_mid[:, None, :] - head_xyz[None, :, :], axis=-1)
    head_min, head_cl = float(d_head.min()), int((d_head < 3.8).any(axis=1).sum())

    # 2) 实心核心互锁接触 (L-L: 链 A 45 aa vs 链 B/C 90 aa) 与底座支撑接触 (L-I53)
    other_hub = np.vstack([hub_full[1], hub_full[2]])
    d_ll = np.linalg.norm(hub_full[0][:, None, :] - other_hub[None, :, :], axis=-1)
    con_ll = int(((d_ll >= 4.5) & (d_ll <= 8.5)).sum())

    d_li = np.linalg.norm(hub_mid[0][:, None, :] - i53_all[None, :, :], axis=-1)
    con_li = int(((d_li >= 4.5) & (d_li <= 8.5)).sum())

    # 综合打分：要求零碰撞 + 未越界 (R_max <= 40 A)，重点奖励高螺旋与强 C3 中心互锁 (Con_LL)
    ok = (best_rms <= 1.5 and i53_cl == 0 and head_cl == 0 and r_max <= 40.0)
    score = (helix_pct * 1.0 + min(con_ll, 180) * 1.2 + min(con_li, 120) * 0.8 - best_rms * 20.0) if ok else -999.0
    if ok and helix_pct >= 50.0 and con_ll >= 30:
        status = "PASS(实心C3核)"
    elif ok:
        status = "PASS(零碰撞)"
    else:
        status = "FAIL(碰撞/越界)"

    rows.append({
        "Design": name,
        "MotifRMSD": round(best_rms, 3),
        "Helix_pct": round(helix_pct, 1),
        "Z_min": round(z_min, 1),
        "Z_max": round(z_max, 1),
        "R_min": round(r_min, 1),
        "R_max": round(r_max, 1),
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

print("\n=== Phase 4B v3 (45 aa 实心 C3 适配域, 813 aa) 全尺寸几何审计表 ===")
hdr = f"{'Design':12s} | {'RMSD':>4s} | {'Helix':>5s} | {'Z_rng(A)':>11s} | {'R_rng(A)':>10s} | {'I53/Cl':>7s} | {'Hd/Cl':>7s} | {'Con(LL/LI)':>10s} | {'Status'}"
print(hdr)
print("-" * len(hdr))
for r in rows:
    z_s = f"[{r['Z_min']:4.1f},{r['Z_max']:4.1f}]"
    r_s = f"[{r['R_min']:3.1f},{r['R_max']:4.1f}]"
    i_s = f"{r['I53_Min']:4.1f}/{r['I53_Cl']:<2d}"
    h_s = f"{r['Head_Min']:4.1f}/{r['Head_Cl']:<2d}"
    c_s = f"{r['Con_LL']:3d} / {r['Con_LI53']:<3d}"
    print(f"{r['Design']:12s} | {r['MotifRMSD']:4.2f} | {r['Helix_pct']:4.1f}% | {z_s:>11s} | {r_s:>10s} | {i_s:>7s} | {h_s:>7s} | {c_s:>10s} | {r['Status']}")

with open(OUT_CSV, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

n_pass = sum(1 for r in rows if r["Status"].startswith("PASS"))
n_solid = sum(1 for r in rows if r["Status"] == "PASS(实心C3核)")
print(f"\n>>> 审计汇总: 共核查 {len(rows)} 条，零碰撞通过 {n_pass}/{len(rows)} 条，实心C3核达标 {n_solid}/{len(rows)} 条 | CSV: {OUT_CSV}")
