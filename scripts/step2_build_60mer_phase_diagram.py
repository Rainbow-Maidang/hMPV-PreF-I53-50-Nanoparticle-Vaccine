import os, json, math, csv
import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, MMCIFIO, Structure, Model, Chain

PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
OUT_DIR = f"{PROJ}/02_60mer_scan"
I53_CIF = f"{PROJ}/raw_pdbs/7SGE-assembly1.cif"
PREF_PDB1 = f"{PROJ}/raw_pdbs/5WB0.pdb1"
META_JSON = f"{PROJ}/01_geometry_audit/i53_50_geometry.json"

AA3TO1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
    "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
    "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"
}

def cluster_subunits(chains_info, ca_cutoff=8.0, min_contacts=12):
    n = len(chains_info)
    adj = [[] for _ in range(n)]
    cents = [c["centroid"] for c in chains_info]
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(cents[i] - cents[j]) > 55.0:
                continue
            n_con = int((np.linalg.norm(
                chains_info[i]["ca"][:, None, :] - chains_info[j]["ca"][None, :, :], axis=-1
            ) < ca_cutoff).sum())
            if n_con >= min_contacts:
                adj[i].append(j); adj[j].append(i)
    visited, clusters = [False] * n, []
    for i in range(n):
        if visited[i]: continue
        comp, stack = [], [i]
        visited[i] = True
        while stack:
            u = stack.pop(); comp.append(u)
            for v in adj[u]:
                if not visited[v]:
                    visited[v] = True; stack.append(v)
        clusters.append(sorted(comp))
    return clusters

def build_c3_frame(pts3, axis_z):
    """构建右手正交局部坐标系 [ex, ey, ez]，并将 3 个亚基严格按绕 ez 逆时针排序(0°,120°,240°)"""
    ez = axis_z / np.linalg.norm(axis_z)
    center = pts3.mean(axis=0)
    v0 = pts3[0] - center
    v0 = v0 - np.dot(v0, ez) * ez
    ex = v0 / np.linalg.norm(v0)
    ey = np.cross(ez, ex)
    angs = []
    for idx, p in enumerate(pts3):
        v = p - center
        ang = math.atan2(float(np.dot(v, ey)), float(np.dot(v, ex))) % (2 * math.pi)
        angs.append((ang, idx))
    order = [idx for _, idx in sorted(angs)]
    # 用排序后第 0 号亚基重新定义 ex
    v0 = pts3[order[0]] - center
    v0 = v0 - np.dot(v0, ez) * ez
    ex = v0 / np.linalg.norm(v0)
    ey = np.cross(ez, ex)
    R = np.column_stack([ex, ey, ez])  # det(R) = +1
    return center, R, order

def rot_z(deg):
    rad = math.radians(deg)
    c, s = math.cos(rad), math.sin(rad)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])

print("=== 1. 读取 7SGE 完整 120 亚基纳米笼，提取 20 个 I53-50A 三重对称坐标系 ===")
meta = json.load(open(META_JSON))
O = np.array(meta["cage_center"])

cif_parser = MMCIFParser(QUIET=True)
s_i53 = cif_parser.get_structure("i53", I53_CIF)
m0 = s_i53[0]

groups, all_cage_heavy = {}, []
for ch in m0:
    res_list = [r for r in ch if r.id[0] == " " and r.resname in AA3TO1 and "CA" in r]
    if len(res_list) < 50: continue
    seq = "".join(AA3TO1[r.resname] for r in res_list)
    ca = np.array([r["CA"].coord for r in res_list])
    heavy = np.array([a.coord for r in res_list for a in r if a.element != "H"])
    all_cage_heavy.append(heavy)
    groups.setdefault(seq[25:45], []).append({
        "id": ch.id, "obj": ch, "res": res_list, "ca": ca, "heavy": heavy,
        "centroid": ca.mean(axis=0), "n_ca": res_list[0]["CA"].coord,
        "n_atom": res_list[0]["N"].coord,
        "dome_heavy": np.array([a.coord for r in res_list if r.id[1] >= 8 for a in r if a.element != "H"])
    })
all_cage_heavy = np.vstack(all_cage_heavy)
tree_cage = cKDTree(all_cage_heavy)

trimer_group, trimer_clusters = None, None
for sig, gl in groups.items():
    cl = cluster_subunits(gl)
    if len(cl) == 20 and all(len(c) == 3 for c in cl):
        trimer_group, trimer_clusters = gl, cl
assert trimer_group is not None

# 为 20 个 I53-50A 三聚体各建精确 C3 坐标系
i53_frames = []
for t_idx, comp in enumerate(trimer_clusters):
    subs = [trimer_group[i] for i in comp]
    t_cent = np.mean([s["centroid"] for s in subs], axis=0)
    ax = (t_cent - O) / np.linalg.norm(t_cent - O)
    n_pts = np.array([s["n_ca"] for s in subs])
    n_cent, R_i53, order = build_c3_frame(n_pts, ax)
    ordered_subs = [subs[i] for i in order]
    i53_frames.append({
        "idx": t_idx, "n_cent": n_cent, "R": R_i53, "ez": R_i53[:, 2],
        "subs": ordered_subs,
        "n_atoms": np.array([s["n_atom"] for s in ordered_subs]),
        "dome_heavy": np.vstack([s["dome_heavy"] for s in ordered_subs]),
    })

# 选 0 号三聚体及其 3 个正二十面体最近邻三聚体用于快速全原子碰撞扫描（正二十面体全等对称）
d_to_0 = sorted([(np.linalg.norm(i53_frames[0]["n_cent"] - f["n_cent"]), f["idx"]) for f in i53_frames if f["idx"] != 0])
nn3_idxs = [idx for _, idx in d_to_0[:3]]
tree_dome0 = cKDTree(i53_frames[0]["dome_heavy"])
print(f"已提取 20 个 C3 坐标系 | 0号三聚体的 3 个最近邻索引: {nn3_idxs} (N端中心距 {[round(d/10,2) for d,_ in d_to_0[:3]]} nm)")

print("\n=== 2. 读取 5WB0.pdb1 完整 Pre-F 三聚体与关键中和表位/糖盾坐标 ===")
s_pref = PDBParser(QUIET=True).get_structure("pref", PREF_PDB1)
tri_models = list(s_pref.get_models())

# 提取每个原体的重原子、C端(F472)及代表性表位/糖盾坐标
prot_data = []
for m in tri_models:
    res_f = [r for ch in m for r in ch if r.id[0] == " " and r.resname in AA3TO1 and "CA" in r]
    rmap = {r.id[1]: r for r in res_f}
    heavy = np.array([a.coord for r in res_f for a in r if a.element != "H"])
    gly = np.array([rmap[rn]["CA"].coord for rn in (57, 172, 353) if rn in rmap])
    # 代表性中和表位锚点：Site Ø/apex (175), Site V (148), Site III/MPE8 (235), Site IV/101F (400)
    ep = {
        "Site0_175": rmap[175]["CA"].coord,
        "SiteV_148": rmap[148]["CA"].coord,
        "SiteIII_235": rmap[235]["CA"].coord,
        "SiteIV_400": rmap[400]["CA"].coord,
    }
    prot_data.append({
        "res": res_f, "heavy": heavy, "c_ca": rmap[472]["CA"].coord,
        "c_atom": rmap[472]["C"].coord, "apex_ca": rmap[190]["CA"].coord,
        "gly": gly, "ep": ep
    })

c_pts = np.array([p["c_ca"] for p in prot_data])
apex_pts = np.array([p["apex_ca"] for p in prot_data])
pref_ax = apex_pts.mean(0) - c_pts.mean(0)
pref_bot, R_pref, pref_order = build_c3_frame(c_pts, pref_ax)
prot_data = [prot_data[i] for i in pref_order]

# 将 Pre-F 坐标转到自身局部规范坐标系（原点在 c_bot，z轴朝顶端）
def to_local(pts):
    return (pts - pref_bot) @ R_pref

local_heavy = np.vstack([to_local(p["heavy"]) for p in prot_data])
local_gly   = np.vstack([to_local(p["gly"]) for p in prot_data])
local_c_atoms = np.array([to_local(p["c_atom"]) for p in prot_data])
local_ep = {k: np.array([to_local(p["ep"][k]) for p in prot_data]) for k in ("Site0_175", "SiteV_148", "SiteIII_235", "SiteIV_400")}

def place_points(local_pts, frame, dz, theta_deg):
    R_tot = frame["R"] @ rot_z(theta_deg)
    origin = frame["n_cent"] + dz * frame["ez"]
    return local_pts @ R_tot.T + origin

print("\n=== 3. 扫描 132 组 (dZ=6..36A, dTheta=0..110°) 全原子物理相图 ===")
rows = []
for dz in range(6, 39, 3):
    for theta in range(0, 120, 10):
        # 放置 0 号 Pre-F 及其 3 个最近邻 Pre-F
        h0 = place_points(local_heavy, i53_frames[0], dz, theta)
        g0 = place_points(local_gly, i53_frames[0], dz, theta)
        c0 = place_points(local_c_atoms, i53_frames[0], dz, theta)

        # (1) 自身底座与整个 I53-50 纳米笼碰撞检查
        d_cage, _ = tree_cage.query(h0, k=1)
        self_cage_clash = int((d_cage < 2.5).sum())
        min_d_cage = float(d_cage.min())

        # (2) 邻近 Pre-F 之间全重原子碰撞 & 糖盾防缠绕检查
        nn_heavy = np.vstack([place_points(local_heavy, i53_frames[j], dz, theta) for j in nn3_idxs])
        nn_gly   = np.vstack([place_points(local_gly, i53_frames[j], dz, theta) for j in nn3_idxs])
        tree_nn_h = cKDTree(nn_heavy)
        tree_nn_g = cKDTree(nn_gly)
        d_nn_h, _ = tree_nn_h.query(h0, k=1)
        inter_pref_clash = int((d_nn_h < 2.5).sum())
        min_d_pref = float(d_nn_h.min())
        min_d_gly_prot = float(tree_nn_h.query(g0, k=1)[0].min())
        min_d_gly_gly  = float(tree_nn_g.query(g0, k=1)[0].min())

        # (3) 对称 Linker 3D 直线跨度 & 翻越 I53-50A Res105 穹顶净空检查
        n_atoms0 = i53_frames[0]["n_atoms"]
        best_span, best_shift, best_dome_clr = 999.0, 0, -1.0
        for shift in (0, 1, 2):
            span = float(np.linalg.norm(c0[0] - n_atoms0[shift]))
            if span < best_span:
                best_span, best_shift = span, shift
        # 沿 F472(C) -> I53-50A Res1(N) 直线采样 12 个中间点（不含两端2A以内），检查是否穿刺 Res 105 穹顶
        ts = np.linspace(0.12, 0.88, 12)[:, None]
        seg_pts = c0[0][None, :] * (1 - ts) + n_atoms0[best_shift][None, :] * ts
        dome_clr = float(tree_dome0.query(seg_pts, k=1)[0].min())

        # (4) 整颗纳米颗粒外径 & 跨三聚体 BCR 表位间距 (nm)
        part_diam_nm = float(2.0 * np.linalg.norm(h0 - O, axis=1).max() / 10.0)
        ep0_apex = place_points(local_ep["Site0_175"], i53_frames[0], dz, theta)
        ep1_apex = place_points(local_ep["Site0_175"], i53_frames[nn3_idxs[0]], dz, theta)
        bcr_apex_center_nm = float(np.linalg.norm(ep0_apex.mean(0) - ep1_apex.mean(0)) / 10.0)
        bcr_site0_min_nm = float(np.linalg.norm(ep0_apex[:, None, :] - ep1_apex[None, :, :], axis=-1).min() / 10.0)

        ep0_s3 = place_points(local_ep["SiteIII_235"], i53_frames[0], dz, theta)
        ep1_s3 = place_points(local_ep["SiteIII_235"], i53_frames[nn3_idxs[0]], dz, theta)
        bcr_site3_min_nm = float(np.linalg.norm(ep0_s3[:, None, :] - ep1_s3[None, :, :], axis=-1).min() / 10.0)

        min_linker_aa = math.ceil(best_span / 2.8)
        # 综合通过判定：零底座碰撞 + 零相邻Pre-F碰撞 + 底座净空>=4.0A + 邻体蛋白间隙>=20A + Linker翻穹顶净空>=4.0A
        ok = (self_cage_clash == 0 and inter_pref_clash == 0 and min_d_cage >= 4.0
              and min_d_pref >= 20.0 and dome_clr >= 4.0)

        rows.append({
            "dZ_A": dz, "dTheta_deg": theta, "Shift": best_shift,
            "SelfCage_Clash": self_cage_clash, "MinDist_Cage_A": round(min_d_cage, 2),
            "InterPreF_Clash": inter_pref_clash, "MinDist_PreF_A": round(min_d_pref, 2),
            "MinDist_GlyProt_A": round(min_d_gly_prot, 2), "MinDist_GlyGly_A": round(min_d_gly_gly, 2),
            "Linker_Span_A": round(best_span, 2), "Min_Linker_AA": min_linker_aa,
            "Linker_DomeClr_A": round(dome_clr, 2),
            "Particle_Diam_nm": round(part_diam_nm, 2),
            "BCR_ApexCenter_nm": round(bcr_apex_center_nm, 2),
            "BCR_Site0_Min_nm": round(bcr_site0_min_nm, 2),
            "BCR_SiteIII_Min_nm": round(bcr_site3_min_nm, 2),
            "PASS_WINDOW": ok
        })

csv_path = f"{OUT_DIR}/phase2_grid_scan.csv"
with open(csv_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

# 打印每个 dZ 下最优扭转角（最宽穹顶净空 + 最短跨度）的汇总表
print("\n[按抬升高度 dZ 汇总最优扭转角相图（已校验 132 个网格点）]")
hdr = f"{'dZ':>4} {'BestTh':>6} | {'CageCl':>6} {'MinCage':>7} | {'PreFCl':>6} {'MinPreF':>7} {'GlyProt':>7} | {'Span':>5} {'MinAA':>5} {'DomeClr':>7} | {'Diam':>5} {'Site0':>5} {'Site3':>5} | {'OK'}"
print(hdr)
print("-" * len(hdr))
best_per_dz = []
for dz in range(6, 39, 3):
    sub = [r for r in rows if r["dZ_A"] == dz]
    # 优先零碰撞、穹顶净空大、跨度短
    sub.sort(key=lambda r: (r["SelfCage_Clash"] + r["InterPreF_Clash"], -min(r["Linker_DomeClr_A"], 8.0), r["Linker_Span_A"]))
    b = sub[0]
    best_per_dz.append(b)
    print(f"{b['dZ_A']:4d} {b['dTheta_deg']:5d}° | {b['SelfCage_Clash']:6d} {b['MinDist_Cage_A']:6.1f}A | {b['InterPreF_Clash']:6d} {b['MinDist_PreF_A']:6.1f}A {b['MinDist_GlyProt_A']:6.1f}A | {b['Linker_Span_A']:5.1f} {b['Min_Linker_AA']:5d} {b['Linker_DomeClr_A']:6.1f}A | {b['Particle_Diam_nm']:5.1f} {b['BCR_Site0_Min_nm']:5.1f} {b['BCR_SiteIII_Min_nm']:5.1f} | {'PASS' if b['PASS_WINDOW'] else 'fail'}")

# 自动选出黄金均衡构型（满足 PASS_WINDOW 且 Linker_Span 最短、避免过长柔性摇摆）
passed = [r for r in rows if r["PASS_WINDOW"]]
assert passed, "未找到满足 PASS_WINDOW 的构型，请放宽阈值检查！"
passed.sort(key=lambda r: (r["Linker_Span_A"], -r["Linker_DomeClr_A"]))
opt = passed[0]
print(f"\n>>> 自动锁定黄金均衡最优构型: dZ = {opt['dZ_A']} A, dTheta = {opt['dTheta_deg']}°, PairShift = {opt['Shift']}")
print(f"    底座净空={opt['MinDist_Cage_A']}A | 相邻Pre-F净空={opt['MinDist_PreF_A']}A | 糖盾-邻体距={opt['MinDist_GlyProt_A']}A")
print(f"    Linker直线跨度={opt['Linker_Span_A']}A (~至少{opt['Min_Linker_AA']}aa) | 翻越Res105穹顶净空={opt['Linker_DomeClr_A']}A")
print(f"    全颗粒外径={opt['Particle_Diam_nm']} nm | 相邻SiteØ最小距={opt['BCR_Site0_Min_nm']} nm | 相邻SiteIII最小距={opt['BCR_SiteIII_Min_nm']} nm")

# === 4. 导出最优构型的 (a) 单个融合三聚体模板 PDB + (b) 完整 180 链 60 聚体疫苗全原子 CIF ===
def build_transformed_pref_chains(frame, dz, theta_deg, chain_ids):
    R_tot = frame["R"] @ rot_z(theta_deg)
    origin = frame["n_cent"] + dz * frame["ez"]
    out_chains = []
    for p_idx, pdata in enumerate(prot_data):
        ch = Chain.Chain(chain_ids[p_idx])
        for res in pdata["res"]:
            r_copy = res.copy()
            for atom in r_copy:
                loc = (atom.coord - pref_bot) @ R_pref
                atom.set_coord(loc @ R_tot.T + origin)
            ch.add(r_copy)
        out_chains.append(ch)
    return out_chains

# (a) 导出单融合三聚体模板 PDB：Chain A,B,C = Pre-F (F472 对应 I53-50A Chain D,E,F Res 1)
s_unit = Structure.Structure("unit")
m_unit = Model.Model(0); s_unit.add(m_unit)
for ch in build_transformed_pref_chains(i53_frames[0], opt["dZ_A"], opt["dTheta_deg"], ["A", "B", "C"]):
    m_unit.add(ch)
shift = opt["Shift"]
for k, cid in enumerate(["D", "E", "F"]):
    src_sub = i53_frames[0]["subs"][(k + shift) % 3]
    ch = Chain.Chain(cid)
    for res in src_sub["res"]:
        ch.add(res.copy())
    m_unit.add(ch)
unit_pdb = f"{OUT_DIR}/PreF_on_I53_50A_optimal.pdb"
io_pdb = PDBIO(); io_pdb.set_structure(s_unit); io_pdb.save(unit_pdb)

# (b) 导出完整 180 链 60 聚体疫苗全原子 CIF（120链 I53-50 纳米笼 + 20×3=60链 hMPV Pre-F）
s_full = Structure.Structure("hmpv_60mer")
m_full = Model.Model(0); s_full.add(m_full)
# 放入原 120 链 I53-50
for ch in m0:
    res_list = [r for r in ch if r.id[0] == " " and r.resname in AA3TO1 and "CA" in r]
    if len(res_list) < 50: continue
    new_ch = Chain.Chain(ch.id)
    for r in res_list:
        new_ch.add(r.copy())
    m_full.add(new_ch)
# 放入 20 个对称挂载的 hMPV Pre-F 三聚体（60 链：F01A..F20C）
for f_idx, frame in enumerate(i53_frames, 1):
    cids = [f"F{f_idx:02d}A", f"F{f_idx:02d}B", f"F{f_idx:02d}C"]
    for ch in build_transformed_pref_chains(frame, opt["dZ_A"], opt["dTheta_deg"], cids):
        m_full.add(ch)
full_cif = f"{OUT_DIR}/hMPV_PreF_I53_50_60mer_optimal.cif"
io_cif = MMCIFIO(); io_cif.set_structure(s_full); io_cif.save(full_cif)

with open(f"{OUT_DIR}/optimal_docking_params.json", "w") as f:
    json.dump(opt, f, indent=2)

print(f"\n=== Phase 2 全部完成！ ===")
print(f"1. 相图数据表 ({len(rows)} 构型): {csv_path}")
print(f"2. 最优单三聚体融合模板 PDB (A/B/C=Pre-F, D/E/F=配对I53-50A): {unit_pdb}")
print(f"3. 完整 180 链 60 聚体全原子 CIF (可直接拖入 ChimeraX 渲染): {full_cif}")
