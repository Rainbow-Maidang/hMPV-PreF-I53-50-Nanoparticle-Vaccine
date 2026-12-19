import os, json, math, csv
import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Superimposer, Structure, Model, Chain
from Bio.Align import PairwiseAligner

PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
OUT_DIR = f"{PROJ}/04_ab_access"
I53_CIF = f"{PROJ}/raw_pdbs/7SGE-assembly1.cif"
PREF_PDB1 = f"{PROJ}/raw_pdbs/5WB0.pdb1"
FAB_TMPL_PDB = f"{PROJ}/raw_pdbs/7SEM.pdb"
META_JSON = f"{PROJ}/01_geometry_audit/i53_50_geometry.json"
SCAN_CSV = f"{PROJ}/02_60mer_scan/phase2_grid_scan.csv"

AA3TO1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
    "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
    "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"
}

def get_ca_res(ch):
    return [r for r in ch if r.id[0] == " " and r.resname in AA3TO1 and "CA" in r]

def cluster_subunits(chains_info, ca_cutoff=8.0, min_contacts=12):
    n = len(chains_info)
    adj = [[] for _ in range(n)]
    cents = [c["centroid"] for c in chains_info]
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(cents[i] - cents[j]) > 55.0: continue
            n_con = int((np.linalg.norm(
                chains_info[i]["ca"][:, None, :] - chains_info[j]["ca"][None, :, :], axis=-1
            ) < ca_cutoff).sum())
            if n_con >= min_contacts:
                adj[i].append(j); adj[j].append(i)
    visited, clusters = [False] * n, []
    for i in range(n):
        if visited[i]: continue
        comp, stack = [], [i]; visited[i] = True
        while stack:
            u = stack.pop(); comp.append(u)
            for v in adj[u]:
                if not visited[v]: visited[v] = True; stack.append(v)
        clusters.append(sorted(comp))
    return clusters

def build_c3_frame(pts3, axis_z):
    ez = axis_z / np.linalg.norm(axis_z)
    center = pts3.mean(axis=0)
    v0 = pts3[0] - center; v0 = v0 - np.dot(v0, ez) * ez
    ex = v0 / np.linalg.norm(v0); ey = np.cross(ez, ex)
    order = [idx for _, idx in sorted(
        (math.atan2(float(np.dot(p - center, ey)), float(np.dot(p - center, ex))) % (2 * math.pi), idx)
        for idx, p in enumerate(pts3)
    )]
    v0 = pts3[order[0]] - center; v0 = v0 - np.dot(v0, ez) * ez
    ex = v0 / np.linalg.norm(v0); ey = np.cross(ez, ex)
    return center, np.column_stack([ex, ey, ez]), order

def rot_z(deg):
    r = math.radians(deg); c, s = math.cos(r), math.sin(r)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])

def graft_full_fab(fv_h_res, fv_l_res, tmpl_h_res, tmpl_l_res):
    """通过序列比对 Ig-fold 保守骨架 CA，把 7SEM 2.2A 全长 Fab (VH+CH1, VL+CL) 精准嫁接到目标 Fv"""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0; aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0; aligner.extend_gap_score = -0.5

    def matched_ca_pairs(q_res, t_res):
        sq = "".join(AA3TO1[r.resname] for r in q_res)
        st = "".join(AA3TO1[r.resname] for r in t_res)
        aln = aligner.align(sq, st)[0]
        qa, ta = [], []
        for (q0, q1), (t0, t1) in zip(*aln.aligned):
            for k in range(q1 - q0):
                qa.append(q_res[q0 + k]["CA"])
                ta.append(t_res[t0 + k]["CA"])
        return qa, ta

    qh, th = matched_ca_pairs(fv_h_res, tmpl_h_res[:126])
    ql, tl = matched_ca_pairs(fv_l_res, tmpl_l_res[:112])
    q_all, t_all = qh + ql, th + tl

    # 第一轮粗对齐 + 剔除 CDR 环高偏差点(>2.5A)后做第二轮骨架精对齐
    sup = Superimposer(); sup.set_atoms(q_all, t_all)
    rot, tran = sup.rotran
    t_moved = np.array([a.coord for a in t_all]) @ rot + tran
    q_coords = np.array([a.coord for a in q_all])
    dists = np.linalg.norm(t_moved - q_coords, axis=1)
    keep = dists < 2.5
    if keep.sum() >= 60:
        sup2 = Superimposer()
        sup2.set_atoms([q_all[i] for i in range(len(q_all)) if keep[i]],
                       [t_all[i] for i in range(len(t_all)) if keep[i]])
        rot, tran = sup2.rotran
        rmsd = float(sup2.rms)
    else:
        rmsd = float(sup.rms)

    # 全长 Fab 重原子坐标 + 恒定区质心（用于计算抗体接近角 psi）
    tmpl_all_heavy = np.array([a.coord for r in (tmpl_h_res + tmpl_l_res) for a in r if a.element != "H"])
    tmpl_const_ca  = np.array([r["CA"].coord for r in (tmpl_h_res[120:] + tmpl_l_res[108:])])
    fab_heavy = tmpl_all_heavy @ rot + tran
    fv_heavy  = np.array([a.coord for r in (fv_h_res + fv_l_res) for a in r if a.element != "H"])
    fv_cent   = fv_heavy.mean(axis=0)
    const_cent = (tmpl_const_ca @ rot + tran).mean(axis=0)
    fab_vec   = const_cent - fv_cent
    fab_vec   = fab_vec / np.linalg.norm(fab_vec)
    return fv_heavy, fab_heavy, fab_vec, rmsd

print("=== 1. 加载 I53-50 纳米笼、5WB0 Pre-F 与 7SEM 2.2A 全长 Fab 模板 ===")
meta = json.load(open(META_JSON))
O = np.array(meta["cage_center"])
cif_parser = MMCIFParser(QUIET=True)
pdb_parser = PDBParser(QUIET=True)

s_i53 = cif_parser.get_structure("i53", I53_CIF)
groups, all_cage_heavy = {}, []
for ch in s_i53[0]:
    rl = get_ca_res(ch)
    if len(rl) < 50: continue
    seq = "".join(AA3TO1[r.resname] for r in rl)
    ca = np.array([r["CA"].coord for r in rl])
    heavy = np.array([a.coord for r in rl for a in r if a.element != "H"])
    all_cage_heavy.append(heavy)
    groups.setdefault(seq[25:45], []).append({"ca": ca, "centroid": ca.mean(0), "n_ca": rl[0]["CA"].coord})
tree_cage = cKDTree(np.vstack(all_cage_heavy))

trimer_group, trimer_clusters = None, None
for sig, gl in groups.items():
    cl = cluster_subunits(gl)
    if len(cl) == 20 and all(len(c) == 3 for c in cl):
        trimer_group, trimer_clusters = gl, cl

i53_frames = []
for t_idx, comp in enumerate(trimer_clusters):
    subs = [trimer_group[i] for i in comp]
    ax = (np.mean([s["centroid"] for s in subs], axis=0) - O)
    ax /= np.linalg.norm(ax)
    n_cent, R_i53, _ = build_c3_frame(np.array([s["n_ca"] for s in subs]), ax)
    i53_frames.append({"idx": t_idx, "n_cent": n_cent, "R": R_i53, "ez": R_i53[:, 2]})
d_to_0 = sorted([(np.linalg.norm(i53_frames[0]["n_cent"] - f["n_cent"]), f["idx"]) for f in i53_frames if f["idx"] != 0])
nn3_idxs = [idx for _, idx in d_to_0[:3]]

# 加载 5WB0.pdb1 并建立规范局部坐标系
s_pref = pdb_parser.get_structure("pref", PREF_PDB1)
tri_models = list(s_pref.get_models())
prot_data = []
for m in tri_models:
    rf = [r for ch in m for r in get_ca_res(ch)]
    rmap = {r.id[1]: r for r in rf}
    prot_data.append({
        "res": rf, "rmap": rmap,
        "heavy": np.array([a.coord for r in rf for a in r if a.element != "H"]),
        "c_ca": rmap[472]["CA"].coord, "apex_ca": rmap[190]["CA"].coord
    })
pref_bot, R_pref, pref_order = build_c3_frame(
    np.array([p["c_ca"] for p in prot_data]),
    np.array([p["apex_ca"] for p in prot_data]).mean(0) - np.array([p["c_ca"] for p in prot_data]).mean(0)
)
prot_data = [prot_data[i] for i in pref_order]
local_pref_heavy = np.vstack([(p["heavy"] - pref_bot) @ R_pref for p in prot_data])

# 加载 7SEM 全长 Fab 模板 (Chain B=VH+CH1, Chain C=VL+CL)
s_fab_t = pdb_parser.get_structure("fab_t", FAB_TMPL_PDB)
tmpl_h_res = get_ca_res(s_fab_t[0]["B"])
tmpl_l_res = get_ca_res(s_fab_t[0]["C"])

print("\n=== 2. 对齐三大中和抗体复合物到 5WB0 规范坐标系，并嫁接真实全长 70A Fab ===")
AB_SPECS = [
    ("SAN32-2_Site0",  f"{PROJ}/raw_pdbs/7TL0.cif", ["A","B","C"], [("D","E"), ("F","G"), ("H","I")]),
    ("SAN27-14_SiteV", f"{PROJ}/raw_pdbs/7TJQ.cif", ["C","F","G"], [("A","B"), ("D","E"), ("H","L")]),
    ("MPE8_SiteIII",   f"{PROJ}/raw_pdbs/7TL0.cif", ["A","B","C"], [("J","K"), ("L","M"), ("N","O")]),
]

ab_local_models = {}
for ab_name, cpath, fchs, fab_pairs in AB_SPECS:
    st = cif_parser.get_structure(ab_name, cpath)
    # 自动寻找最佳循环排列把该复合物的 Pre-F 三聚体精准对齐到 5WB0.pdb1
    best = (999.0, None, None)
    for perm in [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]:
        a1, a2 = [], []
        for mi, ci in enumerate(perm):
            rmap_ref = prot_data[mi]["rmap"]
            for r in get_ca_res(st[0][fchs[ci]]):
                if r.id[1] in rmap_ref:
                    a1.append(rmap_ref[r.id[1]]["CA"]); a2.append(r["CA"])
        sup = Superimposer(); sup.set_atoms(a1, a2)
        if sup.rms < best[0]:
            best = (float(sup.rms), sup.rotran, perm)
    rot_f, tran_f = best[1]

    fvs_loc, fabs_loc, vecs_loc, rmsds = [], [], [], []
    for hc, lc in fab_pairs:
        fv_h_res = get_ca_res(st[0][hc])
        fv_l_res = get_ca_res(st[0][lc])
        fv_h, fab_h, fvec, g_rmsd = graft_full_fab(fv_h_res, fv_l_res, tmpl_h_res, tmpl_l_res)
        # 转入 5WB0 坐标再转入规范局部坐标系
        fv_loc  = ((fv_h @ rot_f + tran_f) - pref_bot) @ R_pref
        fab_loc = ((fab_h @ rot_f + tran_f) - pref_bot) @ R_pref
        v_loc   = (fvec @ rot_f) @ R_pref
        v_loc  /= np.linalg.norm(v_loc)
        fvs_loc.append(fv_loc); fabs_loc.append(fab_loc); vecs_loc.append(v_loc); rmsds.append(g_rmsd)

    # 计算相对三聚体 C3 径向轴 (+z) 的抗体接近角 psi (0°=垂直朝外, 90°=水平侧插, >90°=斜向下指纳米笼)
    psi_deg = float(np.mean([math.degrees(math.acos(np.clip(v[2], -1, 1))) for v in vecs_loc]))
    ab_local_models[ab_name] = {"fvs": fvs_loc, "fabs": fabs_loc, "psi_deg": psi_deg}
    print(f"  {ab_name:15s} | Pre-F对齐RMSD={best[0]:.2f}A | 全长Fab骨架嫁接RMSD={np.mean(rmsds):.2f}A | 接近角 psi={psi_deg:5.1f}°")

def place_pts(pts, frame, dz, theta_deg):
    R_tot = frame["R"] @ rot_z(theta_deg)
    return pts @ R_tot.T + (frame["n_cent"] + dz * frame["ez"])

# 从 Phase 2 相图读取每个 dZ 的最优 dTheta
scan_rows = list(csv.DictReader(open(SCAN_CSV)))
best_theta_map = {}
for dz in (18, 21, 24, 27, 30):
    sub = [r for r in scan_rows if int(r["dZ_A"]) == dz and r["PASS_WINDOW"] == "True"]
    sub.sort(key=lambda r: (float(r["Linker_Span_A"]), -float(r["Linker_DomeClr_A"])))
    best_theta_map[dz] = int(sub[0]["dTheta_deg"])

print("\n=== 3. 在拥挤 60 聚体上跨抬升高度 (dZ=18..30A) 审计三大中和抗体可及性与满载饱和度 ===")
hdr = f"{'Antibody':15s} {'dZ':>3} {'Th':>4} {'psi':>5} | {'Fv_Cage':>7} {'Fv_NbrF':>7} | {'Fab_Cage':>8} {'Fab_NbrF':>8} {'MinClear':>8} | {'60mer_Sat_Clash':>15} {'MaxOcc':>7}"
print(hdr)
print("-" * len(hdr))

audit_rows = []
for ab_name, model in ab_local_models.items():
    for dz in (18, 21, 24, 27, 30):
        th = best_theta_map[dz]
        # 放置 3 个最近邻 Pre-F
        nn_pref = np.vstack([place_pts(local_pref_heavy, i53_frames[j], dz, th) for j in nn3_idxs])
        tree_nn_pref = cKDTree(nn_pref)

        # 放置 0 号 Pre-F 上的 3 个 Fv 与 3 个全长 Fab
        fvs_0  = [place_pts(x, i53_frames[0], dz, th) for x in model["fvs"]]
        fabs_0 = [place_pts(x, i53_frames[0], dz, th) for x in model["fabs"]]
        # 放置 3 个最近邻 Pre-F 上全部 9 个全长 Fab（模拟 60/60 100% 满载饱和结合！）
        nn_fabs = [place_pts(x, i53_frames[j], dz, th) for j in nn3_idxs for x in model["fabs"]]
        tree_nn_fabs = cKDTree(np.vstack(nn_fabs))

        # 统计 3 个位点中最严苛（最差）的碰撞情况，确保全三聚体 3/3 均安全
        fv_cage_cl  = max(int((tree_cage.query(fv, k=1)[0] < 2.5).sum()) for fv in fvs_0)
        fv_nbrf_cl  = max(int((tree_nn_pref.query(fv, k=1)[0] < 2.5).sum()) for fv in fvs_0)
        fab_cage_cl = max(int((tree_cage.query(fb, k=1)[0] < 2.5).sum()) for fb in fabs_0)
        fab_nbrf_cl = max(int((tree_nn_pref.query(fb, k=1)[0] < 2.5).sum()) for fb in fabs_0)
        min_clear   = min(min(float(tree_cage.query(fb, k=1)[0].min()), float(tree_nn_pref.query(fb, k=1)[0].min())) for fb in fabs_0)

        # 检查 60/60 满载时单个 Fab 是否与邻近三聚体上的 Fab 打架
        sat_clashes_per_site = [int((tree_nn_fabs.query(fb, k=1)[0] < 2.5).sum()) for fb in fabs_0]
        max_sat_cl = max(sat_clashes_per_site)
        # 估算无碰撞最大饱和占有率：若 3/3 均无邻体Fab冲突 -> 60/60 (100%)；若两两冲突则估算半满 ~30-40/60
        free_sites = sum(1 for c in sat_clashes_per_site if c == 0)
        if fab_cage_cl > 0 or fab_nbrf_cl > 0:
            occ_str = "BLOCKED"
        elif free_sites == 3:
            occ_str = "60/60"
        else:
            # 冲突只发生在相邻三聚体面对面的 Fab 对之间，每对中可结合 1 个 -> 至少 30/60 (50%)
            occ_str = f"~{30 + 10*free_sites}/60"

        print(f"{ab_name:15s} {dz:3d} {th:3d}° {model['psi_deg']:4.1f}° | {fv_cage_cl:7d} {fv_nbrf_cl:7d} | {fab_cage_cl:8d} {fab_nbrf_cl:8d} {min_clear:7.1f}A | {max_sat_cl:15d} {occ_str:>7s}")
        audit_rows.append({
            "Antibody": ab_name, "dZ_A": dz, "dTheta_deg": th, "ApproachAngle_deg": round(model["psi_deg"], 1),
            "Fv_Cage_Clash": fv_cage_cl, "Fv_NbrPreF_Clash": fv_nbrf_cl,
            "FullFab_Cage_Clash": fab_cage_cl, "FullFab_NbrPreF_Clash": fab_nbrf_cl,
            "FullFab_MinClearance_A": round(min_clear, 2),
            "FullFab_60merSat_NbrFab_Clash": max_sat_cl,
            "Est_Max_Occupancy": occ_str
        })

out_csv = f"{OUT_DIR}/phase3_ab_accessibility_audit.csv"
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(audit_rows[0].keys()))
    w.writeheader(); w.writerows(audit_rows)

print(f"\n=== Phase 3 拥挤表面三大中和抗体可及性审计完成！已保存至 {out_csv} ===")
