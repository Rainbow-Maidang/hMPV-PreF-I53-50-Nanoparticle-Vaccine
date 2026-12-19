import os, json, math
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Structure, Model, Chain

PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
OUT_DIR = f"{PROJ}/01_geometry_audit"
I53_CIF = f"{PROJ}/raw_pdbs/7SGE-assembly1.cif"
PREF_PDB1 = f"{PROJ}/raw_pdbs/5WB0.pdb1"
AB_CIFS = {
    "7TL0_MPE8_SAN32": f"{PROJ}/raw_pdbs/7TL0.cif",
    "7TJQ_SAN27_14":   f"{PROJ}/raw_pdbs/7TJQ.cif",
}

AA3TO1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
    "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
    "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"
}

def cluster_subunits(chains_info, ca_cutoff=8.0, min_contacts=12):
    """按专性界面 CA 接触对数 (<8A 且 >=12 对) 聚类，精确区分寡聚体内部界面(24~40对)与邻体擦边(<=4对)"""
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
                adj[i].append(j)
                adj[j].append(i)
    visited = [False] * n
    clusters = []
    for i in range(n):
        if visited[i]:
            continue
        comp, stack = [], [i]
        visited[i] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if not visited[v]:
                    visited[v] = True
                    stack.append(v)
        clusters.append(sorted(comp))
    return clusters

def save_clean_oligomer(chain_objs, out_pdb):
    """把指定寡聚体按 A,B,C... 重命名链号保存为干净模板 PDB"""
    s_out = Structure.Structure("olig")
    m_out = Model.Model(0)
    s_out.add(m_out)
    for idx, ch in enumerate(chain_objs):
        new_ch = Chain.Chain(chr(ord("A") + idx))
        for res in ch:
            if res.id[0] == " " and res.resname in AA3TO1:
                new_ch.add(res.copy())
        m_out.add(new_ch)
    io = PDBIO()
    io.set_structure(s_out)
    io.save(out_pdb)

print("=" * 78)
print("一、I53-50 完整 120 亚基纳米笼（7SGE-assembly1.cif）对称与几何体检")
print("=" * 78)

cif_parser = MMCIFParser(QUIET=True)
s_i53 = cif_parser.get_structure("i53_50", I53_CIF)
m0 = s_i53[0]

groups = {}
all_heavy_i53 = []
for ch in m0:
    res_list = [r for r in ch if r.id[0] == " " and r.resname in AA3TO1 and "CA" in r]
    if len(res_list) < 50:
        continue
    seq = "".join(AA3TO1[r.resname] for r in res_list)
    ca = np.array([r["CA"].coord for r in res_list])
    heavy = np.array([a.coord for r in res_list for a in r if a.element != "H"])
    all_heavy_i53.append(heavy)
    sig = seq[25:45]
    groups.setdefault(sig, []).append({
        "id": ch.id, "obj": ch, "res": res_list, "seq": seq,
        "r_start": res_list[0].id[1], "r_end": res_list[-1].id[1],
        "ca": ca, "heavy": heavy, "centroid": ca.mean(axis=0),
        "n_ca": res_list[0]["CA"].coord, "c_ca": res_list[-1]["CA"].coord,
    })

all_heavy_i53 = np.vstack(all_heavy_i53)
cage_center = all_heavy_i53.mean(axis=0)
cage_radii = np.linalg.norm(all_heavy_i53 - cage_center, axis=1)
print(f"纳米笼总蛋白链数: {sum(len(v) for v in groups.values())} | 组分种类: {len(groups)}")
print(f"纳米笼球心坐标 O: ({cage_center[0]:.2f}, {cage_center[1]:.2f}, {cage_center[2]:.2f}) A")
print(f"纳米笼内腔直径 D_inner = {2*cage_radii.min()/10:.2f} nm | 外壳直径 D_outer = {2*cage_radii.max()/10:.2f} nm")

trimer_group, pentamer_group = None, None
trimer_clusters, pentamer_clusters = None, None
for sig, glist in groups.items():
    cl = cluster_subunits(glist, ca_cutoff=8.0, min_contacts=12)
    sizes = sorted(set(len(c) for c in cl))
    sample = glist[0]
    r_n = np.mean([np.linalg.norm(x["n_ca"] - cage_center) for x in glist])
    r_c = np.mean([np.linalg.norm(x["c_ca"] - cage_center) for x in glist])
    print(f"\n  组分 [{sig[:10]}...]: {len(glist)} 链 -> 聚出 {len(cl)} 个寡聚体 (每体含 {sizes} 链)")
    print(f"    链长={len(sample['seq'])} aa | 编号={sample['r_start']}..{sample['r_end']}")
    print(f"    N端距球心均值 r_N = {r_n:.2f} A ({r_n/10:.2f} nm) | C端距球心均值 r_C = {r_c:.2f} A ({r_c/10:.2f} nm)")
    print(f"    -> 朝向判定: {'N端朝球外（完美抗原融合锚点！）' if r_n > r_c else 'C端朝球外'}")
    if len(cl) == 20 and sizes == [3]:
        trimer_group, trimer_clusters = glist, cl
    elif len(cl) == 12 and sizes == [5]:
        pentamer_group, pentamer_clusters = glist, cl

assert trimer_group is not None and pentamer_group is not None, "未能同时识别出 20 个三聚体和 12 个五聚体！"

axes_c3, n_centers, n_tri_sides, n_tri_rads, r_n_axial_list = [], [], [], [], []
for comp in trimer_clusters:
    subs = [trimer_group[idx] for idx in comp]
    n_pts = np.array([s["n_ca"] for s in subs])
    t_cent = np.mean([s["centroid"] for s in subs], axis=0)
    ax = t_cent - cage_center
    ax = ax / np.linalg.norm(ax)
    axes_c3.append(ax)
    n_cent = n_pts.mean(axis=0)
    n_centers.append(n_cent)
    r_n_axial_list.append(float(np.dot(n_cent - cage_center, ax)))
    sides = [np.linalg.norm(n_pts[i] - n_pts[j]) for i in range(3) for j in range(i+1, 3)]
    n_tri_sides.extend(sides)
    n_tri_rads.append(float(np.mean(np.linalg.norm(n_pts - n_cent, axis=1))))

axes_c3 = np.array(axes_c3)
n_centers = np.array(n_centers)
nn_angles, nn_dists = [], []
for i in range(20):
    angs = sorted([math.degrees(math.acos(np.clip(np.dot(axes_c3[i], axes_c3[j]), -1, 1))) for j in range(20) if j != i])
    dists = sorted([np.linalg.norm(n_centers[i] - n_centers[j]) for j in range(20) if j != i])
    nn_angles.extend(angs[:3])
    nn_dists.extend(dists[:3])

r_n_axial = float(np.mean(r_n_axial_list))
R_N = float(np.mean(n_tri_rads))
alpha_deg = float(np.mean(nn_angles))
d_nn_n_nm = float(np.mean(nn_dists)) / 10.0

print(f"\n[I53-50A 20个三聚体核心几何参数]")
print(f"  单个三聚体 N端(res {trimer_group[0]['r_start']}) CA-CA 边长: {np.mean(n_tri_sides):.2f} ± {np.std(n_tri_sides):.2f} A")
print(f"  单个三聚体 N端外接圆半径 R_N  = {R_N:.2f} A")
print(f"  N端平面距纳米笼球心径向高度 r_N_axial = {r_n_axial:.2f} A ({r_n_axial/10:.2f} nm)")
print(f"  相邻三重对称轴实测夹角 alpha  = {alpha_deg:.2f}° (正二十面体理论值 41.81°)")
print(f"  相邻两个 I53-50A 三聚体 N端中心距 = {d_nn_n_nm:.2f} nm")

save_clean_oligomer([trimer_group[i]["obj"] for i in trimer_clusters[0]], f"{OUT_DIR}/I53_50A_trimer_template.pdb")
save_clean_oligomer([pentamer_group[i]["obj"] for i in pentamer_clusters[0]], f"{OUT_DIR}/I53_50B_pentamer_template.pdb")

print("\n" + "=" * 78)
print("二、hMPV Pre-F 完整三聚体（5WB0.pdb1）尺寸剖面 & C3-to-C3 第一性原理融合计算")
print("=" * 78)

pdb_parser = PDBParser(QUIET=True)
s_pref = pdb_parser.get_structure("pref", PREF_PDB1)
tri_models = list(s_pref.get_models())
assert len(tri_models) == 3, f"5WB0.pdb1 应包含 3 个原体模型，实测 {len(tri_models)}"

c_pts, apex_pts, pref_heavy, gly_pts = [], [], [], []
for m in tri_models:
    res_f = [r for ch in m for r in ch if r.id[0] == " " and r.resname in AA3TO1 and "CA" in r]
    last_r = max(res_f, key=lambda r: r.id[1])
    c_pts.append(last_r["CA"].coord)
    for r in res_f:
        if r.id[1] == 190:
            apex_pts.append(r["CA"].coord)
        if r.id[1] in (57, 172, 353):
            gly_pts.append((r.id[1], r["CA"].coord))
        for a in r:
            if a.element != "H":
                pref_heavy.append(a.coord)

c_pts = np.array(c_pts)
pref_heavy = np.array(pref_heavy)
c_bot = c_pts.mean(axis=0)
c_top = np.mean(apex_pts, axis=0)
pref_ax = (c_top - c_bot) / np.linalg.norm(c_top - c_bot)

R_C = float(np.mean(np.linalg.norm(c_pts - c_bot, axis=1)))
c_sides = [np.linalg.norm(c_pts[i] - c_pts[j]) for i in range(3) for j in range(i+1, 3)]

rel = pref_heavy - c_bot
h_vals = rel @ pref_ax
w_vals = np.linalg.norm(rel - np.outer(h_vals, pref_ax), axis=1)
H_pref = float(h_vals.max() - h_vals.min())
W_max = float(w_vals.max())

print(f"Pre-F C端(F472) CA-CA 边长: {np.mean(c_sides):.2f} A | 外接圆半径 R_C = {R_C:.2f} A")
print(f"Pre-F 三聚体总高度 H = {H_pref:.2f} A ({H_pref/10:.2f} nm) | 最大横向半宽 W_max = {W_max:.2f} A (全宽 {2*W_max/10:.2f} nm)")
print("\n[Pre-F 沿 C3 轴分层横向半宽剖面（判断哪里最宽、最易与邻近三聚体撞车）]")
sin_half = math.sin(math.radians(alpha_deg / 2.0))
for h0 in range(-10, int(h_vals.max()) + 10, 15):
    mask = (h_vals >= h0) & (h_vals < h0 + 15)
    if mask.any():
        wm = w_vals[mask].max()
        print(f"  高度 h = [{h0:3d}, {h0+15:3d}) A | 最大半宽 W = {wm:5.2f} A (全宽 {2*wm:5.2f} A)")

print("\n[天然 N-糖基化位点在 Pre-F 上的轴向高度与半宽]")
for rn in (57, 172, 353):
    pts_g = np.array([p for rnum, p in gly_pts if rnum == rn])
    rel_g = pts_g - c_bot
    hg = float(np.mean(rel_g @ pref_ax))
    wg = float(np.mean(np.linalg.norm(rel_g - np.outer(rel_g @ pref_ax, pref_ax), axis=1)))
    print(f"  N{rn:3d} 糖基化锚点: 轴向高度 h = {hg:5.1f} A | 径向半宽 w = {wg:5.1f} A")

dR = abs(R_N - R_C)
print("\n" + "=" * 78)
print("三、C3-to-C3 融合第一性原理计算（Linker 最小长度 + 临界不撞车抬升高度 + BCR 交联距）")
print("=" * 78)
print(f"1. 径向失配 dR = |R_N ({R_N:.2f} A) - R_C ({R_C:.2f} A)| = {dR:.2f} A")

print("\n2. 正二十面体圆锥堆叠不等式：W(h) + margin <= (r_N_axial + dZ + h) * sin(20.91°)")
for label, margin in [
    ("纯蛋白刚性不碰撞下限 (margin=0A)", 0.0),
    ("给糖链留出基础防缠绕间隙 (margin=10A)", 10.0),
    ("给侧面中和抗体留出宽松入口 (margin=18A)", 18.0),
]:
    req_dz = np.max((w_vals + margin) / sin_half - r_n_axial - h_vals)
    req_dz_clamped = max(6.0, float(req_dz))
    span_dist = math.hypot(dR, req_dz_clamped)
    min_linker_aa = math.ceil(span_dist / 2.8)
    r_apex = r_n_axial + req_dz_clamped + float(h_vals.max())
    d_apex_nn_nm = (2.0 * r_apex * sin_half) / 10.0
    d_particle_nm = (2.0 * r_apex) / 10.0
    print(f"   - {label}:")
    print(f"       理论临界抬升 dZ >= {req_dz:5.1f} A (取设计值 {req_dz_clamped:4.1f} A) | 接头直线跨度 = {span_dist:.1f} A (~至少 {min_linker_aa} aa)")
    print(f"       组装后总直径 = {d_particle_nm:.1f} nm | 相邻 Pre-F 顶端中心距 = {d_apex_nn_nm:.2f} nm")

print("\n" + "=" * 78)
print("四、中和抗体复合物结构摸底（供 Phase 4 拥挤表面可及性审计）")
print("=" * 78)
for name, cpath in AB_CIFS.items():
    st = cif_parser.get_structure(name, cpath)
    print(f"  {name} ({os.path.basename(cpath)}):")
    for ch in st[0]:
        rlist = [r for r in ch if r.id[0] == " " and r.resname in AA3TO1 and "CA" in r]
        if len(rlist) >= 30:
            print(f"    Chain {ch.id}: {len(rlist):3d} aa ({rlist[0].id[1]}..{rlist[-1].id[1]})")

meta = {
    "cage_center": cage_center.tolist(),
    "D_inner_nm": round(float(2 * cage_radii.min() / 10), 2),
    "D_outer_nm": round(float(2 * cage_radii.max() / 10), 2),
    "I53_50A_len": len(trimer_group[0]["seq"]),
    "I53_50A_res_range": [int(trimer_group[0]["r_start"]), int(trimer_group[0]["r_end"])],
    "I53_50A_seq": trimer_group[0]["seq"],
    "I53_50B_len": len(pentamer_group[0]["seq"]),
    "R_N_A": round(R_N, 2),
    "r_N_axial_A": round(r_n_axial, 2),
    "alpha_deg": round(alpha_deg, 2),
    "d_nn_I53_50A_nm": round(d_nn_n_nm, 2),
    "PreF_R_C_A": round(R_C, 2),
    "PreF_H_A": round(H_pref, 2),
    "PreF_W_max_A": round(W_max, 2),
    "radial_mismatch_dR_A": round(dR, 2),
}
with open(f"{OUT_DIR}/i53_50_geometry.json", "w") as f:
    json.dump(meta, f, indent=2)
print(f"\n已保存几何体检元数据 -> {OUT_DIR}/i53_50_geometry.json")
print(f"已导出单模板 PDB -> I53_50A_trimer_template.pdb & I53_50B_pentamer_template.pdb")
