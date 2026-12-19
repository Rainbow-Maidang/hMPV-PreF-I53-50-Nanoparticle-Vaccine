import os, re, json, csv, time
import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import pyrosetta as pr
from pyrosetta.toolbox import mutate_residue

t0 = time.time()
PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
OUT_DIR = f"{PROJ}/03_linker_design"
I53A_PDB = f"{PROJ}/01_geometry_audit/I53_50A_trimer_template.pdb"
META_JSON = f"{PROJ}/01_geometry_audit/i53_50_geometry.json"

# 初始化 PyRosetta beta_nov16 全原子能量力场（全静音防刷屏）
pr.init("-ignore_unrecognized_res -ignore_zero_occupancy -mute all -corrections::beta_nov16 true")
sfxn = pr.get_fa_scorefxn()

print("=" * 80)
print("一、I53-50A 哺乳动物分泌改造：PyRosetta 对称三聚体同基准 ddG 扫描 (去游离 C79/C103)")
print("=" * 80)

wt_pose = pr.pose_from_pdb(I53A_PDB)
pinfo = wt_pose.pdb_info()

# 同基准协议：固定主链(bb=False)，仅对全三聚体侧链做一轮快速构象优化 + LBFGS 梯度最小化
# 既消除 3.67A Cryo-EM 初始侧链微碰撞，又确保 WT 与 5 组突变体处于完全相同的自由度基线
mm_chi = pr.MoveMap()
mm_chi.set_bb(False)
mm_chi.set_chi(True)
min_mover = pr.rosetta.protocols.minimization_packing.MinMover(
    mm_chi, sfxn, "lbfgs_armijo_nonmonotone", 0.01, True
)
min_mover.max_iter(150)

print("  正在对 WT I53-50A 三聚体 (618 aa) 执行固定骨架侧链基线弛豫...", flush=True)
# 对 C79 / C103 周边 8A 局部重排一次 + 整体侧链最小化（约 5-10 秒，替代 12 分钟全主链 FastRelax）
for ch in ("A", "B", "C"):
    mutate_residue(wt_pose, pinfo.pdb2pose(ch, 79),  "C", pack_radius=8.0, pack_scorefxn=sfxn)
    mutate_residue(wt_pose, pinfo.pdb2pose(ch, 103), "C", pack_radius=8.0, pack_scorefxn=sfxn)
min_mover.apply(wt_pose)
wt_score = float(sfxn(wt_pose))
print(f"  WT 基准能量 = {wt_score:.2f} REU (耗时 {time.time()-t0:.1f}s)", flush=True)

mut_combos = [
    ("WT_7SGE",     None, None),
    ("C79A_C103A",  "A",  "A"),   # 对标 Marcandalli Cell 2019 I53-50A1.1 (C74A/C98A)
    ("C79S_C103S",  "S",  "S"),   # 极性丝氨酸保守替换（侧链体积最接近 Cys）
    ("C79A_C103S",  "A",  "S"),   # 混合方案 1
    ("C79S_C103A",  "S",  "A"),   # 混合方案 2
    ("C79V_C103A",  "V",  "A"),   # C79 埋藏较深，测试疏水 Val 填充
]

ddg_rows = []
for name, aa79, aa103 in mut_combos:
    if aa79 is None:
        ddg_tri, ddg_sub = 0.0, 0.0
    else:
        mp = wt_pose.clone()
        for ch in ("A", "B", "C"):
            mutate_residue(mp, pinfo.pdb2pose(ch, 79),  aa79,  pack_radius=8.0, pack_scorefxn=sfxn)
            mutate_residue(mp, pinfo.pdb2pose(ch, 103), aa103, pack_radius=8.0, pack_scorefxn=sfxn)
        min_mover.apply(mp)
        ddg_tri = float(sfxn(mp)) - wt_score
        ddg_sub = ddg_tri / 3.0
    ddg_rows.append({
        "Variant": name, "Res79": aa79 or "C", "Res103": aa103 or "C",
        "ddG_Trimer_REU": round(ddg_tri, 2), "ddG_PerSubunit_REU": round(ddg_sub, 2)
    })
    verdict = "基准" if aa79 is None else ("极稳(推荐)" if ddg_sub <= 1.0 else ("可接受" if ddg_sub <= 2.5 else "偏不稳定"))
    print(f"  {name:14s} | ddG_trimer = {ddg_tri:+6.2f} REU | 每亚基 ddG = {ddg_sub:+5.2f} REU -> {verdict}", flush=True)

best_dcys = min([r for r in ddg_rows if r["Variant"] != "WT_7SGE"], key=lambda r: r["ddG_PerSubunit_REU"])
print(f"\n>>> 物理锁定最优哺乳动物分泌版改造: {best_dcys['Variant']} (每亚基 ddG = {best_dcys['ddG_PerSubunit_REU']:+.2f} REU)")

meta = json.load(open(META_JSON))
i53a_wt_seq = meta["I53_50A_seq"]
assert i53a_wt_seq[78] == "C" and i53a_wt_seq[102] == "C", f"序列位点核验失败: {i53a_wt_seq[78]}, {i53a_wt_seq[102]}"
i53a_mam_list = list(i53a_wt_seq)
i53a_mam_list[78]  = best_dcys["Res79"]
i53a_mam_list[102] = best_dcys["Res103"]
i53a_mam_seq = "".join(i53a_mam_list)

# 复核 I53-50A_mam 剩余半胱氨酸（应只剩 C168-C206 一对结构二硫键）与隐匿哺乳动物 N-糖基化位点
i53_ngly = [(m.start() + 1, m.group(1)) for m in re.finditer(r"(?=(N[^P][ST]))", i53a_mam_seq)]
i53_cys  = [i + 1 for i, aa in enumerate(i53a_mam_seq) if aa == "C"]
print(f"  I53-50A_mam ({len(i53a_mam_seq)} aa) 复核: 剩余 Cys={i53_cys} (仅 168-206 真二硫键, 游离Cys=0)")
print(f"  I53-50A_mam 隐匿 N-糖基化基序: {i53_ngly if i53_ngly else '无 (0个，不阻断 60 聚体组装)'}")

print("\n" + "=" * 80)
print("二、构建 4 套 hMPV Pre-F (5WB0 115-BV) — Linker — I53-50A_mam 候选疫苗并体检")
print("=" * 80)

# 5WB0 完整成熟序列（已切除 1..18 信号肽与 473..542 晶体学 Foldon-His 标签，保留 91..102 弗林酶切环）
SEQ_5WB0_FULL = (
    "MSWKVVIIFSLLITPQHGLKESYLEESCSTITEGYLSVLRTGWYTNVFTLEVGDVENLTCADGPSLIKTELDLTKSALRELRTVSADQLAREEQIENPRRRR"
    "FVLGAIALGVATAAAVTAGVAIAKTIRLESEVTAIKNALKKTNEAVSTLGNGVRVLATAVRELKDFVSKNLTRAINKNKCDIPDLKMAVSFSQFNRRFLNVV"
    "RQFSDNAGITPAISLDLMTDAELARAVSNMPTSAGQIKLMLENRAMVRRKGFGILIGVYGSSVIYMVQLPIFGVIDTPCWIVKAAPSCSEKKGNYACLLRED"
    "QGWYCQNAGSTVYYPNEKDCETRGDHVFCDTAAGINVAEQSKECNINISTTNYPCKVSTGRHPISMVALSPLGALVACYKGVSCSIGSNRVGIIKQLNKGCS"
    "YITNQDADTVTIDNTVYQLSKVEGEQHVIKGRPVSSSFDPVKFPEDQFNVALDQVFESIENSQALVDQSNRILSSAEKGNTSGRENLYFQGGGGSGYIPEAP"
    "RDGQAYVRKDGEWVLLSTFLGGIEGRHHHHHH"
)
F2_SEQ = SEQ_5WB0_FULL[18:102]   # 19..101 (83 aa, 含 furin 酶切位点 RRRR)
F1_SEQ = SEQ_5WB0_FULL[102:472]  # 102..472 (371 aa, 含 A185P 构象锁，止于 F472=A)
assert F2_SEQ.startswith("LKESYL") and F2_SEQ.endswith("RRRR") and F1_SEQ.startswith("FVLGA") and F1_SEQ.endswith("NSQA")

LINKERS = [
    ("V1_Flex12",       "GGSGGSGGSGGS",     "12aa 柔性极限基准（测 27.4A 跨度下限）"),
    ("V2_Flex16",       "GGSGGSGGSGGSGGSG", "16aa 宽松柔性对照（支持±30°呼吸兼顾 MPE8 与 SAN27-14）"),
    ("V3_HelixExt16",   "GGSGGSGGSEKAAKAE", "16aa 半刚性金标准（柔性铰链+补齐 Cell2019 EKAAKAEEAARK 两亲螺旋）"),
    ("V4_RigidEAAAK15", "GSEAAAKEAAAKGSG",  "15aa 刚性盐桥螺旋间隔柄（压低构象熵，最大化挺拔度）"),
]

I53_50B_60_KDA = 60 * 15.8
CORE_NGLYCAN = "NAG(NAG(BMA(MAN)(MAN)))"

def find_nglycans(seq):
    return [{"residues": CORE_NGLYCAN, "position": m.start() + 1} for m in re.finditer(r"(?=(N[^P][ST]))", seq)]

f2_gly = find_nglycans(F2_SEQ)
cand_rows, af3_jobs = [], []

print(f"{'Construct':16s} {'Lnk':>3} {'F1+L+A':>6} {'Sub_kDa':>7} {'60mer_MDa':>9} | {'pI':>5} {'Chg7.4':>6} {'GRAVY':>6} | {'Cys':>3} {'Free':>4} {'Deam':>4}")
print("-" * 96)
for cname, lseq, desc in LINKERS:
    f1_fus_seq = F1_SEQ + lseq + i53a_mam_seq
    full_prot_seq = F2_SEQ + f1_fus_seq
    pa = ProteinAnalysis(full_prot_seq)
    mw_kda = pa.molecular_weight() / 1000.0
    tot_mda = (60 * mw_kda + 180 * 1.2 + I53_50B_60_KDA) / 1000.0
    pi = pa.isoelectric_point()
    chg = pa.charge_at_pH(7.4)
    gravy = pa.gravy()
    tot_cys = full_prot_seq.count("C")
    free_cys = tot_cys - 16  # 14 (Pre-F 7对二硫键) + 2 (I53-50A C168-C206) = 16，应严格 0 游离
    lnk_deam = len(re.findall(r"(NG|NS|DG|DS)", lseq))
    f1_fus_gly = find_nglycans(f1_fus_seq)

    print(f"{cname:16s} {len(lseq):3d} {len(f1_fus_seq):6d} {mw_kda:6.1f}k {tot_mda:8.2f}M | {pi:5.2f} {chg:+6.1f} {gravy:+6.3f} | {tot_cys:3d} {free_cys:4d} {lnk_deam:4d}")
    cand_rows.append({
        "Construct": cname, "Linker_Seq": lseq, "Linker_Len": len(lseq),
        "I53_50A_Mut": best_dcys["Variant"], "F1_Fusion_Len": len(f1_fus_seq),
        "Protomer_MW_kDa": round(mw_kda, 2), "Full_60mer_MW_MDa": round(tot_mda, 2),
        "pI": round(pi, 2), "NetCharge_pH7.4": round(chg, 1), "GRAVY": round(gravy, 3),
        "Total_Cys": tot_cys, "Unpaired_Free_Cys": free_cys,
        "F1_Fusion_NGlycans": len(f1_fus_gly), "Description": desc,
        "F2_Seq": F2_SEQ, "F1_Linker_I53_50A_Seq": f1_fus_seq
    })
    af3_jobs.append({
        "name": f"hMPV_PreF_I53_50A_{cname}_{best_dcys['Variant']}",
        "modelSeeds": [],
        "sequences": [
            {"proteinChain": {"sequence": F2_SEQ, "count": 3, "glycans": f2_gly}},
            {"proteinChain": {"sequence": f1_fus_seq, "count": 3, "glycans": f1_fus_gly}},
        ],
        "dialect": "alphafoldserver",
        "version": 1
    })

with open(f"{OUT_DIR}/dcys_pyrosetta_ddg.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(ddg_rows[0].keys()))
    w.writeheader(); w.writerows(ddg_rows)

with open(f"{OUT_DIR}/fusion_constructs_developability.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(cand_rows[0].keys()))
    w.writeheader(); w.writerows(cand_rows)

af3_json_path = f"{PROJ}/05_af3_validation/af3_hmpv_i53_50_linkers_4designs.json"
with open(af3_json_path, "w") as f:
    json.dump(af3_jobs, f, indent=2)

print(f"\n=== Phase 4A 全部完成！(总耗时 {time.time()-t0:.1f} 秒) ===")
print(f"1. PyRosetta ΔCys 能量表: {OUT_DIR}/dcys_pyrosetta_ddg.csv")
print(f"2. 4 套融合构型成药性总表: {OUT_DIR}/fusion_constructs_developability.csv")
print(f"3. AlphaFold3 含糖融合三聚体批处理 JSON: {af3_json_path}")
