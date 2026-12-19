import csv, glob, io, json, math, os, zipfile
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, Superimposer

PROJ = os.environ.get("HMPV_NP_PROJ", ".")
ZIP_DIR = f"{PROJ}/05_af3_validation/full_length_zips"
OUT_CSV = f"{PROJ}/05_af3_validation/phase5b_full_length_af3_diagnostic.csv"

cif_p = MMCIFParser(QUIET=True)
pdb_p = PDBParser(QUIET=True)

# 加载 3 套实验晶体参考：Pre-F (5WB0), Post-F (5L1X), I53-50A (7SGE)
s_pref = pdb_p.get_structure("5wb0", f"{PROJ}/raw_pdbs/5WB0.pdb1")
pref_ca = {r.id[1]: r["CA"] for ch in list(s_pref.get_models())[0] for r in ch if r.id[0] == " " and "CA" in r}

s_post = pdb_p.get_structure("5l1x", f"{PROJ}/raw_pdbs/5L1X.pdb")
post_ch = max(list(s_post[0]), key=lambda c: len([r for r in c if r.id[0] == " " and "CA" in r]))
post_ca = {r.id[1]: r["CA"] for r in post_ch if r.id[0] == " " and "CA" in r}

s_i53 = pdb_p.get_structure("i53", f"{PROJ}/01_geometry_audit/I53_50A_trimer_template.pdb")
i53_ref_chs = [[r["CA"] for r in s_i53[0][c] if r.id[0] == " " and "CA" in r] for c in ["A", "B", "C"]]

def get_res(ch):
    return [r for r in ch if r.id[0] == " " and "CA" in r]

rows = []
for zp in sorted(glob.glob(f"{ZIP_DIR}/*.zip")):
    bn = os.path.basename(zp).replace(".zip", "")
    has_ab = "mpe8" in bn.lower()
    with zipfile.ZipFile(zp) as zf:
        names = zf.namelist()
        for mi in range(5):
            sn = [n for n in names if f"summary_confidences_{mi}.json" in n][0]
            mn = [n for n in names if f"model_{mi}.cif" in n][0]
            sc = json.loads(zf.read(sn))
            cp = np.array(sc["chain_pair_iptm"])
            m = cif_p.get_structure(f"m{mi}", io.StringIO(zf.read(mn).decode()))[0]

            f1_chs = [get_res(m[c]) for c in ["D", "E", "F"]]
            # 1. F1 单链 CA RMSD vs Pre-F (5WB0) 与 Post-F (5L1X)
            a_pre, b_pre, a_pos, b_pos = [], [], [], []
            for k, r in enumerate(f1_chs[0][:370]):
                rn = 103 + k
                if rn in pref_ca: a_pre.append(pref_ca[rn]); b_pre.append(r["CA"])
                if rn in post_ca: a_pos.append(post_ca[rn]); b_pos.append(r["CA"])
            s1 = Superimposer(); s1.set_atoms(a_pre, b_pre)
            s2 = Superimposer(); s2.set_atoms(a_pos, b_pos)

            # 2. I53-50A 单链 & 三聚体 CA RMSD vs 7SGE
            af3_i53 = [[r["CA"] for r in ch[390:]] for ch in f1_chs]
            sup_mono = Superimposer(); sup_mono.set_atoms(i53_ref_chs[0], af3_i53[0])
            best_i53_tri = min(
                (lambda sup, a, b: (sup.set_atoms(a, b), float(sup.rms))[1])(
                    Superimposer(), [a for ch in i53_ref_chs for a in ch], [a for i in perm for a in af3_i53[i]]
                ) for perm in [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
            )

            # 3. 关键工程二硫键 T127C-N153C、T365C-V463C 及 I53-50A C168-C206 SG-SG 实测距离
            d_127_153 = float(np.linalg.norm(f1_chs[0][127-103]["SG"].coord - f1_chs[0][153-103]["SG"].coord))
            d_365_463 = float(np.linalg.norm(f1_chs[0][365-103]["SG"].coord - f1_chs[0][463-103]["SG"].coord))
            d_i53_ss  = float(np.linalg.norm(f1_chs[0][390+167]["SG"].coord - f1_chs[0][390+205]["SG"].coord))

            # 4. C端茎部 F472 三角形边长（Pre-F=14.3A vs Post-F 6HB=~22.5A）与 AI Linker pLDDT、同轴倾角
            p472 = [ch[369]["CA"].coord for ch in f1_chs]
            f472_side = float(np.mean([np.linalg.norm(p472[i]-p472[j]) for i in range(3) for j in range(i+1,3)]))
            lnk_plddt = float(np.mean([r["CA"].bfactor for ch in f1_chs for r in ch[370:390]]))

            i53_c = np.mean([ch[595]["CA"].coord for ch in f1_chs], axis=0)
            i53_n = np.mean([ch[390]["CA"].coord for ch in f1_chs], axis=0)
            ax_i53 = (i53_n - i53_c); ax_i53 /= np.linalg.norm(ax_i53)
            pf_bot = np.mean(p472, axis=0)
            pf_top = np.mean([ch[190-103]["CA"].coord for ch in f1_chs], axis=0)
            ax_pf = (pf_top - pf_bot); ax_pf /= np.linalg.norm(ax_pf)
            tilt_deg = math.degrees(math.acos(np.clip(np.dot(ax_i53, ax_pf), -1, 1)))

            ab_iptm = round(float(cp[6:8, :6].max()), 3) if has_ab else ""
            rows.append({
                "Job": bn, "Model": f"m{mi}",
                "Global_ipTM": round(float(sc["iptm"]), 3),
                "Ranking_Score": round(float(sc["ranking_score"]), 3),
                "F1_vs_PreF_RMSD_A": round(float(s1.rms), 2),
                "F1_vs_PostF_RMSD_A": round(float(s2.rms), 2),
                "DS_127_153_SG_A": round(d_127_153, 2),
                "DS_365_463_SG_A": round(d_365_463, 2),
                "I53_168_206_SG_A": round(d_i53_ss, 2),
                "F472_TriSide_A": round(f472_side, 2),
                "I53_Mono_RMSD_A": round(float(sup_mono.rms), 2),
                "I53_Trimer_RMSD_A": round(best_i53_tri, 2),
                "Linker20_pLDDT": round(lnk_plddt, 1),
                "C3_Tilt_deg": round(tilt_deg, 2),
                "MPE8_vs_Trimer_ipTM": ab_iptm,
                "AF3_State": "Post-F_Collapse(MSA_Bias)" if s2.rms < 2.0 else "Other"
            })

with open(OUT_CSV, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

print(f"=== 全长含糖 AF3 诊断表已保存 ({len(rows)} 模型): {OUT_CSV} ===")
print(f"{'Job':42s} {'m':>2} | {'vsPreF':>6} {'vsPostF':>7} | {'SS127':>6} {'SS365':>6} {'I53SS':>5} | {'F472':>5} {'I53Tri':>6} {'Tilt':>5} {'MPE8':>5}")
print("-" * 116)
for r in rows:
    print(f"{r['Job'][:42]:42s} {r['Model']:>2} | {r['F1_vs_PreF_RMSD_A']:5.1f}A {r['F1_vs_PostF_RMSD_A']:6.2f}A | {r['DS_127_153_SG_A']:5.1f}A {r['DS_365_463_SG_A']:5.1f}A {r['I53_168_206_SG_A']:4.2f}A | {r['F472_TriSide_A']:4.1f}A {r['I53_Trimer_RMSD_A']:5.2f}A {r['C3_Tilt_deg']:4.1f}° {str(r['MPE8_vs_Trimer_ipTM']):>5s}")
