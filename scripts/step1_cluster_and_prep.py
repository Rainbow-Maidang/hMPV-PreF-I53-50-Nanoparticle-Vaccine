import csv
import json
import os
import sys
import numpy as np
from Bio.PDB import PDBParser, Superimposer

PROJ = "/data/wzt/projects/hmpv_i53_50_vaccine"
V2_DIR = f"{PROJ}/03_linker_design/rfdiff_c3_tripod_v2"
MPNN_WORK = f"{V2_DIR}/02_mpnn"
REF_PDB = f"{V2_DIR}/junction_c3_fullI53A.pdb"
AUDIT_CSV = f"{V2_DIR}/v2_backbone_audit.csv"

AA3TO1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}

parser = PDBParser(QUIET=True)
st_ref = parser.get_structure("ref", REF_PDB)
ref_ca = [r["CA"] for ch in st_ref[0] for r in ch if r.id[0] == " " and "CA" in r]

with open(AUDIT_CSV) as f:
    audit_rows = [r for r in csv.DictReader(f) if r["Status"].startswith("PASS")]

# 加载每条通过骨架并精确对齐到统一 C3 参考系，提取接头 Cα 坐标用于成对构象聚类
aligned_lnk = {}
structures = {}
for row in audit_rows:
    name = row["Design"]
    fp = f"{V2_DIR}/01_backbones/{name}.pdb"
    st = parser.get_structure(name, fp)
    all_res = [r for ch in st[0] for r in ch if r.id[0] == " " and "CA" in r]
    sub_res = [all_res[k * 246 : (k + 1) * 246] for k in range(3)]
    sub_fixed_ca = [
        [r["CA"] for r in sub_res[k][0:20]] + [r["CA"] for r in sub_res[k][40:246]]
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
    # 保存 3 条对称链各自的 20 aa 接头 Cα 坐标，比较时考虑 C3 循环等价性
    aligned_lnk[name] = [np.array([r["CA"].coord for r in sub_res[k][20:40]]) for k in range(3)]
    structures[name] = sub_res

def sym_linker_rmsd(a_chains, b_chains):
    """计算两条 C3 骨架接头区在 3 种 C3 循环对齐下的最小 Cα RMSD (A)"""
    best = 999.0
    a_cat = np.vstack(a_chains)
    for shift in range(3):
        b_cat = np.vstack([b_chains[(k + shift) % 3] for k in range(3)])
        d = np.sqrt(np.mean(np.sum((a_cat - b_cat) ** 2, axis=1)))
        if d < best:
            best = float(d)
    return best

names = [r["Design"] for r in audit_rows]
print("8 条通过骨架的接头区成对 Cα RMSD 矩阵 (A):")
print("                " + " ".join(f"{n[-2:]:>6s}" for n in names))
rmsd_mat = {}
for n1 in names:
    vals = []
    for n2 in names:
        v = sym_linker_rmsd(aligned_lnk[n1], aligned_lnk[n2])
        rmsd_mat[(n1, n2)] = v
        vals.append(f"{v:6.2f}")
    print(f"{n1:15s} " + " ".join(vals))

# 贪心去冗余挑选：按审计总分从高到低，优先挑彼此接头 RMSD >= 1.5 A 的独立构象家族代表，补足 4 条
selected = []
for n in names:
    if all(rmsd_mat[(n, s)] >= 1.5 for s in selected):
        selected.append(n)
    if len(selected) == 4:
        break
for n in names:
    if n not in selected and len(selected) < 4:
        selected.append(n)

print(f"\n>>> 已锁定 Top 4 差异化代表骨架进入 C3-Tied SolubleMPNN: {selected}")

# 规范化写出 3 链 (A/B/C, 每链 1..246) 输入 PDB，并同步将 I53-50A 的 C79 (pos 119) 与 C103 (pos 143) 突变为 ALA
# 同时生成 ProteinMPNN 所需的单行固定位点字典 fixed_positions.jsonl（锁定 1..20 茎段 + 41..246 完整 I53-50A）
fixed_pos = list(range(1, 21)) + list(range(41, 247))
fixed_dict = {}
chain_labels = ["A", "B", "C"]
ref_stalk_seq = None
ref_i53a_mam_seq = None

for name in selected:
    sub_res = structures[name]
    out_pdb = f"{MPNN_WORK}/in_pdbs/{name}.pdb"
    atom_serial = 1
    lines = []
    for c_idx, ch_id in enumerate(chain_labels):
        seq_chars = []
        for pos1, res in enumerate(sub_res[c_idx], start=1):
            rname = res.get_resname().strip()
            # 在 I53-50A 第 79 位 (链内编号 40+79=119) 和第 103 位 (40+103=143) 执行去游离半胱氨酸改造 C79A/C103A
            if pos1 in (119, 143):
                rname = "ALA"
                keep_atoms = ("N", "CA", "C", "O", "CB")
            else:
                keep_atoms = ("N", "CA", "C", "O", "CB")
            seq_chars.append(AA3TO1.get(rname, "G"))
            for aname in keep_atoms:
                if aname in res:
                    at = res[aname]
                    x, y, z = at.coord
                    elem = aname[0]
                    lines.append(
                        f"ATOM  {atom_serial:5d}  {aname:<3s} {rname:>3s} {ch_id}{pos1:4d}    "
                        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           {elem:>1s}\n"
                    )
                    atom_serial += 1
        lines.append("TER\n")
        if c_idx == 0:
            full_s = "".join(seq_chars)
            ref_stalk_seq = full_s[:20]
            ref_i53a_mam_seq = full_s[40:]
    lines.append("END\n")
    with open(out_pdb, "w") as f:
        f.writelines(lines)
    fixed_dict[name] = {ch: fixed_pos for ch in chain_labels}

# 核对参考固定序列：确保 I53-50A 严格只剩 C168 和 C206（1 对内源二硫键，0 游离 Cys）
i53_cys = [i + 1 for i, aa in enumerate(ref_i53a_mam_seq) if aa == "C"]
assert len(ref_stalk_seq) == 20 and "C" not in ref_stalk_seq, f"茎段异常: {ref_stalk_seq}"
assert len(ref_i53a_mam_seq) == 206 and i53_cys == [168, 206], f"I53-50A Cys 异常: {i53_cys}"

with open(f"{MPNN_WORK}/fixed_positions.jsonl", "w") as f:
    f.write(json.dumps(fixed_dict) + "\n")

with open(f"{MPNN_WORK}/meta_refs.json", "w") as f:
    json.dump({
        "selected": selected,
        "stalk_seq": ref_stalk_seq,
        "i53a_mam_seq": ref_i53a_mam_seq,
    }, f, indent=2)

print(f"[核验通过] 固定茎段 (20aa): {ref_stalk_seq} (Cys=0)")
print(f"[核验通过] 固定 I53-50A_C79A_C103A (206aa): 剩余 Cys={i53_cys} (仅 168-206 二硫键，0 游离 Cys)")
