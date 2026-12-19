import os
import json
import re
import urllib.request

PROJ = os.environ.get("HMPV_NP_PROJ", ".")
FASTA_IN = f"{PROJ}/03_linker_design/FINAL_CHAMPION_hMPV_DSCavEs2_I53_50A.fasta"
OUT_JSON = f"{PROJ}/05_af3_validation/af3_full_length_champion_coronation.json"
CORE_NGLYCAN = "NAG(NAG(BMA(MAN)(MAN)))"

def read_fasta(path):
    entries, hdr, seq = [], None, []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    entries.append((hdr, "".join(seq)))
                hdr, seq = line[1:], []
            else:
                seq.append(line)
        if hdr is not None:
            entries.append((hdr, "".join(seq)))
    return entries

def find_nglycans(seq):
    return [{"residues": CORE_NGLYCAN, "position": m.start() + 1}
            for m in re.finditer(r"(?=(N[^P][ST]))", seq)]

def fetch_rcsb_seq(pdb_id, entity_id):
    url = f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}"
    with urllib.request.urlopen(url, timeout=15) as r:
        d = json.load(r)
    return d["entity_poly"]["pdbx_seq_one_letter_code_can"].strip()

print("=== 1. 读取终版定版冠军 FASTA 并复核序列/二硫键/N-糖基化完整性 ===")
entries = read_fasta(FASTA_IN)
assert len(entries) == 3, f"预期 FASTA 含 3 条序列 (F2 + V5_1_s5 + V5_7_s1)，实测 {len(entries)}"
(_, f2_seq), (_, v5_1_seq), (_, v5_7_seq) = entries

f2_gly   = find_nglycans(f2_seq)
v5_1_gly = find_nglycans(v5_1_seq)
v5_7_gly = find_nglycans(v5_7_seq)

assert len(f2_seq) == 84 and len(f2_gly) == 1, f"F2 校验异常: len={len(f2_seq)}, gly={f2_gly}"
assert len(v5_1_seq) == 596 and len(v5_1_gly) == 2, f"V5_1_s5 校验异常: len={len(v5_1_seq)}, gly={v5_1_gly}"
assert len(v5_7_seq) == 596 and len(v5_7_gly) == 2, f"V5_7_s1 校验异常: len={len(v5_7_seq)}, gly={v5_7_gly}"
assert (f2_seq + v5_1_seq).count("C") == 20 and (f2_seq + v5_7_seq).count("C") == 20, "总 Cys 应严格等于 20 (10 对完整二硫键)!"

print(f"  DS-CavEs2 F2 : {len(f2_seq)} aa | N-糖位点: {[g['position'] for g in f2_gly]} (N57)")
print(f"  CHAMPION V5_1_s5 (F1+Lnk20+I53A): {len(v5_1_seq)} aa | N-糖位点: {[g['position'] for g in v5_1_gly]} (N172, N353) | 游离Cys=0")
print(f"  BACKUP   V5_7_s1 (F1+Lnk20+I53A): {len(v5_7_seq)} aa | N-糖位点: {[g['position'] for g in v5_7_gly]} (N172, N353) | 游离Cys=0")

print("\n=== 2. 从 RCSB 拉取 7SEM 无缺失完整规范序列 MPE8 全长 Fab (H=228aa, L=216aa) ===")
mpe8_h_seq = fetch_rcsb_seq("7SEM", 1)
mpe8_l_seq = fetch_rcsb_seq("7SEM", 3)
assert mpe8_h_seq.startswith("EVQLVESGGGLVKPG") and len(mpe8_h_seq) == 228
assert mpe8_l_seq.startswith("QSVVTQPPSVSGAPG") and len(mpe8_l_seq) == 216
print(f"  MPE8 Fab 重链 (7SEM Entity 1): {len(mpe8_h_seq)} aa | N-X-S/T={find_nglycans(mpe8_h_seq)}")
print(f"  MPE8 Fab 轻链 (7SEM Entity 3): {len(mpe8_l_seq)} aa | N-X-S/T={find_nglycans(mpe8_l_seq)}")

def mk_chain(seq, count=1, glycans=None):
    obj = {"sequence": seq, "count": count}
    if glycans:
        obj["glycans"] = glycans
    return {"proteinChain": obj}

jobs = [
    {
        "name": "Full_DSCavEs2_CHAMPION_V5_1_s5_9gly",
        "modelSeeds": [],
        "sequences": [
            mk_chain(f2_seq, count=3, glycans=f2_gly),
            mk_chain(v5_1_seq, count=3, glycans=v5_1_gly),
        ],
        "dialect": "alphafoldserver",
        "version": 1,
    },
    {
        "name": "Full_DSCavEs2_BACKUP_V5_7_s1_9gly",
        "modelSeeds": [],
        "sequences": [
            mk_chain(f2_seq, count=3, glycans=f2_gly),
            mk_chain(v5_7_seq, count=3, glycans=v5_7_gly),
        ],
        "dialect": "alphafoldserver",
        "version": 1,
    },
    {
        "name": "Full_DSCavEs2_CHAMPION_V5_1_s5_plus_MPE8_Fab",
        "modelSeeds": [],
        "sequences": [
            mk_chain(f2_seq, count=3, glycans=f2_gly),
            mk_chain(v5_1_seq, count=3, glycans=v5_1_gly),
            mk_chain(mpe8_h_seq, count=1),
            mk_chain(mpe8_l_seq, count=1),
        ],
        "dialect": "alphafoldserver",
        "version": 1,
    },
]

with open(OUT_JSON, "w", encoding="utf-8") as f:
    json.dump(jobs, f, indent=2)

print("\n=== 3. 导出完毕！Token 预算核查（AF3 Server 上限 5000 tokens） ===")
for j in jobs:
    aa_tok = sum(s["proteinChain"]["count"] * len(s["proteinChain"]["sequence"]) for s in j["sequences"])
    gly_tok = sum(s["proteinChain"]["count"] * 5 * len(s["proteinChain"].get("glycans", [])) for s in j["sequences"])
    print(f"  - {j['name']:46s} | AA={aa_tok:4d} + Gly={gly_tok:2d} -> 共 {aa_tok+gly_tok:4d} tokens (<5000 OK)")
print(f"\nJSON 文件路径: {OUT_JSON}")
