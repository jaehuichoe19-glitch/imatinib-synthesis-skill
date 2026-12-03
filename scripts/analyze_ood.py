import json, os
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from drfp import DrfpEncoder

XLSX = r"drfp\data\Dreher_and_Doyle_input_data.xlsx"
AMINE = "Cc1ccc(N)cc1"
PD = "O=S(=O)(O[Pd]1~[NH2]C2C=CC=CC=2C2C=CC=CC1=2)C(F)(F)F"
CACHE = r"results\drfp_X.npy"

_c = {}
def couple(s):
    if s in _c:
        return _c[s]
    ah = Chem.MolFromSmiles(s)
    am = Chem.MolFromSmiles(AMINE)
    res = None
    if ah is not None:
        hal = car = None
        for a in ah.GetAtoms():
            if a.GetSymbol() in ("F", "Cl", "Br", "I") and a.GetDegree() == 1 and a.GetNeighbors()[0].GetIsAromatic():
                hal, car = a.GetIdx(), a.GetNeighbors()[0].GetIdx()
                break
        if hal is not None:
            n = next(a.GetIdx() for a in am.GetAtoms() if a.GetSymbol() == "N")
            rw = Chem.RWMol(Chem.CombineMols(ah, am))
            rw.AddBond(car, ah.GetNumAtoms() + n, Chem.BondType.SINGLE)
            rw.RemoveAtom(hal)
            mm = rw.GetMol()
            try:
                Chem.SanitizeMol(mm)
                res = Chem.MolToSmiles(mm)
            except Exception:
                res = None
    _c[s] = res
    return res

df = pd.read_excel(XLSX, sheet_name="FullCV_01")
rxns, y = [], []
for _, r in df.iterrows():
    p = couple(str(r["Aryl halide"]))
    if p is None:
        continue
    rxns.append(str(r["Aryl halide"]) + "." + AMINE + "." + PD + "." + str(r["Ligand"]) + "." + str(r["Base"]) + "." + str(r["Additive"]) + ">>" + p)
    y.append(float(r["Output"]))
y = np.array(y)

if os.path.exists(CACHE):
    X = np.load(CACHE)
    print("지문 캐시 사용")
else:
    print("지문 생성 중...")
    X = np.array(DrfpEncoder.encode(rxns))
    np.save(CACHE, X)

print("")
print("[학습 수율 분포]")
print("  평균 %.2f%%   중앙값 %.2f%%   표준편차 %.2f%%" % (y.mean(), np.median(y), y.std()))

route = json.load(open(r"results\route_reactions.json", encoding="utf-8-sig"))
ask = json.load(open(r"results\askcos_raw.json", encoding="utf-8-sig"))
cond = {}
for e in ask:
    cond[e["step"]] = [a["smi_or_name"] for a in e["askcos"]["value"][0]["agents"] if not a.get("role")]

Xb = X.astype(bool)
pop = Xb.sum(1)
out = {
    "training_yield": {
        "mean": round(float(y.mean()), 2),
        "median": round(float(np.median(y)), 2),
        "std": round(float(y.std()), 2),
    },
    "similarity": [],
}

print("")
print("[학습 데이터와의 최대 유사도] Tanimoto, 1=동일 0=무관")
for r in route["reactions"]:
    aug = ".".join(r["reactants"] + cond.get(r["step"], [])) + ">>" + r["product"]
    for tag, smi in (("조건없음", r["reaction_smiles"]), ("조건포함", aug)):
        q = np.array(DrfpEncoder.encode([smi]))[0].astype(bool)
        inter = (Xb & q).sum(1)
        tan = inter / (pop + q.sum() - inter)
        print("  %d단계 %s: 최대 %.3f / 평균 %.3f" % (r["step"], tag, tan.max(), tan.mean()))
        out["similarity"].append({
            "step": r["step"],
            "input": tag,
            "max_tanimoto": round(float(tan.max()), 4),
            "mean_tanimoto": round(float(tan.mean()), 4),
        })

json.dump(out, open(r"results\yield_ood_analysis.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)
print("")
print("저장 완료: results\\yield_ood_analysis.json")