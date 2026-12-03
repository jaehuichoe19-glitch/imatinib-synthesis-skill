import json, os
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from drfp import DrfpEncoder
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split
from sklearn.metrics import r2_score, mean_absolute_error

XLSX = r"drfp\data\Dreher_and_Doyle_input_data.xlsx"
OUT  = r"results\yield_drfp_results.json"
AMINE = "Cc1ccc(N)cc1"
PD = "O=S(=O)(O[Pd]1~[NH2]C2C=CC=CC=2C2C=CC=CC1=2)C(F)(F)F"

_cache = {}
def couple(ah_smi):
    if ah_smi in _cache: return _cache[ah_smi]
    ah = Chem.MolFromSmiles(ah_smi); am = Chem.MolFromSmiles(AMINE)
    res = None
    if ah is not None:
        hal = car = None
        for a in ah.GetAtoms():
            if a.GetSymbol() in ("F","Cl","Br","I") and a.GetDegree() == 1:
                nb = a.GetNeighbors()[0]
                if nb.GetIsAromatic():
                    hal, car = a.GetIdx(), nb.GetIdx(); break
        if hal is not None:
            nidx = next(a.GetIdx() for a in am.GetAtoms() if a.GetSymbol() == "N")
            rw = Chem.RWMol(Chem.CombineMols(ah, am))
            rw.AddBond(car, ah.GetNumAtoms() + nidx, Chem.BondType.SINGLE)
            rw.RemoveAtom(hal)
            m = rw.GetMol()
            try:
                Chem.SanitizeMol(m); res = Chem.MolToSmiles(m)
            except Exception:
                res = None
    _cache[ah_smi] = res
    return res

print("1) 엑셀 읽기")
df = pd.read_excel(XLSX, sheet_name="FullCV_01")
rxns, y = [], []
skipped = 0
for _, row in df.iterrows():
    p = couple(str(row["Aryl halide"]))
    if p is None:
        skipped += 1; continue
    rxns.append(f'{row["Aryl halide"]}.{AMINE}.{PD}.{row["Ligand"]}.{row["Base"]}.{row["Additive"]}>>{p}')
    y.append(float(row["Output"]))
y = np.array(y)
print("   반응 생성:", len(rxns), "건 / 건너뜀:", skipped)
print("   예시:", rxns[0][:120], "...")

print("2) DRFP 지문 생성 (2~5분 소요)")
X = np.array(DrfpEncoder.encode(rxns))
print("   지문 크기:", X.shape)

print("3) 랜덤 포레스트 학습 (70/30 분할)")
Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.3, random_state=42)
m = RandomForestRegressor(n_estimators=300, n_jobs=-1, random_state=42)
m.fit(Xtr, ytr)
pr = m.predict(Xte)
r2, mae = r2_score(yte, pr), mean_absolute_error(yte, pr)
print(f"   성능: R2 = {r2:.3f} / MAE = {mae:.2f} %")

print("4) 이마티닙 단계 예측")
route = json.load(open(r"results\route_reactions.json", encoding="utf-8-sig"))
ask = json.load(open(r"results\askcos_raw.json", encoding="utf-8-sig"))
cond = {e["step"]: [a["smi_or_name"] for a in e["askcos"]["value"][0]["agents"]
                    if not a.get("role")] for e in ask}

rows = []
for r in route["reactions"]:
    s = r["step"]; bare = r["reaction_smiles"]
    aug = ".".join(r["reactants"] + cond.get(s, [])) + ">>" + r["product"]
    pb, pa = m.predict(np.array(DrfpEncoder.encode([bare, aug])))
    rows.append({
        "step": s,
        "reaction_smiles": bare,
        "condition_augmented_smiles": aug,
        "askcos_top1_conditions": cond.get(s, []),
        "raw_model_output_percent_bare": round(float(pb), 2),
        "raw_model_output_percent_condition_augmented": round(float(pa), 2),
        "applicable_as_yield_prediction": False,
        "reason": "학습 데이터는 전부 Pd 촉매 + 포스핀 리간드 + 염기 + 이속사졸 첨가제 조합의 Buchwald-Hartwig 반응. 본 단계에는 해당 성분이 없어 입력 분포 밖"
    })
    print(f"   {s}단계: 조건없음 {pb:.2f}% / 조건포함 {pa:.2f}%")

os.makedirs("results", exist_ok=True)
json.dump({
    "model": "DRFP(2048-bit) + RandomForestRegressor(300 trees)",
    "training_data": "Dreher & Doyle Buchwald-Hartwig HTE, FullCV_01, " + str(len(rxns)) + " reactions",
    "split": "random 70/30, seed 42",
    "performance": {"r2": round(float(r2), 4), "mae_percent": round(float(mae), 3)},
    "predictions": rows
}, open(OUT, "w", encoding="utf-8"), indent=2, ensure_ascii=False)
print("저장 완료:", OUT)

