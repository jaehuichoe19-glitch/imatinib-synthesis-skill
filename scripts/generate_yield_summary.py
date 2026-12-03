import json
from pathlib import Path

from drfp import DrfpEncoder

root = Path(r"D:\유기합성학\AI 신약 유기합성 기말 프로젝트")
input_path = root / "results" / "imatinib_top_reactions.txt"
output_path = root / "results" / "yield_summary.json"

reaction_smiles = [line.strip() for line in input_path.read_text(encoding="utf-8").splitlines() if line.strip()]
fingerprint_success = []
fingerprint_lengths = []
try:
    fps = DrfpEncoder.encode(reaction_smiles)
    for fp in fps:
        fingerprint_success.append(True)
        fingerprint_lengths.append(len(fp))
except Exception:
    fps = []
    fingerprint_success = [False] * len(reaction_smiles)
    fingerprint_lengths = [0] * len(reaction_smiles)

model_files = list((root / "rxn_yields_source").rglob("*.pt")) + list((root / "rxn_yields_source").rglob("*.pth"))
results = []
for i, reaction in enumerate(reaction_smiles):
    results.append({
        "reaction_smiles": reaction,
        "fingerprint_generated": fingerprint_success[i],
        "fingerprint_length": fingerprint_lengths[i],
        "yield_prediction": None,
        "yield_prediction_available": False,
    })

summary = {
    "method": "DRFP",
    "model_available": bool(model_files),
    "model_files_found": [str(p) for p in model_files],
    "results": results,
    "model_limitations": "DRFP/rxn_yields는 Buchwald-Hartwig/Suzuki coupling HTE 데이터로 학습되어, 임의 반응에 대한 예측은 도메인 밖(out-of-domain)일 수 있음",
}
output_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(summary, ensure_ascii=False, indent=2))
