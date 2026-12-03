import json
import numpy as np

X = np.load(r"results\drfp_X.npy").astype(bool)
pop = X.sum(1)
rng = np.random.default_rng(0)
idx = rng.choice(len(X), 300, replace=False)

vals = []
for i in idx:
    q = X[i]
    inter = (X & q).sum(1)
    tan = inter / (pop + q.sum() - inter)
    tan[i] = -1
    vals.append(tan.max())
vals = np.array(vals)

print("[학습 데이터 내부 최대 유사도] 300건 표본")
print("  평균 %.3f / 최소 %.3f / 5%% 분위 %.3f" % (vals.mean(), vals.min(), np.percentile(vals, 5)))

ood = json.load(open(r"results\yield_ood_analysis.json", encoding="utf-8"))
mx = max(s["max_tanimoto"] for s in ood["similarity"])
print("")
print("[이마티닙 반응] 최대 유사도 %.3f" % mx)
print("  학습 내부 평균의 %.0f%% 수준" % (100 * mx / vals.mean()))

ood["in_distribution_baseline"] = {
    "sample_size": 300,
    "mean_max_tanimoto": round(float(vals.mean()), 4),
    "min_max_tanimoto": round(float(vals.min()), 4),
    "p5_max_tanimoto": round(float(np.percentile(vals, 5)), 4),
}
json.dump(ood, open(r"results\yield_ood_analysis.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)
print("저장 완료")