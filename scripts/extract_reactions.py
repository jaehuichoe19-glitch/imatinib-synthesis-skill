import gzip, json, sys, os

path, out = sys.argv[1], sys.argv[2]
try:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        data = json.load(f)
    print("읽기: gzip")
except OSError:
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    print("읽기: 일반 JSON")

def find_trees(obj, found):
    if isinstance(obj, dict):
        if obj.get("type") == "mol" and "children" in obj:
            found.append(obj); return
        for v in obj.values(): find_trees(v, found)
    elif isinstance(obj, list):
        for v in obj: find_trees(v, found)

trees = []
find_trees(data, trees)
print("찾은 경로 수:", len(trees))
if not trees:
    print("구조 확인:", type(data), list(data)[:20] if isinstance(data, dict) else len(data))
    sys.exit(1)

tree, reactions = trees[0], []

def walk(mol, depth):
    for rxn in mol.get("children") or []:
        if rxn.get("type") != "reaction": continue
        kids = [c for c in (rxn.get("children") or []) if c.get("type") == "mol"]
        rs = [c["smiles"] for c in kids]
        reactions.append({"depth": depth, "product": mol["smiles"],
                          "reactants": rs,
                          "reaction_smiles": ".".join(rs) + ">>" + mol["smiles"]})
        for c in kids: walk(c, depth + 1)

walk(tree, 1)
maxd = max(r["depth"] for r in reactions)
for r in reactions: r["step"] = maxd - r["depth"] + 1
reactions.sort(key=lambda r: r["step"])

os.makedirs(os.path.dirname(out), exist_ok=True)
with open(out, "w", encoding="utf-8") as f:
    json.dump({"target": tree["smiles"], "reactions": reactions}, f, indent=2, ensure_ascii=False)

print("목표 분자:", tree["smiles"])
for r in reactions:
    print(str(r["step"]) + "단계:", r["reaction_smiles"])
print("저장 완료:", out)
