import json, re
s = json.dumps(json.load(open(r"results\route_reactions.json", encoding="utf-8-sig")), ensure_ascii=False)
rx = [x for x in re.findall(r'"([^"]*>>[^"]*)"', s) if ":" not in x]
open(r"Parrot\imatinib_rxn.txt", "w", encoding="utf-8").write("\n".join(rx) + "\n")
print(len(rx), "reactions")
for r in rx:
    print(r)