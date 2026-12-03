from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

precursors = {
    'Clc1nccc(-c2cccnc2)n1': '2-클로로-4-(3-피리딜)피리미딘',
    'COC(=O)c1ccc(CN2CCN(C)CC2)cc1': '메틸 4-[(4-메틸피페라진-1-일)메틸]벤조에이트',
    'Cc1ccc(N)cc1N': '4-메틸벤젠-1,3-다이아민',
}

print('=== 전구물질 검증 ===')
for smiles, name in precursors.items():
    m = Chem.MolFromSmiles(smiles)
    formula = CalcMolFormula(m)
    atoms = sum(formula.count(a) for a in set(formula) if a.isalpha())
    # 한국어 이름과 원자 수 대조
    print(f'SMILES: {smiles}')
    print(f'  분자식: {formula}')
    print(f'  이름: {name}')
    
    # 이름에서 예상되는 원자 수 (간단한 추정)
    # 실제 검증은 수동 비교 필요
    print()
