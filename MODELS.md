# 사용 모델과 저장소

이 프로젝트가 사용한 공개 모델 여섯 개의 출처와 실제 실행 조건이다.
스킬(`skill/SKILL.md`)에도 같은 정보가 들어 있으며, 이 문서는 레포 최상위에서 빠르게 확인하기 위한 것이다.

## 합성 경로 예측

| 모델 | 저장소 | 실행 여부 | 실제 사용 조건 |
|---|---|---|---|
| AiZynthFinder | https://github.com/MolecularAI/aizynthfinder | 실행 | 4.4.1, conda 환경 `aizynth-course`, `aizynthcli.exe`, 설정 `config.yml` |
| SynthEx | https://github.com/schwallergroup/synthex/tree/submission | 이마티닙 미실행 | 아스피린 예제로만 검증. 자율 경로 생성 단계에서 반복 실패하여 본 물질에는 적용하지 않음 |

실행 결과: 경로 102개, 해결 86개, 1등 경로 2단계, 전구체 3종 모두 ZINC 등재.
출력은 `results/route_summary.json`, `results/route_reactions.json`.

**주의.** 경로 파일의 `top_route_reaction_smiles`는 원자 번호가 붙은 반응 틀이며 방향도 역방향이다.
조건·수율 모델의 입력으로 쓸 수 없다. 트리에서 실제 분자를 추출해야 한다(`scripts/extract_reactions.py`).

## 합성 조건 예측

| 모델 | 저장소 | 실행 여부 | 실제 사용 조건 |
|---|---|---|---|
| ASKCOS context_recommender | https://gitlab.com/mlpds_mit/askcosv2/context_recommender | 실행 | 전체 ASKCOS는 MLPDS 멤버십 토큰이 필요하여 공개 단독 모듈을 사용함 (아래 참조) |
| Parrot | https://github.com/wangxr0526/Parrot | 실행 | conda 환경 `parrot-py310`, USPTO 데이터·모델 별도 수령 |

ASKCOS 실제 사용 경로: Docker 이미지 `ncats/aspire_askcos_context_recommender:1.0-cpu`,
모델 가중치는 https://github.com/coleygroup/aspire-context 에서 Git LFS로 3.05 GB 수령 후
`/app/context_recommender/app/resources` 에 마운트.

세 가지를 지키지 않으면 작동하지 않는다.

1. 컨테이너 내부 포트는 **9901**이다. `-p 8000:9901`로 매핑한다.
2. 공개 Docker 이미지에는 **모델 가중치가 없다.** 위 저장소에서 받아 마운트해야 한다.
3. 엔드포인트의 `model_type`은 **대문자** `FP` 또는 `GRAPH`이다. 소문자는 enum 오류가 난다.

출력은 `results/askcos_raw.json`, `results/parrot_output_real.csv`, `results/condition_summary.json`.

## 산출율 예측

| 모델 | 저장소 | 실행 여부 | 실제 사용 조건 |
|---|---|---|---|
| rxn_yields (YieldBERT) | https://github.com/rxn4chemistry/rxn_yields | 미실행 | 저장소에 학습 스크립트만 있고 사전학습 체크포인트가 없어 추론 불가 |
| DRFP | https://github.com/reymond-group/drfp | 실행 | `.venv_drfp`, 2048-bit, Buchwald–Hartwig HTE 3,955건으로 직접 학습 |

직접 학습한 모델의 성능은 R² 0.935, MAE 4.58 %p이다. 다만 이마티닙 반응은 학습 분포 밖이라
예측값을 수율로 사용하지 않았다. 학습 데이터 내부 최대 Tanimoto 유사도는 평균 0.926인데
이마티닙 반응은 0.082였다. 판정 결과는 `results/yield_ood_analysis.json`에
`applicable_as_yield_prediction: false`로 기록했다.

## 추가 분석 도구

| 도구 | 용도 | 출력 |
|---|---|---|
| MOPAC v23.2.5 | PM7 반정량 양자 계산. 생성열, 프런티어 궤도, 원자 전하 | `mopac/*.out` |
| EPI Suite | 끓는점·녹는점 등 물성 추정으로 반응 중 상태 검토 | 보고서 8.2절 |
| Discovery Studio Visualizer | 3차원 구조에서 반응물 접근성과 입체 장애 확인 | `figures/ds_*.png`, `figures/diamine.dsv` |

## 모델 간 의존성 충돌

DRFP는 numpy ≥ 2.2, rdkit ≥ 2024.9를 요구하고 AiZynthFinder는 numpy < 2.0, rdkit < 2024.0을 요구한다.
같은 가상환경에 설치하면 한쪽이 깨진다. 모델마다 전용 환경을 따로 만들어야 한다.

| 환경 | 용도 |
|---|---|
| `aizynth-course` (conda) | AiZynthFinder |
| `parrot-py310` (conda) | Parrot |
| `.venv_drfp` | DRFP, 수율 학습·추론 |
| Docker 컨테이너 | ASKCOS context_recommender |
