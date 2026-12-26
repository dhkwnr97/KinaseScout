# 04 화학 계열 분리와 Bayesian 검증

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱 CPU

**선행 조건** 00·02, 03 없이도 가능

**첫 연구 판정**은 고정된 추천 집합에서 B0–K3의 확률 오차를 비교하는 것이다. 전체 검증 행의 추가 양성 존재 여부를 사전에 알 수 없으므로 성공할 기회가 없는 행도 포함한다. [연구 계획 §4–5](../RESEARCH_PLAN.md)가 수식·사전분포의 기준이다.

## 구현 체크리스트

- [x] 기존 src/kinasescout/research/profile_replay.py와 bayesian.py를 기준으로 disclosure, split, feature, probability, evaluation 경계를 분리한다. 동일 모체, 저자 계열, Tanimoto 0.60 이상 연결 성분은 같은 fold로 유지한다.
- [x] 외부 5개 그룹 fold, 내부 4개 그룹 fold로 시작한다. 양성 또는 그룹이 부족한 경우 사전 명시한 축소 규칙과 사유를 기록한다. 한 화합물의 D0·D1·D1+·D5는 같은 그룹에서만 다룬다.
- [x] 내부 훈련에서 공개 규칙과 기본 추천을 다시 구성한다. 내부 검증에서 얻은 교차적합 특성과 성공 사건으로 모형을 적합한다. 외부 시험 예측 파일을 잠근 뒤 정답을 붙인다.
- [ ] B0 상수, B1 최댓값·평균, B2 비구조 Bayesian, B3 계열·가용성 대조군, K1, K2, K3을 같은 행에 비교한다. 구조 자료가 없는 행의 복귀 결과와 공통 지원 행의 결과를 각각 보고한다.
- [x] 새 계열 임의효과의 불확실성을 적분한다. 작은 모의자료로 추론을 먼저 확인하고 NUTS 체인은 장비에 맞춰 순차 실행할 수 있다. 추론용 환경은 사용자 런타임과 분리한다.
- [ ] 같은 계열·가용성 안에서 포켓 ID와 접촉 위치를 각각 섞는다. 누출 또는 가용성 편향이 의심되면 02로 돌아간다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 04-T1 경계 | 그룹 교차 0건, 각 외부 평가 가능 행의 예측 1건. 시험 정답을 바꾼 고정 fold에서 그 fold의 예측과 추천 동일 |
| 04-T2 구현 | 고정 확률 [0.2, 0.8]과 결과 [0, 1]의 Brier 0.04. 5개 순서만 바꿔도 집합 모형의 예측은 동일. 중복 계열 행을 독립 표본으로 세지 않음 |
| 04-T3 추론 | 합성 자료에서 사전 예측·모의 기반 보정 결과 제출. 4체인, 발산 0, 최대 R-hat 1.01 미만, 주요 bulk·tail ESS 각각 400 이상. 미달 모형은 채택 보류 |
| 04-T4 비교 | 전체 분모, 보류, Brier, 로그 손실, 보정곡선, 기울기·절편, 집합 일치율, 계열 단위 2,000회 짝지은 재표집 구간을 제출 |
| 04-T5 선발 | 후보 1개와 최강 비구조 대조군의 사양·해시·전처리·선정 이유 동결. 신호가 없으면 NO_GAIN으로 종료 가능 |

**산출물**은 oof_predictions.parquet, split_audit.csv, diagnostics.json, ablation.md, frozen_candidate.json이다. 성능 향상 실패도 재현과 보고가 완전하면 개발 단계는 완료다. 외부 확률 표시는 09에서만 승인한다. [모의 기반 보정](https://mc-stan.org/docs/stan-users-guide/simulation-based-calibration.html)을 참조한다.

**단계 종료** [이전 문서](03_services.md) · [다음 문서](05_kind.md) · [판정 기록](12_evidence.md)

## Local pilot 20261218T0044Z

[Reproduction and limitations](../LOCAL_RESULTS.md) · [Evidence](12_evidence.md)

04-T1–T3 passed the development checks. T4 covers B0–B2. Structural comparisons and T5 remain blocked by target identity. The B2 interval includes zero. Simulation-based calibration is a four-replicate smoke test only. No external claims.

## [Construct review and exploratory control](../CONSTRUCT_AUDIT.md)

- [x] 04-T4 exploratory family control reproduced twice on 323 lists. No demonstrated gain over B2. See runs/v0.5/04/family-0740-repeat/vs_B2.json.
- [ ] 04-T4 structural contrasts and 04-T5 candidate selection remain blocked.

- [x] [AKT2 follow-up](../CONSTRUCT_AUDIT.md#akt2-certificate-follow-up) confirms 481/481 canonical residues across six suffixed PV3184 lots. Exact linkage and independent review remain pending. No eligible structures changed. Phase 04 inputs are unchanged.

## [Exploratory public pockets](../POCKET_RESULTS.md)

- [x] 02 inventory graded 44/44. A 0, B 1, C 17, D 26. No changes to confirmatory eligibility.
- [x] 04-T1–T4 exploratory checks passed for fixed recommendations, outcome perturbation, order invariance, 15 fits and grouped comparisons. All 323 lists evaluated, 315 supported, eight B2 fallbacks. One within-family shuffle was tested.
- [x] Local regression suite passed 109 tests with three environment skips (two Torch and one symlink). Study suite passed 16 tests including four pocket checks. Ruff passed.
- [x] Exploratory decision recorded. No promotion of pocket identity. No paid compute.
- [ ] 02-T1 independent review, confirmatory 04-T4 K1–K3 and 04-T5 freeze remain open. No public probability approval.
