# 09 독립 검증과 기능별 승인

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱 CPU·외부 검증 자료

**선행 조건** 04, K4-ref를 채택할 때는 07·08 해당 실험

[연구 계획 §5](../RESEARCH_PLAN.md)의 검증 계약을 출시 결정으로 변환한다. 이미 본 PKIS1과 탐색 패널의 재분할은 새 외부 검증이 아니다. 새 확인 자료가 없으면 이번 버전에서 숫자를 비워 둘 수 있다.

## 구현 체크리스트

- [ ] 후보, B0 상수 기준, 가장 강한 비구조 대조, fold 외부에서 결정한 적용 범위, 농도, 후보 집합 규칙과 검증 기간을 봉인한다. 전향 결과를 보기 전에 표본 수와 오차 목표를 모의한다. 후보가 바뀌면 별도 확인 자료가 필요하다.
- [ ] 적격 사례를 연속 등록한다. 추천·확률·보류·증거 버전과 시간 기록을 먼저 잠그고 독립 담당자가 정답을 연결한다. 미정, 중도 중단, 검사 불가를 별도 보고하고 미정의 성공·실패 경계 분석을 수행한다.
- [ ] D0, D1, D1+, D5와 신규 화학 계열, 비선별 일반 원료, 실험 플랫폼, 구조 출처별로 분모를 분리한다. 5개 전체의 사건으로 보정한 결과를 개별 kinase 또는 Top 3에 전용하지 않는다.
- [ ] 재표집 단위는 화학 계열, 반복 2,000회다. 동일한 검증 행에서 후보 손실에서 대조군 손실을 뺀다. 보류율이 다른 모형은 공통 지원 행과 복귀를 포함한 전체 정책을 모두 보고한다.
- [ ] 연구용 선택기능은 [원 계획 §4.3](../RESEARCH_PLAN.md)대로 순차 검사와 일괄 검사 비용을 구분한다. 사용자 비용·효용 입력이 없으면 최적 검사 수를 단정하지 않는다.

## 시험과 통과 기준

다음은 사전등록 전 제안이다. 앞선 시험 결과에 맞춰 사후 완화하지 않는다.

| 시험 | 허용 조건 | 미통과 시 |
|---|---|---|
| 09-T1 확률 모델 | B0 대비 Brier 차이 ≤ −0.005, 차이의 95% 상한 < 0, 로그 손실 악화 없음 | 숫자 보류 |
| 09-T2 구조의 기여 | 동결한 비구조 모형 대비 Brier 차이의 95% 상한 < 0. B3, 직전 단계와 음성 대조도 기전 해석을 지지 | 검증된 단순 모형 사용 또는 설명만 제공 |
| 09-T3 표시 범위 | 사전 10%p 폭 구간에서 평균 예측과 관찰 빈도 차이의 95% 구간이 전부 ±5%p 안에 있고 국소 보정곡선 이탈 없음 | 미확정 구간은 null. 구간 사후 합병 금지 |
| 09-T4 추천 변경 | 별도 동결 시험에서 전체 Hit@5 개선의 95% 하한 > 0. Hit@1·3, 최초 성공 비용도 보고 | 기존 순위 유지 |
| 09-T5 예산 곡선 | 누적 확률 단조성, 조건부 위험 0.5와 0.4에서 누적 0.5와 0.7, 순차 기대 검사 수 1.5 재현. 각 예산별 T1·T3도 통과 | 승인된 예산만 표시 |

**산출물**은 validation_protocol.md, blinded_predictions.parquet, calibration.csv, approval_matrix.json이다. 승인 키에는 정책·모델·Atlas 버전, 입력층, 모집단, 농도, 검사 수, 확률 구간, 구조 출처를 포함한다. 알려지지 않은 키는 기본 거부한다. 09의 완료는 모든 기능이 승인됐다는 뜻이 아니다. [외부 검증 정밀도](https://doi.org/10.1002/sim.9025)를 참고한다.

**단계 종료** [이전 문서](08_cloud.md) · [다음 문서](10_delivery.md) · [판정 기록](12_evidence.md)

## Independent data pending

No independent cohort, structural candidate or approved numerical display key. T1–T4 and independent testing by budget remain blocked. T5 arithmetic passed the two-hazard example in [test_validation.py](../test_validation.py). The audit generated an empty approval list with default HOLD. See [local results](../LOCAL_RESULTS.md).

## 0.5.0 Research Preview decision

- [x] 09-T1–T4 release decision recorded as HOLD for every key in [the published matrix](../approval_matrix.json). The runtime has no path to enable experimental numbers.
- [x] 09-T5 arithmetic passed. The independent budget checks, blinded predictions and prospective calibration remain unavailable.
