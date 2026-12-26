# 12 시험 증거와 판정 양식

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md)

각 단계 작업 디렉터리에 이 양식의 사본을 만들고 정답을 열기 전 입력 버전을 기록한다. 한 줄의 PASS에는 관측값과 재현 경로가 있어야 한다.

## 단계 시작

- [ ] 담당자와 검토자, phase, run_id, UTC 시작 시각, 기준 commit, 변경 파일 상태를 기록했다.
- [ ] 데이터 원천·이용 범위, snapshot_id, fold_id, 입력과 모델 해시, 컨테이너 digest와 seed를 고정했다.
- [ ] 실제 장비, 운영체제, 아키텍처, 가용 자원, 예상 시간과 비용 상한을 기록했다. 모의·로컬·실장비·실제 유료 실행을 구분했다.
- [ ] 선행 단계의 보류 사유를 확인하고 이번 시험이 주장할 수 있는 범위를 적었다.

## 시험별 기록

| test_id | expected | observed | status | artifact | reviewer |
|---|---|---|---|---|---|
| {phase}-T1 | {기준} | {실측과 분모} | NOT_RUN | {상대 경로·해시} | {검토자} |

PASS는 기준 충족, FAIL은 기준 위반, BLOCKED는 입력 또는 환경 부재다. NOT_RUN은 실행 전이다. SKIPPED_RESOURCE는 선택 실습의 장비 부족에 따른 생략으로 성공 건수에서 제외한다. 해당하지 않는 시험은 NA와 사유를 기록한다. 반복 실행의 이전 결과도 보존한다.

## 공통 데이터 계약

| 파일 | 필수 필드와 불변 조건 |
|---|---|
| snapshot_manifest.json | snapshot_id, source, retrieved_utc, sha256, license_scope, schema_version. 한 ID의 원본은 불변 |
| task_attempts.parquet | task_key, attempt_id, run_id, node_alias, arch, image_digest, started_utc, ended_utc, status, output_digest. 재시도마다 별도 행 |
| committed_outputs.parquet | task_key, artifact_uri, logical_digest, file_sha256. 같은 키의 확정 행은 하나 |
| oof_predictions.parquet | compound_key, series_id, fold_id, regime, policy_id, model_id, selected_assays, p, fallback_reason. 봉인 후 별도 정답표와 연결 |
| approval_matrix.json | endpoint, concentration, population, regime, budget, policy_id, model_id, atlas_id, probability_bin, decision, evidence_id. 미등록 키는 보류 |
| release_manifest.json | atlas_id, reference_hash, assay_order_hash, format_version, file_hashes, sizes, source_scope. 서로 다른 버전의 혼합 금지 |

작업 키는 단계, 입력 해시, 매핑 규칙, fold 허용 목록, 설정, 코드·환경과 seed로 결정한다. 요청 시각과 작업자 이름은 실행 증거에만 포함한다. 서로 다른 CPU에서 부동소수점이 미세하게 다르면 파일 해시와 별도로 동일 ID에 대한 허용 오차를 평가한다.

## 단계 종료

- [ ] 성공·실패·보류·미정의 분모 합계를 입력과 대조했다. 실패한 구조를 음성으로 바꾸지 않았다.
- [ ] 경계 사례와 장애 복구 근거를 보관했다. 토큰·개인 경로·원본 기밀과 유료 서비스 식별자를 공개 자료에서 제거했다.
- [ ] 승인한 기능, 보류한 기능과 복귀 경로를 각각 적었다. 다음 단계에 넘길 파일과 재현 방법을 다른 연구자가 확인했다.

| 판정 축 | 선택지 | 근거 |
|---|---|---|
| 구현 | 완료 / 수정 필요 / 자료 대기 | 시험 ID와 미결함 |
| 연구 | 개선 / NO_GAIN / NOT_ESTIMABLE | 분모·효과·구간 |
| 제품 | 추천만 / 근거 추가 / 범위별 확률 / 순위 변경 | 승인표 키 |
| 운영 | 모의 / 단일 PC / 물리 2대 일회 실습 / SKIPPED_RESOURCE / 원격 GPU | 실제 작업 기록 |
| 임대 비용 | 미사용 / PENDING / 정산 완료 | 잔여 자원과 청구 확인 |

제품 기능별로 별도 행을 복제한다. 구조 설명이 허용돼도 확률이나 추천 변경은 자동 승인되지 않는다.

## Desktop decisions · 2026-12-18

All paths below are relative to the ignored local directory `runs/v0.5/`. See [local results and commands](../LOCAL_RESULTS.md). No clinical, production or external probability approval. Each phase used the public or synthetic inputs indicated in its local records. Codex performed implementation and automated checks. A second code review covered grouping and cross-model consistency. Independent biological reviewers are still needed.

| Phase | Test IDs and observations | Decision | Local evidence |
|---|---|---|---|
| 00 | T1 92 passed and 3 skipped. T2 two ordered replays of 366 rows agree. T3 author series 43/38/39. T4 development correction passed 7 tests | PASS on tested scope | 00/20261218T0044Z/evidence.md |
| 01 | T1–T5 12/12 tracked, zero recomputation on replay, 7 unchanged, interruption recovered, 3 cold builds | PASS synthetic | 01/20261218T0045Z-f048/evidence.md |
| 02 | T1 192 inventoried, 0/44 independently reviewed. T2–T3 numerical tests pass. T4 synthetic filters pass. T5 0/323 supported D1 lists | BLOCKED review, NOT_ESTIMABLE | 02/akt-pilot/EVIDENCE.md, 02/qc-0605/replay.log, 04/20261218T0044Z/verified/support.json |
| 03 | T1–T5 synthetic service trial passed after storage and queue fixes. 29.77 GiB then 24.55 GiB, no OOM. Scheduled and manual runs yielded one candidate | PASS synthetic | 03/20261218T0045Z/evidence.md, 03/rootless-0549/evidence.md |
| 04 | T1–T3 passed development checks. T4 969 predictions across B0–B2. T5 no supported structural candidate | BLOCKED structural comparison | 04/20261218T0044Z/evidence.md, verified/ |
| 05–07A | No delegated rootless CPU controller. No physical cluster trial, eligible structural candidate or validated pose set | BLOCKED or NOT_RUN | 05/preflight/environment.txt |
| 08 | T1 six mock outcomes. T2 mock ceiling, T5 allowlist passed. T3 blocked, T4 live checks NA | HOLD, USD 0 | 08/20261218T0555Z/cleanup_report.md |
| 09 | T1–T4 blocked on independent data. T5 arithmetic 0.5, 0.7 and 1.5 only | HOLD all keys | 04/20261218T0044Z/verified/approval_matrix.json |
| 10 | T1 fixture corruption, manifest and order checks passed. T2/T3/T5/T6 fallback probes only. Full structural T1 and real-host T4 pending | Partial | 10/fallback-0600/evidence.md |
| 11 | Initial offline wheel smoke test. Superseded by the preview decision below | Preview only | 10/fallback-0600/output/performance.json |

A correction to the parent filter uses the connectivity block for grouping only. The strengthened validation pass checked all 969 model and compound keys and recomputed losses and intervals from the unchanged prediction file. It supersedes the preliminary audit in `04/20261218T0044Z/review/`. The independent confirmation approval list remains empty.

Final verification used `uv run --no-sync python -m pytest -q -rs tests workflow/structures` with the snapshot enabled. Result 108 passed, two optional torch tests and one symlink test skipped, one workbook extension warning. The separate CPU study suite passed 11/11. Ruff passed for src, tests, workflow, infra and docs/v0.5. See `00/20261218T0044Z/regression-atlas.log` and `04/20261218T0044Z/final-numeric.log`.

## [Construct review and exploratory control](../CONSTRUCT_AUDIT.md)

- [x] 02-T1 source audit completed for 44/44 assays. All have supplier, product, lot and matching accession.
- [ ] 02-T1 independent review pending for 44/44. No historical construct verified.
- [x] 04-T4 exploratory family control reproduced twice on 323 lists. No demonstrated gain over B2. See runs/v0.5/04/family-0740-repeat/vs_B2.json.
- [ ] 04-T4 structural contrasts and 04-T5 candidate selection remain blocked.

- [x] [AKT2 follow-up](../CONSTRUCT_AUDIT.md#akt2-certificate-follow-up) confirms 481/481 canonical residues across six suffixed PV3184 lots. Exact linkage and independent review remain pending. No eligible structures changed. Phase 04 inputs are unchanged.

- [x] [AKT pocket check](../CONSTRUCT_AUDIT.md#akt-pocket-cross-check) reproduced 85/85 canonical matches per structure across four structures. AKT1 supplier inquiry closed without a certificate per user report. 02-T1 remains pending independent review. Phase 04 structural support is unchanged.

## [Exploratory public pockets](../POCKET_RESULTS.md)

- [x] 02 inventory graded 44/44. A 0, B 1, C 17, D 26. No changes to confirmatory eligibility.
- [x] 04-T1–T4 exploratory checks passed for fixed recommendations, outcome perturbation, order invariance, 15 fits and grouped comparisons. All 323 lists evaluated, 315 supported, eight B2 fallbacks. One within-family shuffle was tested.
- [x] Local regression suite passed 109 tests with three environment skips (two Torch and one symlink). Study suite passed 16 tests including four pocket checks. Ruff passed.
- [x] Exploratory decision recorded. No promotion of pocket identity. No paid compute.
- [ ] 02-T1 independent review, confirmatory 04-T4 K1–K3 and 04-T5 freeze remain open. No public probability approval.

## 0.5.0 Research Preview decision

- [x] 09 default HOLD, zero approved keys. Independent validation remains absent.
- [x] 10 offline fallback and MCP stdio exercised. Real host equivalence remains untested.
- [x] 11 [Research Preview scope](../RELEASE.md) includes version comparison, failed scientific gates, separate wheel checks and rollback. Local regression run passed 112 tests with three environment skips. Consult GitHub Actions for the release commit and the release checksums for final artifacts.
