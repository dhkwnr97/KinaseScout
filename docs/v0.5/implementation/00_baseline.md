# 00 기준선 재현과 사전등록

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱 CPU

**선행 조건** 없음

**목표**는 신규 기능이 바꿔도 되는 것과 보존해야 하는 것을 기계적으로 비교할 기준을 만드는 일이다. [연구 계획 §1–2](../RESEARCH_PLAN.md), [기존 결과](../../v0.4/README.md), [실행 코드](../../v0.4/reproduce.py)를 함께 읽는다.

## 구현 체크리스트

- [x] v0.4.0 기준 소스의 별도 읽기 전용 사본과 개발 사본을 구별한다. commit, uv.lock, OS, Python, CPU, RAM, SSD 여유, WSL2와 Docker 버전을 기록한다. 기존 사용자 작업과 원본 데이터는 그대로 둔다.
- [x] 새 실행 ID를 만들고 참조 해시, assay 순서, 동점 처리, 제외 규칙, 성공 기준과 기존 CLI·MCP 응답을 고정한다. 대표 fixture는 공개 11959682, 16236469와 합성 사례다.
- [x] 1 µM 효소 억제율 90% 이상, 미측정 후보 최대 5개, 추가 양성 하나 이상을 사건으로 둔다. 기존 AKT2 양성을 다시 세지 않는다. 90% 미만, 정확히 90%, 미측정, 후보 0개, 1–4개를 각각 검사한다.
- [x] D0(무관측), D1(결과 전에 지정한 한 검사), D1+(양성만 선별 보고), D5(훈련 빈도 상위 5개 공개)를 분리한다. 주 분석은 D1 모의 시나리오다. D5 수치는 회귀 기준으로만 쓴다.
- [x] 주 가설, 연구자의 기존 열람 범위, 학습·평가 그룹, 시험용 봉인 자료 관리 책임자, 수치 승인 기준, 프로토콜 변경 이력을 등록한다.

## 실행 예시

아래는 기존 v0.4.0에서 사용할 명령이다. 격리된 체크아웃에서 실행한다. 참조가 이미 있으면 검증 후 fetch를 생략한다. 출력 파일은 존재하지 않는 경로여야 한다.

~~~sh
uv sync --locked --all-extras
uv run --no-sync kinasescout fetch --dest data/raw/informers-1.0.2/data
uv run --no-sync pytest -q
uv run --no-sync ruff check src tests
uv run --no-sync python docs/v0.4/reproduce.py --reference data/raw/informers-1.0.2/data --out baseline-fixed040.json
~~~

인수 없이 reproduce.py를 실행하면 기존 집계 합성만 수행한다. 저자 계열 재현에는 [입력 감사 절차](../../v0.3/RESULTS.md)를 거친 별도 audit 자료와 --audit가 필요하다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 00-T1 기본 회귀 | 기준 테스트와 lint 실패 0건. 선택 의존성 누락으로 건너뛴 시험은 목록화하고 관련 기능을 검증 완료로 세지 않음 |
| 00-T2 고정 재현 | 전체 366, 추가 양성 가능 131, 기본 성공 90, stack 91, twin 88. 두 번의 추천 목록과 순서 일치 |
| 00-T3 저자 계열 | 별도 323개에서 기본 43, stack 38, twin 39. 자료가 없으면 해당 비교만 BLOCKED로 기록하고 합성 개발은 진행 |
| 00-T4 특수 입력 | 이미 측정한 검사가 추천에 포함된 건수 0. 미정 결과의 음성 변환 0. 후보가 5개 미만이면 5개 확률 없음 |

**산출물**은 protocol.md, environment.json, baseline-fixed040.json, fixtures/expected.json, splits_manifest.json이다. T1·T2·T4 실패 시 제품 비교를 보류한다. T3 미완료 상태의 제한을 후속 보고서에 전달한다.

**단계 종료** [다음 문서](01_local_atlas.md) · [판정 기록](12_evidence.md)

## Local run 20261218T0044Z

00-T1–T4 passed on the tagged replay and corrected development evaluator. [Registration](../protocol.md) and [evidence](12_evidence.md) distinguish the two versions. Torch and Windows symlink tests remain unverified. The two D5 replays agreed on all 366 ordered rows.
