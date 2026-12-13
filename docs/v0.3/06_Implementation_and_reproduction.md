# 06 · Codex 구현 순서와 인수 시험

[목차](README.md) · [설계값](protocol.json) · [입력](07_Data_contract.md)

## 1. 시작 전 확인

현재 HEAD·작업 트리와 v0.2.0의 차이를 먼저 확인한다. 사용자의 수정은 보존하고 자동 reset을 하지 않는다. 루트의 `src/kinasescout`, `tests`, `skills/kinasescout`, `pyproject.toml`을 읽는다. 개발 문서는 실행 시 import하지 않는다. `protocol.json`을 검증할 엄격한 설정 파서를 두고 알 수 없는 필드·NaN·중복 키·허용 범위 오류는 거부한다. 변경 후 설정은 실행 폴더에 복사한다.

현재 환경에서 먼저 실행할 PowerShell 명령은 다음과 같다. 환경이 없으면 잠금 파일과 Python 3.11 이상을 사용해 `uv sync --locked --group audit --extra chem --extra mcp`로 준비한다.

```powershell
$python = ".\.venv\Scripts\python.exe"
& $python -m pytest -q -rs
& $python -m kinasescout benchmark --reference data/raw/informers-1.0.2/data --scenario fixed
& $python -m kinasescout benchmark --reference data/raw/informers-1.0.2/data --scenario fixed-morgan
```

## 2. 작업 단위

| 순서 | 권장 모듈 | 구현과 완료 증거 |
|---|---|---|
| A | `research/inputs.py, splits.py, replay.py` | 07의 원천 연결, 분할 ID, 공개 마스크, 01의 두 기준선과 [62개 계열별 기대 행](baseline_folds.tsv), 네 회귀 시나리오를 검증한다. 입력 감사만으로 완료 처리하지 않는다 |
| B | `pockets.py, residuals.py, selectors.py` | ID 정렬, 미매핑 처리, 02의 float64 계산, 위약 대조와 묶음 선택기를 합성 자료에서 먼저 검증한다 |
| C | `research/compare.py, gates.py` | 폴드별 캐시, 실제 PKIS1 예측과 평가 분리, 대응표·군집 구간·판정 파일을 만든다 |
| D | `research/esm.py, gnn.py` | 사전 점검, 작은 모의 실행, 입력이 적격이면 실제 실험을 수행한다. 실패한 경로는 기본 의존성에서 뺀다 |
| E | `afk.py, report.py` | AFK 로컬 표 검증과 독립 해석 보고서, 출처, 면책, 추천 불변성 검사 |
| F | `case.py, service.py, cli.py, connector.py` | 기존 호출을 보존하면서 명시적 후보 선택, 오프라인 추론, 감사 기록을 연결한다 |

경로는 `src/kinasescout` 기준의 제안이다. 모델 학습과 대용량 감사 코드는 일반 패키지 import 경로와 분리한다. NumPy 기반 기본 설치, 기존 chem·mcp 선택 설치를 유지한다. RDKit·openpyxl·GPU 런타임을 쓰지 않는 기본 시험을 별도로 둔다. 같은 fold와 매핑의 $b,E,C$는 재사용한다. 캐시 키에 입력과 분할 해시, 훈련 ID, 지문, 라이브러리와 코드 버전을 포함한다. 전체 자료로 한 번 계산한 잔차를 잘라 쓰지 않는다.

## 3. 새로 제공할 명령 계약

아래는 **구현 후**의 목표다. 각 명령은 성공 시 JSON을 표준 출력으로 반환한다. 오류는 stderr와 비영 종료 코드로 분리한다. 선택 분기 차단은 전체 실행 결과에 표시한다. 새 출력 디렉터리만 허용한다.

```powershell
$ks = ".\.venv\Scripts\kinasescout.exe"
$p = "docs/v0.3/protocol.json"
& $ks audit-inputs --root . --protocol $p --out tmp/v03-audit
& $ks prepare-targets --audit tmp/v03-audit --offline --out tmp/v03-targets
& $ks study --audit tmp/v03-audit --targets tmp/v03-targets --protocol $p --modules core,esm,gnn,batch --out tmp/v03-study
& $ks explain --run tmp/example-run --sites tmp/sites.csv --afk tmp/afk.csv --out tmp/v03-explanation
```

- `prepare-targets` 기본 동작은 오프라인이다. 공개 표적 ID 목록과 `--allow-network`를 명시한 경우에만 03의 선별 조회를 허용한다. 액세스할 수 없는 표적은 미확정으로 둔다. 로컬 매핑 파일과 구조 캐시 경로를 지정할 수 있게 한다.
- `study`는 필요한 모듈만 선택할 수 있어야 한다. 기본 core는 기준선과 주 대조를 실행한다. 선택 실험은 가중치·자료·예산 조건을 충족할 때만 실행한다. blocked가 있어도 기준선 및 나머지 독립 경로를 완료한다. GPU 구독 결제나 외부 전송을 자동화하지 않는다.
- `explain`의 example-run은 기존 `run`이 만든 결과다. sites.csv는 03의 부위 식별 필드, afk.csv는 03의 전체 필드를 담는다. 합성 예제와 실행 명령을 제품 문서에 제공한다. 원래 run을 수정하지 않는다.
- 기존 `fetch, benchmark, init, inspect, run, evaluate, mcp`를 유지한다. 사례의 `compounds.csv, panel.csv, observations.csv, config.json` 계약도 유지한다. `inspect`와 `run`에 선택 인자 `--policy`, `--bundle`을 추가할 때 선택 사항과 실제 특징·모델 해시를 묶은 실행 식별자를 검사한다. 승인 후 변경은 재검사한다. 기존 호출에는 기존 input_id 의미를 보존한다.
- `service.run`은 현재 관측을 bool로 바꾼다. `Case.observed`의 중앙값 백분율에서 연속 분율과 기존 bool을 따로 만든다. 기존 `policies.rank`의 입력을 바꾸지 말고 보정기에 분율을 전달한다. `_prepare`의 연쇄 유사체 차단, 최소 유사도, 후보 부족, 예산, primary 제외를 우회하지 않는다. 실제 케이스의 잔차 내부 그룹은 서비스의 0.60 연결 성분을 사용한다. 이 경로는 연구용 저자 계열 분할과 구별한다.
- 배포 번들에는 검증된 assay ID 순서, 매핑·모델·학습 설정 해시, 적용 가능 표현, 판정표를 포함한다. 경로·무결성·표현 불일치는 오류로 거부한다. 검증된 번들에서 관측이 없거나 매핑이 부족하면 기존 점수와 사유를 반환한다. `requested_policy, effective_policy, fallback_reason`을 구분한다.
- MCP의 `inspect_input, run_analysis, compare_methods, get_evidence, export_report` 이름과 기존 호출을 보존한다. 선택적 `explain_sites`는 run ID와 허용 루트 안의 등록 자료 ID만 받는다. 임의 경로·URL 실행, 외부 결과 조회, 학습 명령은 노출하지 않는다. 보고서에서 외부 문자열을 이스케이프한다.

## 4. 저장할 연구 산출물

| 파일 | 최소 내용 |
|---|---|
| `manifest.json`, `protocol.json` | 커밋, dirty 상태, 환경·기기·시드·버전, 입력 및 설정 해시, 시간, 메모리, 약관과 출처 |
| `exclusions.tsv`, `mapping.tsv` | 원본 키와 제외 사유, 03의 검토 근거, 표적별 결측률, 초기 6개 확인 상태 |
| `folds.jsonl` | split, fold, train/test ID, 내부 그룹, 관측·후보 ID와 순서, 마스크 해시 |
| `predictions.jsonl` | 분자·fold·정책별 추천 ID, 점수, 기여 항, 적용 여부와 복귀 사유. 미공개 라벨 없음 |
| `paired.tsv`, `summary.json` | 예측 해시 확정 후 $B_i,H_i^0,H_i^a,d_i$, 승패·동률·구간, 계열별 민감도, 위약 분포 |
| `decisions.tsv`, `report.md` | 모듈별 비교자, 분모, 판정 근거, 비용, 제한점, 재실행 명령 |

판정 상태는 `passed_internal, rejected, blocked, inconclusive, invalid` 중 하나다. 실행하지 못한 실험은 성능 필드에 null을 사용한다. 임의의 점수 0을 넣지 않는다. 합성 결과는 `synthetic` 표시로 분리한다. 내부 통과는 제품 기본값 변경이나 외부 검증 성공을 뜻하지 않는다.

## 5. 병합 전 시험

1. 전체 v0.2 pytest, CLI 예제, 이진 toy, 과거 pilot, fixed·fixed-morgan·fixed-strict·fixed-union 회귀 시험을 통과한다. 임의의 데이터 없는 CI에서도 합성 시험은 생략하지 않는다.
2. 외부 fold의 숨은 $U$ 정답을 모두 뒤집어도 그 fold의 입력, 모델, 추천이 같다. 내부 행의 자기 그룹을 제거했는지 ID로 검증한다. 같은 질의의 공개 $O$만 바꾸면 보정이 달라지는 양성 시험도 둔다.
3. 손계산 시험으로 $b=(0.2,0.4)$, $m=0$, $C_\rho$ 대각 1, 비대각 0.5, 첫 열만 공개, $A_{q1}=1$, $\lambda=1,\eta=0.5$를 넣으면 두 번째 열의 보정된 화학 점수는 약 0.5다. $\eta=0$과 관측 없음에서 v0.2와 완전 일치한다.
4. 동일 시나리오 세 개의 가중치가 0.4·0.3·0.3이고 A와 B가 첫 두 행, C가 마지막 행만 맞히면 예산 2에서 주변 순위 A+B는 0.7, 탐욕 A+C는 1.0이다. 예산 1, 동점, 후보 부족, 중복 추천도 확인한다.
5. AFK 추가·삭제·잘못된 위치·Tyr·top-k 누락, 표적 캐시 손상, 네트워크 단절, 라이선스 미확인, 외부 결과 행 접근 금지, MCP 경로 이탈을 시험한다.
6. `python -m pytest -q -rs`와 `ruff check src tests`를 실행하고 선택 환경별 실행·생략 사유를 기록한다. CPU 설치와 wheel에서 CLI·MCP를 확인한다. README, methods, connector, 사용자 워크플로, 변경 기록과 패키지 버전을 함께 맞춘다. 패키지에 원천 데이터·가중치·연구 출력이 들어가지 않았는지 검사한다. 원격 게시 없이 변경 파일과 미검증 사항을 보고한다.
