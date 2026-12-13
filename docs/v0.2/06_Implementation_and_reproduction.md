# 06 · 구현 순서와 재현 방법

[목차](README.md) · [실험 코드](experiments/probe.py) · [검증계획](04_Validation_protocol.md)

## 1. 현재 결과의 경계

패키지 0.2.0에서는 검증된 PKIS1 행렬을 `Panel.activity`로 보존하고 같은 훈련 행만 순위 함수로 전달한다. `Panel.hits`는 기존 이진값이다. CLI와 MCP의 기본 정책은 `default_policy`에 기록한다. HTML은 해당 정책을 표시하며 CSV에는 비교 정책도 남긴다. 이진 예제는 `blend`를 사용한다. 기존 `interval`은 조건부 blend − neighbor 비교다. 신규 전체 수율 비교는 `square_blend_vs_blend`에서 확인한다. 수율과 신뢰구간은 0~1 척도의 차이로 출력한다.

저장소 루트에서 다음 명령으로 네 분할을 확인한다. 원자료가 없을 때만 fetch를 실행한다.

```powershell
python -m pip install ".[chem]"
$ref = "data/raw/informers-1.0.2/data"
kinasescout fetch --dest $ref
foreach ($split in "fixed","fixed-morgan","fixed-strict","fixed-union") {
    kinasescout benchmark --reference $ref --scenario $split
}
python docs/v0.2/experiments/check.py
```

아래 표는 초기 계획이다. A1~A4 중 위에 명시한 범위만 제품에 반영했다. 나머지 비교 모델과 보조자료 분석은 연구용이다.

## 2. 개발 작업 순서

| 작업 | 구현 위치 제안 | 산출물과 완료 조건 |
|---|---|---|
| A1. 계보 보존 | `reference.py`, `activity.py` | 과거 `Panel.hits` 재현을 유지한다. 별도 자료형으로 원시 %, 정규화 분율, 원시 결측, 품질 표시, 측정 출처·반복과 해시를 보존한다. 44571449와 44칸의 회귀 검사를 추가한다. |
| A2. 기준선 | `policies.py`, `continuous.py` | `neighbor`, `blend`와 병렬로 `linear`, `binary_tie_square`, `square`, `square_blend`를 등록한다. 처리 버전, ID 동률, 지지도, 기권을 기록한다. 과거 모드에서 sup60 70/87/90과 mg60 70/87/90을 각각 재현한다. |
| A3. 검증기 | `benchmark.py`, `evaluate.py` | 같은 manifest로 묶은 두 정책의 검사 합집합에서 성공·실패·미확정을 판정한다. 완전 패널 전용 조건부 Hit@5의 기존 검사를 유지한다. 한쪽만 누락되거나 공통 결과가 다른 경우의 테스트를 둔다. |
| A4. 입력 경로 | `case.py`, `service.py`, `report.py`, `connector.py` | 0.95%와 95%, residual과 inhibition을 구분한다. 기존 기술 반복 중앙값을 분율로 한 번만 변환한다. CLI와 MCP의 선택 ID, 경고, 기권, manifest 해시가 같은지 확인한다. |
| B1. 공정한 학습 | `splits.py`, `kernels.py` | 구조·계열 그룹과 관측을 공통 고정한다. 내부 그룹 검증으로만 릿지, 관측 보정, 랜덤 포레스트를 선택한다. 모든 비교에서 동일 사용자 입력을 요구한다. |
| B2. 표적 공유 | `targets.py`, `pockets.py` | 출처별 assay와 construct 대응표를 서명 가능한 CSV로 만든다. 미확정은 ID 경로로 둔다. 실제 포켓과 치환 대조의 paired 차이를 낸다. |
| B3. 묶음 선택 | `batch.py` | 같은 주변 예측에서 단순 top-5, 공동 시나리오 커버리지, 실패 조건부 선택을 비교한다. 작은 후보 집합에서 완전열거로 목적함수 코드를 검산한다. |
| C1. 선택적 ML 및 물리 | `providers`, `cache` | 라이브러리·컨테이너 버전, 입력·출력 해시, 상태·시드, 실패 대체를 남긴다. 기본 설치에 GPU 의존성을 추가하지 않는다. |
| V. 잠금 및 외부 검증 | `protocol`, `external_evaluate` | 신규군 추출, 호환 패널 확정, 후보 1개·비교자·표집·통계·비용 규칙을 잠근 뒤 예측한다. 외부 결과를 열기 전 예측 파일을 해시한다. |

첫 번째 변경 단위는 A1과 A2다. 신규 모듈이 v0.1 완전 이진 패널을 조용히 float로 바꾸는 것을 금지한다. 연속 원자료가 없으면 해당 정책을 실행할 수 없다고 명시한다. 원본 오류·복제 처리 규칙을 바꾼 release 후보는 과거 행렬의 수치와 분리한다.

## 3. 출력 계약과 정보 누출 방지

- `assay_map`은 source, assay ID, target accession, isoform, domain, mutation, complex, assay technology, concentration, ATP, readout direction, matching status를 가진다.
- `data_manifest`는 입력마다 버전·해시·원 단위·마스크·중복 처리 사유·사용 가능한 연구 단계와 라이선스 확인 상태를 기록한다.
- `fold_manifest`는 표준화한 parent ID, grouping rules와 인덱스, 훈련·검증·시험 그룹, 초기 공개 집합, eligible panel, query 구조 근접도, 주 표적 제외 사유를 보존한다. 결과 기반 적격성 $Z$는 평가기만 가진다.
- `prediction_manifest`는 순서 있는 후보 5개, 알고리즘 버전과 하이퍼파라미터, 입력·가중치 해시, 대체 모듈, 기권과 시간·메모리를 기록한다. 숨은 결과를 변경해도 동일한 추천이 나와야 한다.
- `evaluation`은 화합물별 정책 쌍의 성공 여부, 미판정, 분석 그룹, 분모, 승·패·동률과 검증 비용을 기록한다. 결과가 없는 칸에 0을 넣지 않는다. 원자료·개별 관측은 배포물에서 제외한다.

**내부 선택 예시**로 외부 한 그룹을 뺀 뒤 남은 그룹만 최대 5개 폴드로 나눈다. 임계치와 검사 예산은 고정한다. 각 내부 훈련에서 빈도·정규화·인코더·보정기를 다시 맞춘다. 그룹 수가 적으면 후보 수부터 줄인다. 수율 동률이면 계산이 적은 방법을 택한다. 내부 선택을 마치고 외부 훈련 전체에서 재적합한 뒤 보류 그룹을 한 번 예측한다. 개발 세트를 모두 사용한 최종 모델은 별도 독립 패널에 한 번 적용한다.

**실패를 먼저 확인하는 테스트**는 행·열 순열 불변성, 그룹 간 근접도 제한, 동일 구조의 교차 출처 중복, 모든 관측 음성, 지지도 0, 중복 주 표적, 겹치는 두 추천, 한 정책만 기권, 검사 누락 및 결과 단위 반전이다. 저농도 실험은 시험 화합물의 저농도 값을 모두 지워도 예측이 같아야 한다. 단백질 보조의 경우 표적명을 치환하고도 같은 성능이면 구조 기여 주장을 보류한다.

## 4. 이번 실험 재현

Git `9d40715`의 KinaseScout 프로젝트 루트에서 실행한다. 확인한 환경은 Windows, Python 3.13.18, NumPy 2.5.5, RDKit 2026.09.3이다. 실행 스크립트는 네트워크를 사용하지 않는다. Python 최적화 모드로 실행하면 `assert` 검사가 꺼지므로 기본 모드를 사용한다. 먼저 설치가 필요한 환경에서만 아래를 실행한다.

```powershell
uv sync --locked --all-extras --group audit
```

기본 자료는 `data/raw/informers-1.0.2/data`에 둔다. 공개 경로와 체크섬은 [v0.1 안내](https://github.com/dhkwnr97/KinaseScout/blob/9d40715/README.md) 및 [audit.json](experiments/run/audit.json)에 있다. 기본 fetch는 가공본 3개만 제공한다. 원본 감도 분석에는 같은 [informers 리비전의 original_data/pkis1](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data/original_data/pkis1)의 1 µM·0.1 µM raw CSV와 `PKIS_screening_data.csv.gz`, [PKIS 보충자료](https://doi.org/10.1038/nbt.3374)의 `data/raw/PKIS/3. PKIS Nanosyn Assay Heatmaps.xlsx`가 더 필요하다. 외부 헤더 검사에는 [KiRHub 보충자료](https://doi.org/10.1038/s41587-026-03090-8)의 `data/raw/KiRHub/41587_2026_3090_MOESM4_ESM.xlsx`를 쓴다. 일치하는 원본만 허용한다.

아래 스크립트는 같은 이름의 연구 결과를 재생성한다. 기존 결과 보존을 원하면 별도 프로젝트 사본에서 실행한다. Linux에서는 가상환경 인터프리터만 `.venv/bin/python`으로 바꾸고 같은 인수를 사용한다.

```powershell
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '.\.venv\Scripts\python.exe'
$base = 'docs/v0.2/experiments'
& $python "$base/probe.py" --out "$base/run"
& $python "$base/sensitivity.py"
& $python "$base/power.py"
& $python "$base/shape.py" --out "$base/run"
& $python "$base/source.py"
& $python "$base/metadata.py"
& $python "$base/check.py"
& $python -m pytest -q -rs
.\.venv\Scripts\ruff.exe check src tests docs/v0.2/experiments
```

| 출력 | 읽는 방법 |
|---|---|
| [results.csv](experiments/run/results.csv) | 5분할 × 27개 정책. `lo_pp/hi_pp`는 기존 blend 대비 전체 수율 차이의 분위수다. `hit_lo/hit_hi`는 조건부, `sq_lo/sq_hi`는 square 대비, `mix_lo/mix_hi`는 square_blend 대비 전체 차이다. |
| [groups.csv](experiments/run/groups.csv) · [strata.csv](experiments/run/strata.csv) | `net`은 square에서 기존 blend를 뺀 순증이다. `mix_net`은 square_blend에서 기존 blend를 뺀 값이다. `rare_only`와 `zero_only`는 사후 분석이다. |
| [sensitivity.csv](experiments/run/sensitivity.csv) | 4분할 × 3문턱 × 5정책. `group_diff_pp`는 각 연결성분의 평균 차이에 동일 가중을 준다. `pos_win`은 처음 양성이 하나 이상인 분자 중 해당 정책의 성공 건수다. |
| [oracle.csv](experiments/run/oracle.csv) | 각 후보 수 안에 실제 잔여 양성이 하나라도 들어 있는 분자 수다. 그 명단에서 완벽하게 재정렬하는 경우의 상한이다. |
| [source.json](experiments/run/source.json) · [source_sensitivity.csv](experiments/run/source_sensitivity.csv) | ID 정합과 3개 필터·분할 점검이다. 원자료 파일은 수정하지 않는다. |
| [dose.csv](experiments/run/dose.csv) · [shape.csv](experiments/run/shape.csv) | 훈련 두 농도 실험과 3D 시드 민감도다. `converged_0`은 수렴한 conformer가 0개인 분자 수다. |
| [metadata.json](experiments/run/metadata.json) | S4의 9행 헤더와 S1·S2 메타데이터만 사용한 외부 자료 연결 후보 수다. |
| [power.csv](experiments/run/power.csv) · [sign_sensitivity.csv](experiments/run/sign_sensitivity.csv) | 독립 쌍의 검정력과 개발 그룹 부호 교환의 가정적 꼬리확률을 분리한다. |

`check.py`는 관측만 받는 함수의 입력 경계, 열 순열, 그룹 합과 대표 수치, 표본 수 계산을 점검한다. 제품 전체의 누출 감사나 알고리즘의 외부 검증을 대신하지 않는다. 연구용 스크립트와 표는 소프트웨어 출시본과 별도 관리한다.
