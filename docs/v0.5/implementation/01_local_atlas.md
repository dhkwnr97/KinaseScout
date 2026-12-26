# 01 로컬 Atlas와 Snakemake 재실행

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱 CPU

**선행 조건** 00의 입력 계약

첫 구현은 공개 fixture 한 묶음을 원본에서 사용자용 배열까지 처리하는 수동 실행이다. 처음부터 외부 서비스가 모두 켜져 있어야 하는 의존성을 만들지 않는다.

## 구현 체크리스트

- [x] 제안 경로 workflow/Snakefile, workflow/rules/, profiles/local/, src/kinasescout/atlas/를 구분한다. 사용자 패키지에는 수치 배열 판독기만 포함한다. DuckDB와 Snakemake는 workflow/uv.lock으로 고정했다. Airflow·GPU 런타임은 이후 해당 단계에서 분리한다.
- [x] 입력 12개를 준비한다. 정상 8개, 동일 입력 중복 1개, 매핑 모호 1개, 깨진 원본 1개, 구조 없음 1개로 구성한다. 예상 상태를 입력과 별도 파일에 고정한다.
- [x] fetch, normalize, map, features, validate, pack 규칙을 분리한다. 최초에는 고정 응답과 합성 좌표를 사용하고 02에서 실제 추출기를 연결한다. 각 규칙은 파일 경로와 명시적 의존성을 갖는다.
- [x] snapshots/{snapshot_id}/raw, staging/{run_id}, derived/{task_key}, releases/{atlas_id}로 구분한다. 개인 사례는 이 트리에 넣지 않는다. 원본은 불변으로 두고 실패 사유와 재시도 가능 여부를 보관한다.
- [x] 작업자는 서로 다른 Parquet 조각을 쓴다. 한 집계 프로세스가 DuckDB로 중복, 외래키, 단위와 결측률을 검사한다. 순서가 정해진 논리 행의 해시와 실제 전송 파일 해시를 따로 보관한다.
- [x] Ryzen 3600에서 작업 합계 상한은 4 CPU 스레드, 16 GiB 메모리, GPU 0개다. 이번 시험은 CPU 2개와 스케줄러 메모리 8192 MB로 더 작게 실행했다. BLAS·DuckDB는 작업당 1스레드로 제한했다. SSD 실제 여유가 200 GB 미만이면 신규 대량 수집을 중지하고 소형 시험만 허용한다. WSL2 가상 디스크와 호스트 양쪽을 확인했다.

## Local evidence

Run `runs/v0.5/01/20261218T0045Z-f048/evidence.md` records PASS for 01-T1 through 01-T5. [Reproduce the fixture](../../../workflow/README.md) in WSL2. The local profile used a tighter limit of two logical CPUs and 8192 MB of scheduled memory with zero GPUs. The proposed four-thread configuration was not benchmarked. Both host and WSL free space exceeded 200 GB.

All eight integration and reader tests passed. The three independent builds took 5.756 to 6.130 seconds with no OOM. Peak sampled process-tree RSS was 255,508,480 bytes across those builds. Each added 700,416 allocated bytes to its local directory. A forced interruption after 512 bytes left no published shard. Recovery produced 12 unique commits. The synthetic fixture supports software checks only.

## 시험과 통과 기준

| 시험 | 방법과 합격 조건 |
|---|---|
| 01-T1 회계 | 12개 전부 추적, 정상 8·중복 1·격리 2·구조 없음 1. 구조 없음은 원래 추천 가능 대상으로 보존 |
| 01-T2 멱등성 | 같은 스냅샷으로 즉시 재실행하면 내려받기와 계산 규칙 재실행 각각 0건. 시간값을 제외한 논리 결과 동일 |
| 01-T3 증분 실행 | 정상 원본 1개 변경 시 그 입력과 의존 집계만 재계산. 나머지 7개 특성 해시 유지 |
| 01-T4 장애 | 조각 기록 중 강제 종료 후 재개. 불완전한 조각 공개 0건, 누락·중복 0건. 잘못된 스키마는 명시적 실패 |
| 01-T5 자원 | 독립 실행 3회에서 OOM 0건. 최대 RSS, 실제 디스크 증가량과 경과시간 보존. 스케줄러 선언만으로 측정 대체 금지 |

**산출물**은 로컬 프로필, workflow 실행 그래프, snapshot_manifest.json, quarantine.parquet, resource_usage.csv다. 실패 시 해당 규칙부터 복구하고 03에서 같은 fixture를 재사용한다. [Snakemake 자원 지정](https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html)과 [DuckDB의 Parquet 처리](https://duckdb.org/docs/stable/data/parquet/overview)를 참고한다.

**단계 종료** [이전 문서](00_baseline.md) · [다음 문서](02_structures.md) · [판정 기록](12_evidence.md)
