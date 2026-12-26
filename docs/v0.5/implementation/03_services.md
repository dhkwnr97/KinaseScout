# 03 SeaweedFS와 Airflow 정기 빌드

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱 WSL2·Compose

**선행 조건** 01, 실제 구조 통합에는 02

S3 호환 저장소는 **SeaweedFS로 확정한다.** 로컬 파일 프로필은 작은 테스트와 장애 복구를 위해 유지한다. MinIO와 이중 운영하지 않는다.

## 구현 체크리스트

- [x] infra/compose/에 storage와 scheduler 프로필을 분리한다. SeaweedFS 단일 노드, PostgreSQL, 버전에 맞는 Airflow 서비스와 로컬 실행기를 고정한다. CPU 추론용 작업 환경은 Airflow와 별도 고정한다.
- [x] 로컬 전용 S3 접속부터 시작한다. 익명 접근을 차단하고 원본 적재, 작업자, 집계, 배포 역할별로 권한을 나눈다. 06의 일회성 실습에는 저장소 접근을 열지 않는다. 비밀값과 관리 포트를 공개하지 않는다.
- [x] Airflow DAG는 변경 확인, snapshot 확정, Snakemake 배치 요청, 품질 감사, 배포 후보 생성만 관리한다. 작업 간에는 batch_id, URI와 해시만 보낸다. 정기 실행은 주 1회, 동시 활성 빌드 1개다. 수동 재실행도 같은 작업 키를 쓴다.
- [x] 네트워크 429는 Retry-After를 지키고 5xx는 지수 지연으로 최대 3회 재시도한다. 인증 오류와 잘못된 구조 매핑은 별도 처리한다. Airflow 재시도가 외부 작업을 재제출하지 않도록 원장에 고유 키를 둔다.
- [x] 객체는 불변 키에 기록한 뒤 SHA-256을 검증한다. 최종 manifest를 마지막에 등록한다. 다중 객체 rename의 원자성을 가정하지 않는다. 같은 SSD의 사본은 장비 장애용 백업이 되지 않으므로 공개 fixture로 별도 복구 시험을 한다.

## 시험과 통과 기준

### Offline trial 20261218T0045Z

[Reproduction and access matrix](../../../infra/README.md) · [Compose](../../../infra/compose/compose.yaml) · [DAG](../../../infra/dags/weekly_atlas.py) · [Ledger](../../../infra/dags/atlas_queue.py)

The first offline run passed T3 and T4. The default Docker socket was unavailable. See `runs/v0.5/03/20261218T0045Z/evidence.md`.

### Rootless follow-up

The disposable engine trial in `runs/v0.5/03/rootless-0549/evidence.md` passed T1–T5 on the synthetic fixture after storage, permissions and memory fixes. Scheduled and manual triggers produced one verified candidate. S3 recovery and Airflow orchestration were separate checks. The checkboxes apply to this fixture only. The weekly service is not installed or left running. See the [reproduction notes](../../../infra/README.md).

| 시험 | 합격 조건 |
|---|---|
| 03-T1 저장소 | 01의 fixture를 파일과 SeaweedFS에서 각각 처리해 논리 행 해시 일치. 익명 읽기·쓰기와 작업자의 출시 경로 쓰기 모두 거부 |
| 03-T2 복구 | 임시 시험 볼륨의 서비스 재기동 후 원본 해시 일치. 중간 업로드 실패 시 불완전 manifest 노출 0건 |
| 03-T3 재시도 | 429, 503, 정상 응답 순으로 모의해 완료 1건. 401은 반복 호출 0건. 동일 배치 두 번 제출 시 물리 작업 1건 |
| 03-T4 일정 | 주간 실행과 수동 실행 충돌, PC 중단 후 재개를 모의해 마지막 정상 스냅샷 이후 변경분만 처리. 외부 공개 0건 |
| 03-T5 장비 | 모든 서비스와 대표 CPU 작업 동시 실행 시 OOM 0건. 합산 호스트 사용량 28 GiB를 넘으면 동시성을 줄여 재시험 |

**산출물**은 compose.yaml, DAG, 역할별 접근표, run_ledger, 장애 모의 로그, 메모리 그래프다. 저장소 실패 시 마지막 검증판을 유지한다. [SeaweedFS](https://github.com/seaweedfs/seaweedfs), [S3 자격 증명 구현](https://github.com/seaweedfs/seaweedfs/blob/master/weed/command/s3.go), [Airflow Compose 안내](https://airflow.apache.org/docs/apache-airflow/stable/start/docker.html)를 확인한다.

**단계 종료** [이전 문서](02_structures.md) · [다음 문서](04_bayes.md) · [판정 기록](12_evidence.md)
