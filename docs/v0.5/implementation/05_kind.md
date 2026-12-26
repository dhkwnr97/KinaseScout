# 05 kind에서 배치 작업과 장애 시험

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱 WSL2·CPU

**선행 조건** 03

**목표**는 Docker에서 실행한 동일한 Atlas 작업을 로컬 Kubernetes Job으로 실행하고, 중복 실행에도 최종 결과를 한 번만 기록하는지 검증하는 것이다. kind의 여러 컨테이너 노드는 한 물리 호스트의 자원을 공유한다.

## 구현 체크리스트

- [ ] infra/k8s/base와 overlays/kind를 분리한다. 전용 kube context, namespace, 서비스 계정, Secret, ResourceQuota와 CPU·메모리 요청/제한을 둔다. 기존 클러스터에 영향을 주는 전역 명령은 사용하지 않는다.
- [ ] 단일 노드부터 시작한다. 필요하면 control-plane 1개와 worker 2개 구성을 시험한다. 고정 태그의 로컬 이미지를 kind load docker-image로 적재하고 실제 이미지 ID를 기록한다. 로컬 로드 경로에서는 imagePullPolicy를 IfNotPresent로 둔다.
- [ ] 공개 fixture 12개 조각을 Indexed Job으로 분할한다. 최초 parallelism 2, backoffLimit 2, activeDeadlineSeconds 600, ttlSecondsAfterFinished 900을 시험한다. 로그 수집을 TTL보다 먼저 끝낸다.
- [ ] 초기에는 고정 fixture를 이미지에 포함한다. 다음 시험은 kind Pod에서 접근 가능한 전용 시험용 SeaweedFS를 쓴다. Pod의 localhost를 호스트 저장소 주소로 사용하지 않는다.
- [ ] Pod 재실행을 허용하고 조각별 결과는 불변 키와 원장의 고유 제약으로 한 번만 확정한다. 하나의 키에서 다른 해시가 발견되면 충돌로 격리한다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 05-T1 동등성 | 로컬과 Job의 12개 논리 결과 및 실패 분류 일치. 물리 실행 횟수와 논리 완료 건수 별도 기록 |
| 05-T2 일시 장애 | 시험 Pod 하나를 처리 도중 중단한 뒤 재시도하여 12개 전부 회수, 중복 완료 0건 |
| 05-T3 영구 장애 | 고의 불량 조각에서 무한 재시도 없이 실패 상태와 사유가 남고 새 릴리스 생성 0건 |
| 05-T4 제한 | 잘못된 자격 증명은 읽기 거부. 할당량 초과 요청은 거부 또는 Pending 사유 확인. 권한을 확대하지 않고 정상 fixture 재실행 |
| 05-T5 정리 | 완료·실패 Job의 이벤트와 로그 보존. TTL 경과 후 정상 작동하는 controller의 정리 여부 확인. 정리 후에도 결과 조회 가능 |

**산출물**은 매니페스트, 실행 기록, 재시도 횟수, 정리 전후 객체 목록이다. 이 결과는 로컬 Kubernetes 실습으로 기록한다. 물리 호스트 간 분산 실행 증거는 06을 수행한 경우에만 별도로 수집한다. [kind 빠른 시작](https://kind.sigs.k8s.io/docs/user/quick-start/), [Kubernetes Job](https://kubernetes.io/docs/concepts/workloads/controllers/job/), [TTL](https://kubernetes.io/docs/concepts/workloads/controllers/ttlafterfinished/)을 참고한다.

**단계 종료** [이전 문서](04_bayes.md) · [다음 문서](06_k3s.md) · [판정 기록](12_evidence.md)

## Local preflight · BLOCKED

The WSL2 rootless engine reported cgroup v2 with driver none. The session runs without systemd or a delegated CPU controller. Neither kind nor kubectl was installed. See the [kind rootless prerequisites](https://kind.sigs.k8s.io/docs/user/rootless/) and `runs/v0.5/05/preflight/environment.txt`. No global host settings, cluster contexts or physical devices were modified. T1–T5 remain unrun.
