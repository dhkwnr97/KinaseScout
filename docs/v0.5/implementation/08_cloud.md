# 08 클라우드 GPU 임대와 AlphaFold 3 확대 판정

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 유료 GPU, 로컬은 모의 시험만

**선행 조건** 03·07. 06과 독립

유료 실행은 프로젝트 소유자가 서비스, 시간, 비용 상한과 전송 범위를 확정한 뒤 시작한다. 이 문서는 임대를 실행하거나 허가하지 않는다. 공개 입력만 사용한다. 사용자 도구는 이 워크플로를 호출할 수 없다.

## 확대 순서

1. **모의 실행.** 제공자 API를 흉내 낸 시험에서 견적, 생성, 상태 조회, 업로드와 종료를 연습한다. 원장과 종료 감시기를 먼저 만든다.
2. **단일 GPU 적합성.** 07에서 호환성 또는 메모리 때문에 진행하지 못한 경우 지원 GPU 한 대로 1개와 6개 시험만 먼저 한다. 품질·비용 신호가 있는 후보는 24개까지 확장한다. GPU 종류는 측정 VRAM과 소프트웨어 지원, 가중치·MSA 저장 공간을 기준으로 고른다.
3. **표준 모델 비교.** Boltz-2와 protenix-v2를 동일한 허용 쌍에서 평가한다. 가벼운 방법이 더 좋으면 그 결과를 보존한다. 07-T2~T4를 통과한 후보가 있을 때만 AF3 비교를 계획한다.
4. **AF3 소표본 비교.** [공식 설치 안내](https://github.com/google-deepmind/alphafold3/blob/main/docs/installation.md)의 Linux·GPU·전체 DB 최대 약 1 TB 요구를 반영한다. CPU 자료 준비와 GPU 추론의 비용을 분리한다. [모델 및 출력 조건](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md)과 다른 모델별 조건을 확인하고 이용 권한이 없는 경로는 건너뛴다. 같은 품질 세트에서 최선의 경량 후보를 대조군으로 07-T3을 재평가한다.
5. **대규모 배치.** 비용 상한 내에서 최선의 기존 후보보다 유용한 경우에만 1대에서 2대로 확대한다. 3대째는 처리 대기와 전송 병목을 측정한 뒤 판단한다. 사용 허가가 불분명한 출력과 그 파생 모델은 연구 저장소에 격리한다.

## 구현 체크리스트

- [ ] lease_id, provider_resource_id, owner, task_key, expiry_utc, max_cost, state, last_seen, cleanup_status를 지속 저장한다. 생성 요청이 timeout이면 원격 태그와 기존 ID를 조회한다. 생성 여부를 모를 때 자동으로 한 대 더 만들지 않는다.
- [ ] 예상 상한에 GPU 임대료, 준비·대기·재시도, 디스크·백업, 네트워크와 공인 주소 비용을 포함한다. 과금 주기 단위로 올림한다. 잔여 예산으로 진행 중인 작업 종료까지 감당할 수 없으면 신규 제출을 중단한다.
- [ ] 로컬 PC가 꺼져도 작동할 제공자 측 시간 제한 또는 별도의 감시기를 확보한다. 확인되지 않으면 감독 가능한 짧은 실행만 허용한다. 장기 키를 임대 이미지에 굽지 않는다.
- [ ] 결과를 조각별 회수하고 검증한다. 회수가 실패해도 종료 시각을 넘기지 않는다. 누락 조각은 재계산으로 돌린다. 종료 후 공급자 상태와 남은 볼륨·주소를 다시 조회한다.
- [ ] [Runpod](https://docs.runpod.io/pods/manage-pods)은 Pod와 네트워크 볼륨, [Vast.ai](https://vast.ai/article/getting-started-with-comfy-UI)는 인스턴스 제거와 잔여 저장소, [AWS EC2](https://docs.aws.amazon.com/AWSEC2/latest/UserGuide/terminating-instances.html)는 인스턴스 종료와 EBS DeleteOnTermination 정책을 별도로 확인한다. 공유 자원 삭제는 금지한다.

## 작업자 분리

임대 인스턴스는 독립 실행하고 데스크톱에서 허용한 공개 입력과 결과 파일만 교환한다. 가정의 K3s, 노트북, SSH 개인키 또는 내부 저장소 접근 권한을 임대 장비와 공유하지 않는다. [07A](07A_docking.md)에서 클라우드 사용이 허용된 도구만 보낸다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 08-T1 모의 | 정상, 생성 응답 유실, OOM, 로컬 종료, 업로드 실패, 취소의 6개 시나리오에서 중복 임대 0, 소유하지 않은 자원 변경 0, 종료 누락 0 |
| 08-T2 비용 | 상한 미설정·초과 견적·권한 미확인에서 유료 생성 0건. 실제 임대는 만료 전 종료 요청과 사후 원격 조회 증빙 필수 |
| 08-T3 확대 | 07 판정표와 동일한 자료에서 모델별 성공률, 접촉 F1, Brier 변화, 새 지원 표적당 총비용 비교. 비용 분모가 0이면 개선 단가를 산출하지 않음 |
| 08-T4 종료 | 실행 중인 대상 GPU 0대, 소유한 잔여 유료 자원 0개 또는 승인된 보존 목록과 일치. 청구 반영 지연 시 비용 확인은 PENDING 유지 |
| 08-T5 격리 | 모의 전송 목록에 허용한 공개 입력과 실행 명세만 존재. kubeconfig, K3s 토큰, SSH 개인키와 개인 사례 0건 |

**산출물**은 estimate.json, lease_ledger.csv, cost_actual.csv, output_receipts.jsonl, cleanup_report.md다. 모의·실제 실행을 구별한다. 비용이나 권한이 맞지 않으면 GPU 트랙만 HOLD로 닫는다.

**단계 종료** [이전 문서](07_pilot.md) · [다음 문서](09_validation.md) · [판정 기록](12_evidence.md)

## Local simulation only

T1 and T5 passed mock checks. T2 passed the mock budget and permission cases. T3 depends on Phase 07. Live T2 and T4 are not applicable. No real allocation, cloud adapter, provider credentials, or uploads. The real budget remains USD 0. See [mock implementation](../../../infra/mock_lease.py) and `runs/v0.5/08/20261218T0555Z/cleanup_report.md`. The live implementation boxes remain unchecked.
