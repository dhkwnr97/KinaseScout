# 07 저비용 도킹과 경량 추론 선별

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱 CPU 및 RTX 2070 SUPER 8 GB

**선행 조건** 02, 04 후보와 별도 개발 자료

**목표**는 자원 적합성, 구조 품질과 사용자 의사결정의 증분 가치를 차례로 판정하는 것이다. 공개 참조 화합물만 이용한다. 알려진 결합 자세가 있는 구조 검증 세트와 활성 예측 검증 세트를 분리한다.

## 후보와 실행 순서

설치 전에 [07A 도킹 후보와 학술 사용 조건](07A_docking.md)을 확인한다. L0에서 시작하고 재채점 지원이 어려우면 사유를 남기고 Vina를 유지한다. 이 단계는 노트북과 K3s를 사용하지 않는다.

| 순서 | 실험군 | 시험 내용 |
|---|---|---|
| L0 | K3 실험 자료와 CPU AutoDock Vina | 기존 포켓에 redocking, 다른 구조에 cross-docking. 접촉과 활성의 기준선 분리 |
| L0-R | GNINA CNNscore | 동일한 Vina 자세를 재채점해 탐색과 순위 오류를 분리. 별도 학습이나 사용자 측 설치 없음 |
| L1 | protenix_tiny_default_v0.5.0 | 약 109.5 M 파라미터. 작은 입력 한 건으로 의존성·커널·메모리부터 검사 |
| L2 | protenix_mini_default_v0.5.0 | 약 134.06 M. 동일 입력으로 Tiny 대비 비용·품질 비교 |
| L3 | Boltz-2 제한 실행 | 구조만, 한 번에 한 복합체, diffusion sample 1개, max_parallel_samples 1부터 시험. 친화도 계산은 별도 취급 |
| L4 | protenix-v2 및 Boltz-2 표준 설정 | GPU 한 대에서의 비교. 로컬에 맞지 않으면 08의 임대 조건 적용 |
| L5 | AlphaFold 3 | 선행 실험이 신호를 보인 경우에만 08에서 표본 비교 |

[Protenix 공식 모델 표](https://github.com/bytedance/Protenix/blob/main/docs/supported_models.md)의 Tiny·Mini는 별도의 이전 체크포인트다. v2의 축소판이라고 표기하지 않는다. [Boltz의 추론 설정](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md)은 병렬 샘플을 제한한다. 모델 가중치가 작아지는 효과는 없다. 파라미터 수만으로 VRAM 적합성을 정하지 않는다.

## 구현 체크리스트

- [ ] [WSL GPU 환경](https://docs.nvidia.com/cuda/wsl-user-guide/)에서 드라이버, compute capability, 컨테이너 런타임, 실제 가용 VRAM과 필수 커널을 점검한다. 모델별 이미지를 나누고 checkpoint, MSA, template, seed와 처리 옵션을 동결한다.
- [ ] 시험용 공개 쌍 24개를 길이 3층 × 구조 지원도 2층 × 4개로 사전 선정한다. 계열 중복을 기록한다. 실험 정답이 없는 입력에는 pose 정확도를 부여하지 않는다. 별도로 동일 표적·결합부의 독립 실험 구조가 있는 quality set을 준비한다.
- [ ] 대표 1개, 각 층 1개씩 6개, 전체 24개 순으로 확장한다. 실패 시 VRAM, 비지원 연산, 입력 오류, 품질 실패를 따로 남긴다. 8 GB에서 OOM이 반복되면 원본 서열을 자르지 않고 LOCAL_UNSUPPORTED로 종료한다.
- [ ] [Vina](https://autodock-vina.readthedocs.io/en/latest/docking_basic.html)의 포켓 정의, ligand 양성자화, 탐색 영역, seed를 고정한다. 정답 pose를 직접 입력하지 않는다. 포켓 정렬 후 대칭 보정 ligand RMSD와 동일 접촉 정의의 F1을 함께 기록한다.
- [ ] 복수 pose는 정답을 보기 전에 정한 모델 내 순위 1개를 주 분석으로 쓴다. 최적 RMSD를 사후 선택하지 않는다. seed 3개 반복은 민감도 분석이다. 접촉이 모두 비어 F1이 정의되지 않는 경우를 별도 기록한다.
- [ ] K4-ref는 예측한 공개 참조 물질의 접촉만 추가하고, 같은 이웃에 접촉을 제거한 대조군과 비교한다. K4-direct는 공개 질의 자체의 복합체를 추론하는 별도 탐색이다. 사용자판 후보에서 제외한다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 07-T1 실행 | 각 시도에 대한 로그 100%, 데이터·체크포인트·설정 추적 가능. 로컬 적합 판정은 6개 모두 정상 종료와 OOM 0건. 실패 시 클라우드 소형 시험 후보 |
| 07-T2 자원 | 24개 중 최소 22개 정상 출력과 품질 필수 검사 통과를 초기 확대 기준으로 제안. 실패까지 포함한 시간·비용·메모리 표와 제외 이유 제출 |
| 07-T3 품질 | 동일 평가 가능한 교차 도킹 쌍 12개 이상에서 Vina 대비 접촉 F1 차이 중앙값 +0.05 이상, RMSD 2 Å 이하 성공률 저하 5%p 이내를 탐색 기준으로 제안. 평가 불가·실패율 병기 |
| 07-T4 가치 | 개발용 계열 제외 검증에서 K4-ref와 K3의 짝지은 Brier 차이가 음수이고 접촉 제거 대조보다 개선. 지원 표적 증가 수와 건당 비용 산출. 시험 표본 부족은 미확정 |

T2–T4는 고비용 비교 진입을 위한 사전 제안이며 외부 확률 승인 기준이 아니다. 24개 자원 표본에서 Brier 유효성을 결론 내리지 않는다. 공개 개발 데이터에서 별도 K4-ref 재현이 필요하다. 결과를 본 뒤 지표를 선택하지 않는다.

**산출물**은 model_inventory.csv, pilot_inputs.jsonl, resource_profile.csv, pose_quality.csv, increment_report.md다. 모두 실패하면 K3 출시 경로를 유지한다.

**단계 종료** [이전 문서](06_k3s.md) · [다음 문서](08_cloud.md) · [판정 기록](12_evidence.md)
