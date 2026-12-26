# 07A 도킹 후보 선정과 학술 사용 조건

[목차](README.md) · [07 파일럿](07_pilot.md) · [08 클라우드](08_cloud.md)

**결정**은 Vina로 후보 자세를 만든 뒤 동일한 자세를 GNINA로 재채점하는 시험 하나를 먼저 추가하는 것이다. K3의 핵심인 ‘어느 잔기에 접촉하는가’를 개선하는지 본다. 계산량이 문제가 되면 QuickVina 2 또는 Uni-Dock 중 하나만 추가한다. 도구를 모두 설치하는 작업은 범위에서 제외한다.

## 후보별 판단

학술 무상 여부는 공개 자료에서 확인한 출발점이다. 표의 라이선스는 링크된 코드나 제품에 관한 정보다. 실행 파일·가중치·데이터와 유료 기관 계약의 적용 범위를 출시 전에 다시 확인한다.

| 도구와 근거 | 이 프로젝트에서의 역할 | 접근 조건과 결정 |
|---|---|---|
| [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina) | ATP 포켓을 아는 경우의 CPU 기준선 | Apache 2.0. 기본 채택 |
| [smina](https://sourceforge.net/projects/smina/) | 같은 자세의 다른 점수 함수나 국소 최소화 비교 | SourceForge는 GPLv2 표기. 빌드와 의존성 확인. GNINA 이득의 원인 분석 시 선택 |
| [QuickVina 2 / QuickVina-W](https://github.com/QVina/qvina) | 2는 정해진 포켓의 CPU 탐색 가속, W는 넓은 영역 탐색 | 저장소 Apache 2.0 표기. 배포 바이너리별 확인. W는 포켓 미상 시험으로 분리 |
| [GNINA](https://github.com/gnina/gnina) | 고정 pose를 CNN으로 재정렬 | OpenBabel 포함 구현은 GPL 관련 조건 확인. Apache만 적용하려면 공식 안내의 의존성 제거 요건 확인. 첫 추가 비교군 |
| [Uni-Dock](https://github.com/dptech-corp/Uni-Dock) | 한 표적에 많은 참조 ligand를 처리하는 GPU 처리량 시험 | 현 저장소 Apache 2.0. 과거 버전 조건 차이 확인. 실제 대량 대기열이 생길 때 검토 |
| [DiffDock](https://github.com/gcorso/DiffDock/blob/main/README.md) | 결합 위치 미지 조건의 확산 기반 자세 생성 | 공식 README상 코드·가중치 MIT. 포켓을 알려준 방법과 따로 평가 |
| [SurfDock](https://github.com/Intelligent-Drug-Discovery-Lab/SurfDock) | 단백질 표면 정보의 추가 가치 | 저장소 MIT. 가중치·표면 생성 의존성은 별도 확인. DiffDock 이후 선택 |
| [rDock](https://rdock.github.io/about/) | Vina 계열과 다른 CPU 탐색의 교차 확인 | 해당 공개판 LGPLv3. 기존 도구들이 같은 실패를 반복할 때 검토 |
| [Glide](https://my.schrodinger.com/support/article/383) | 기관 환경에서 상용 비교군 | 무료 학술 Maestro에 Glide가 포함되지 않는다. 기관의 연산·클라우드 허용 범위를 확인한 경우만 |
| [GOLD](https://support.ccdc.cam.ac.uk/support/solutions/articles/103000306236-how-does-the-gold-licensing-system-work-) | 독립 탐색 엔진 비교군 | CSD-Discovery·Enterprise 또는 별도 옵션의 GOLD 사용권 확인. 학술 소속만으로 무료라고 가정하지 않음 |
| [RosettaLigand](https://docs.rosettacommons.org/docs/latest/getting_started/FAQ) | 측쇄 유연성에 따른 실패 원인 분석 | Rosetta 학술 라이선스 무료. 적격성·사용 계약 확인 후 소수 사례로 제한 |
| [HADDOCK3](https://github.com/haddocking/haddock3/blob/main/DISCLAIMER.md) | 독립적인 잔기 제약 정보의 가치 평가 | CNS 사용 모듈의 비영리 조건과 상용 허가를 구분. 평가용 공결정 접촉을 제약으로 주지 않음 |
| [Chai-1](https://github.com/chaidiscovery/chai-lab) | 단백질·ligand 공동 구조 예측 대조군 | 코드·가중치 Apache 2.0. Boltz·Protenix와 같은 비교군에서 필요할 때만 검토 |

## 최소 비교 프로토콜

- [ ] 07의 실험 구조 정답 세트에서 같은 수용체 상태와 동일 ligand의 protomer·입체화학·탐색 상자·seed를 고정한다. 정답을 사용해 시험 후보 수나 상자를 조정하지 않는다.
- [ ] Vina가 만든 상위 최대 10개 자세를 저장한다. 개수가 부족하면 실제 개수를 기록한다. 좌표와 원자 대응을 고정하고 Vina 자체 순위 1위와 GNINA의 score_only 모드에서 CNNscore가 가장 높은 한 개를 비교한다. 동점은 기존 순위로 푼다. CNNaffinity와 CNNscore를 혼용하지 않는다.
- [ ] 재채점 전후 원자 대응과 좌표를 대조한다. 최소화·재도킹으로 바뀐 자세는 별도 실험군으로 분리한다. GNINA 실패는 Vina 복귀로 집계한다. 점수 척도가 다른 엔진의 수치를 평균하지 않는다.
- [ ] 정확한 후보가 처음부터 있는지 진단한다. 포켓 정렬 후 대칭 보정 RMSD 2 Å 이하가 후보 중 하나라도 있는 비율과 최종 1위가 충족하는 비율을 함께 낸다. 후보 중 최선의 자세는 사후 진단에만 쓴다.
- [ ] 후보에는 정답이 자주 있으나 1위가 틀리면 재채점을 우선한다. 후보에도 정답이 없으면 포켓 상태, ligand 준비와 탐색 범위부터 감사한다. 알려진 포켓과 blind docking의 결과를 합산하지 않는다.
- [ ] 위치별 접촉 판정 규칙과 결측 마스크를 모든 엔진에 동일 적용한다. 품질·비용 선별을 개발 세트에서 끝내고 K4-ref의 외부 확인은 한 후보로 제한한다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 07A-T1 권리 | 빌드 전에 도구·버전·코드·외부 의존성·가중치·라이선스 출처와 허용 용도 기록. 불명확한 범위에는 사용하지 않음 |
| 07A-T2 공정성 | 두 점수 함수의 입력 pose ID 집합과 좌표 일치, 정답에 의한 순위 선택 0건, 원자 대응 실패 보고 |
| 07A-T3 품질 | 07-T3의 동일 교차 도킹 기준 적용. 07-T4에서 추가 활성 예측에도 개선이 있어야 수치 모형 후보로 이동 |
| 07A-T4 속도 | 가속기 선택 시 동일 장비 조건의 기준과 비교해 준비·전송 포함 초당 처리량 2배 이상을 초기 목표로 둔다. 접촉 F1 차이 중앙값 ≥ −0.02, RMSD 기준 성공률 저하 ≤ 5%p. 장비가 다르면 비용당 처리량도 별도 보고 |

속도 시험은 추가 계산 경로를 선택하는 기준이다. 품질 향상이나 사용자 확률 승인을 대신하지 않는다. 작은 표본에서 차이가 불명확하면 Vina를 유지한다.

## 라이선스 기록과 공개판 경계

license_inventory.csv에 tool, version, artifact, source_url, checked_at, academic_use, cloud_use, redistribution, output_use, commercial_use, decision, reviewer를 남긴다. 승인 상태는 ALLOWED, RESTRICTED, UNKNOWN으로 관리한다.

- 개인 프로젝트가 학술·비영리 자격에 해당하는지와 소속 기관 계약을 구분한다. 기관 라이선스가 있어도 타사 GPU 인스턴스 사용 권한이 자동으로 생긴다고 가정하지 않는다.
- 개발용 실행, 코드·이미지 배포, 모델 가중치 배포, 생성된 접촉 요약의 Zenodo 공개, 기업 사용자의 활용을 각각 판정한다. 코드의 GPL 조건만으로 산출물의 라이선스를 단정하지 않는다.
- 공개판은 허용된 요약 자료만 포함한다. 권리가 불명확하면 해당 산출물과 의존 모델을 분리하고 허용 자료만으로 다시 생성한다. 사용자가 도킹 엔진을 설치할 필요는 없다.
