# 02 실험 구조 정합과 K1–K3 계산

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱 CPU

**선행 조건** 01

[연구 계획 §3](../RESEARCH_PLAN.md)의 기호와 수식을 따른다. 이 단계의 결과는 실험 템플릿 기반의 최초 Atlas다. 예측 구조를 넣지 않은 판을 계속 보관한다.

## 구현 체크리스트

- [ ] PubChem CID·전체 InChIKey·입체 SMILES와 원본 식별자를 연결한다. 동일 모체, 염과 이성질체를 구분한다. assay ID에서 종, UniProt, isoform, construct, 변이, PDB ID, chain과 KLIFS ID까지 추적한다.
- [x] [KLIFS](https://klifs.net/swagger/), PDB, PubChem의 고정 원본과 조회일·응답 해시를 남긴다. AlphaFold DB·AlphaFill은 별도 출처 층으로 격리한다. PDB와 PDB-REDO의 동일 실험을 중복 계수하지 않는다.
- [x] 구조별 85개 잔기, 정렬 위치, 관측 여부, 좌표, DFG·αC 상태와 ligand별 접촉 지문을 저장한다. 위치를 관찰할 수 없으면 0 접촉으로 변환하지 않는다. ATP와 다른 결합 부위를 분리한다.
- [x] K1은 대응 위치 잔기 일치율, K2는 공통 위치의 Cα 거리 패턴과 상태별 집계, K3은 화합물 유사도로 재가중한 접촉 위치 보존도다. D0와 음성 기준점에서는 양성 전이 항을 끈다.
- [ ] 원본 매핑은 공유하되 템플릿 허용 목록, 거리 척도, 이웃 검색과 상태 집계는 훈련 fold마다 다시 만든다. 공개판 전체에서 계산한 특성을 검증에 그대로 쓰지 않는다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 02-T1 매핑 | 192개 참조 열 전부 상태가 기록됨. 미매핑 허용. 모든 충돌과 무작위 30개를 독립 대조하고 해결하지 못한 오매핑 사용 0건. 별도 검토자 미확보 시 감사 대기 |
| 02-T2 K1·K2 | 동일 구조에서 유효한 유사도 1, 좌표 회전·이동 후 변화 1e-6 이하. 69개 위치는 보류, 70개는 상태 등 나머지 조건 충족 시 계산. 60·80개 민감도 표 보존 |
| 02-T3 K3 | §3의 4개 위치 fixture에서 0.8과 0.2를 재현. 관측 가중치 비율 0.799는 보류, 0.800은 허용. 분모 0이면 결측과 사유 반환 |
| 02-T4 누출 | 시험 계열과 같은 모체의 템플릿, 기준일 이후 자료, 같은 실험의 중복 기여 0건. 제외 ligand 지문을 바꿔도 훈련 특성 동일 |
| 02-T5 유용 범위 | 후보 5개 중 근거가 있는 수의 분포, 표적·계열별 매핑률, K3 지원률과 결측 사유를 제출. 지원 사례 0이면 해당 모형은 NOT_ESTIMABLE |

**산출물**은 assay_map.csv, structure_manifest.jsonl, residue_map.parquet, ligand_contacts.parquet, coverage.csv, exclusions.csv다. 불확실한 표적은 제외 이력을 남기고 기존 추천으로 복귀한다. K1 단독 개선은 서열 효과로 해석한다. [KLIFS의 85개 포켓 정의](https://pubmed.ncbi.nlm.nih.gov/23941661/)를 참고한다.

**단계 종료** [이전 문서](01_local_atlas.md) · [다음 문서](03_services.md) · [판정 기록](12_evidence.md)

## Local pilot akt-pilot

[Adapter and replay](../../../workflow/structures/README.md) · [Evidence](12_evidence.md)

02-T1 remains BLOCKED for independent review of 44 records. Full chemistry identity matched 3 public compounds in the pilot. T2–T3 passed on numerical fixtures and four experimental self-checks. T4 passed on synthetic training filters, with zero eligible templates in every real fold. T5 reports 0/323 supported D1 lists and no estimable structural contrast. No model used a proxy mapping. Full chemistry coverage, real fold-specific fitting, multi-state aggregation and independent review remain open.

## [Construct review and exploratory control](../CONSTRUCT_AUDIT.md)

- [x] 02-T1 source audit completed for 44/44 assays. All have supplier, product, lot and matching accession.
- [ ] 02-T1 independent review pending for 44/44. No historical construct verified.

- [x] [AKT2 follow-up](../CONSTRUCT_AUDIT.md#akt2-certificate-follow-up) confirms 481/481 canonical residues across six suffixed PV3184 lots. Exact linkage and independent review remain pending. No eligible structures changed. Phase 04 inputs are unchanged.

- [x] [AKT pocket check](../CONSTRUCT_AUDIT.md#akt-pocket-cross-check) reproduced 85/85 canonical matches per structure across four structures. AKT1 supplier inquiry closed without a certificate per user report. 02-T1 remains pending independent review. Phase 04 structural support is unchanged.

## Exploratory evidence inventory

- [x] Assign [44 evidence grades](../construct_grades.csv) with A 0, B 1, C 17 and D 26. Two runs reproduced the same file hash.
- [x] Verify 18 complete pocket matches against annotated UniProt domains. Audit the public structure snapshot and preserve the original eligibility column.
- [ ] Independent review remains pending. The [100 public matches](../POCKET_RESULTS.md) are exploratory only. Approved support remains 0/323.
