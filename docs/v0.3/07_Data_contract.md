# 07 · 로컬 데이터 계약과 GNN 파일럿

[목차](README.md) · [입력 지문](local_inputs.tsv) · [판정](04_Validation_protocol.md)

경로는 저장소 기준이다. 2026-12-13에 아래 CSV의 헤더와 레코드 수, 압축 파일 자체의 SHA-256을 확인했다. 행 수는 중복 제거 전이다. DT-Kinase는 아카이브의 README와 목록 일부를 확인했다. KiRHub의 결과 행은 이 목록에 포함하지 않았다. 로컬 파일 보유 여부와 학습·재배포 허용 여부를 따로 확인한다.

## A. PKIS1 분석 집합 만들기

`data/raw/informers-1.0.2/data`에서 `reference.load`의 세 파일 무결성 검사를 유지한다. 하위 `original_data/pkis1`의 `pkis1_1uM_raw.csv`와 `PKIS_screening_data.csv.gz`, `data/raw/PKIS/3. PKIS Nanosyn Assay Heatmaps.xlsx`가 추가로 필요하다.

| 파일 | 고정 SHA-256 |
|---|---|
| 1 µM 원본 | d708ed8330bc20426e0a28f1e5b61b4bddc77180aceab263fdc333fb0f97337a |
| screening gzip | 81d7f9f82f7ee8e6b0f38dafe523da7254aaabe9449758a056372511d7868ad0 |
| 저자 heatmap | b3da1e71367f36f1baa9f78bc7a3d88b7a1e3df65bc707877c0e02ca84c007c3 |

1. screening 표의 Nanosyn 1 또는 0.1 µM assay 설명에서 ` mean inhibition` 앞부분을 취한다. ` mutant` 및 ` (splice variant)` 문자열을 제거하고 소문자 영숫자만 남기는 처리는 **기존 열 정렬 전용**이다. 원본 열 이름 마지막 밑줄 뒤의 ASSAY_CHEMBL_ID를 연결한다. 224개 중 패널의 서로 다른 192개 순서를 재구성한다. 0.1 µM 측정값은 주 분석에 사용하지 않는다.
2. 364개는 RDKit 전체 InChIKey로 연결한다. 기존 예외 두 건은 `70682205 → CHEMBL1909346`, `70696859 → CHEMBL1909348`이며 앞 14자리 연결성과 해당 파일 해시를 함께 확인한다. 이를 일반적인 입체 이성질체 병합 규칙으로 사용하지 않는다. 총 366개 일대일 대응을 요구한다.
3. `PKIS HeatMap 1uM` 시트의 4–372행 A열 이름을 같은 방식으로 정규화해 COMPOUND_NAME과 연결한다. C열의 저자 계열이 분자마다 하나인지 확인한다. 무작위 scaffold 분할로 대체하지 않는다.
4. 원본 빈칸은 별도 결측으로 보존한다. 기존 처리와의 차이를 감사할 때만 빈칸을 0으로 놓고 100으로 나눠 [0,1]로 자른 뒤 비교한다(절대 허용오차 $10^{-10}$). 42행의 결측 44칸과 별개로 `44571449 / CHEMBL475761`에서 ERBB4 원본 95.37%, 처리본 47.94% 등 불일치가 있다. 해당 43행을 훈련과 평가에서 모두 빼면 323개, 31계열이다. 모델 입력은 남은 처리본 분율을 사용한다. 제거한 행과 이유를 저장한다.
5. 원천 파일이나 연결 검사가 실패하면 주 분석은 blocked로 남긴다. 전체 366행 회귀 시험과 독립 모듈 시험은 계속한다.

## B. 새 자료의 배정

| 위치 | 확인된 내용 | 최초 사용과 금지 사항 |
|---|---|---|
| `ref_gitrepos/KinConfBench-main/data` | allpdb summary 1,701행 73열, sequence/SMILES 1,420행 4열, CIF 9개 | PDB chain·종·상태·리간드 매핑 시험. 요약 행 수를 로컬 좌표 수로 간주하지 않는다. 활성 정답으로 사용 금지 |
| `ref_gitrepos/HuKSA/data` | kinase metadata 536행, compounds × kinases 794행과 SMILES 외 464열, atlas 794행 | family·UniProt 후보 매핑. pActivity의 결측·출처를 확인하기 전 학습 금지. UMAP·선택성 등 전체 자료 요약은 입력 금지 |
| `data/raw/kinase-modelling-main/data/kinase200.csv.gz` | 216,858행 33열, target_id 198종 | 첫 GNN 정량 사전학습 후보. source·endpoint 구분 |
| 같은 위치의 `kinase1000.csv.gz` | 137,962행 33열, target_id 66종 | 200과 중복을 조사하는 축소 대조. 별도 독립 검증으로 세지 않는다 |
| `data/raw/KinomeMETA/kinase_activity.csv` | 484,744행 48열 | assay_id, doc_id, DOI, variant_id, canonical_smiles, standard_relation 등 원천 추적. 표적 ID의 의미를 확인한 뒤 결손 보완에만 사용 |
| `data/raw/DT-Kinase/dt-kinase-dataset-v1.0.0.tar.gz` | 644,388,074 bytes, 내부 설명상 ChEMBL 35, CC BY-SA 4.0 | 별도 이진 보조 과제 또는 구현 점검. 정량 endpoint와 통합 금지 |
| `data/raw/KiRHub` | 보충자료와 WT 정보 workbook | 메타데이터 전용. 학습·튜닝·특징 선택·중복 확인을 위해 결과를 열지 않는다 |

DT-Kinase는 스트리밍으로 일반 파일 중 `dataset_clean/{README.md,LICENSE,SHA256SUMS.txt}`와 `dataset_clean/kinase_splits/kinase_human/{train,val,test}.csv`만 허용한다. 절대 경로, 상위 이동, 링크, 중복, AppleDouble 항목을 거부하거나 건너뛰고 무차별 압축 해제를 피한다. 내부 해시와 헤더를 대조한다. 문서상 양성 pChEMBL ≥6, 음성 <5, 중간값 제외다. 행별 label·split·shared_scaffold와 정의 불일치는 격리한다. human과 all, scaffold_splits의 같은 측정을 여러 번 세지 않는다. 제공 test는 외부 사전학습에도 넣지 않는다. GitHub ZIP의 코드, pickle, pth는 자동 실행·역직렬화하지 않는다.

KiRHub는 허용한 S1 약물 ID·구조와 S2 표적 설명, S4 9행 헤더만 읽는 별도 리더를 둔다. workbook 전체 DataFrame 변환을 피한다. 가짜 workbook의 결과 행에 접근하면 실패하는 시험을 둔다. 04의 승인 전에는 결과를 담은 캐시도 생성하지 않는다.

## C. 사전학습 허용 검사

- 원본 위치·해시·버전·약관·사용 범위·원논문과 각 단계 행 수를 보존한다. 미확정 출처·조건은 별도 격리하고 로컬 연구와 가중치 배포 허용을 구분한다.
- 원본 SMILES와 표준화 parent, full InChIKey, connectivity, Murcko scaffold, target accession·구성체, 출처 문서·assay ID를 함께 보관한다. 화학 표준화 버전을 고정하고 파싱 실패·다중 성분 모호성은 제외한다. 문서와 assay 및 동일 측정 식별자로 중복을 제거한다. 요약값과 원자료의 중복 여부가 불명확하면 단일 출처만 쓴다.
- 전체 PKIS1과 KiRHub 메타데이터에서 만든 차단 목록으로 겹치는 parent·connectivity, 동일한 비어 있지 않은 scaffold, Morgan 유사도 ≥0.60, 동일 출처 연구를 사전학습과 검증 양쪽에서 제외한다. 빈 scaffold는 동일 계열로 일괄 묶지 않는다. ID나 문헌을 확인할 수 없는 행은 격리한다. 차단 목록 자체를 만들 수 없으면 해당 실험은 blocked다. 남은 집합의 최근접 유사도 분포와 제외 사유별 수를 기록한다.
- 첫 실험은 kinase200 단독으로 진행한다. 인간 단일 표적, WT 확인, `relation =`, 유한한 `pchembl_value_Median`, IC50·Ki·KD 중 하나만 활성화되고 EC50·other는 0인 행으로 제한한다. 혼합 endpoint와 검열값을 임의 변환하지 않는다. source × endpoint × accession별로 별도 출력 열을 만들고 결측은 손실에서 제외한다. 농도 1 µM 억제율에 대한 직접 정답으로 바꾸지 않는다.

## D. GNN 한 번으로 배울 수 있는 것

**사전 조건**. 정제 후 scaffold 단위 분할에서 학습 100개 이상, 검증 20개 이상의 서로 다른 parent가 있는 출력 열이 10개 이상일 때 시작한다. 이 하한은 계산 투자 기준이다. 학습·검증은 비어 있지 않은 scaffold 단위로, 빈 경우 connectivity 단위로 SHA-256 키 정렬 후 그룹 수 9대 1로 고정한다. 같은 parent가 양쪽에 없는지 검사한다.

1. 공통 학습 과제는 관측값만 쓰는 다중 출력 회귀다. 열별 학습 평균·표준편차로 정규화하고 상수 열은 제외한다. 각 열의 관측 MSE를 먼저 평균한 뒤 열에 동일 가중한다. 검증 손실로만 조기 종료한다.
2. 모델 F는 Morgan 2048 → 128 → 출력인 MLP다. 모델 G는 원자 종류·전하·방향족성·키랄성, 결합 차수·고리·입체 정보를 사용한 방향성 메시지 전달(D-MPNN) 3단계, 은닉 128, 평균 pooling과 동일 출력층을 쓴다. 두 모델 모두 AdamW, 학습률 0.001, 배치 64분자, 최대 30 epoch, patience 5다. 총 GPU 8시간 한도에서 seed 11·29·47을 짝지어 실행한다. 예산 초과는 inconclusive다.
3. 외부 출력층을 버리고 두 encoder를 동결한다. 대조군은 원래 Morgan 및 무사전학습 D-MPNN이다. 모든 표현에 같은 학습 fold 전용 표준화와 절편 포함 ridge를 적용해 PKIS1 $Z$를 예측한다. 목적은 행 평균 제곱오차 합과 가중치 제곱합의 0.01배이며 절편에는 벌점을 주지 않는다. 무사전학습 그래프는 동일 초기값의 동결 무작위 특징 대조와 PKIS1에서 직접 학습하는 대조를 구분한다. 직접 학습은 바깥 훈련 내부 계열 하나를 순서상 마지막 검증 그룹으로 두고 같은 조기 종료를 적용한다.
4. 예측 $b$는 [0,1]로 자르고 세 seed 점수 평균을 사용한다. $h$와 top-k는 02 그대로 둔다. 포켓과의 결합은 단독 효과 확인 전 금지한다. 04의 비교자에는 원본 Morgan ridge, F, 두 무사전학습 대조를 포함한다. 외부 검증 손실만 좋아진 경우 제품 채택을 중지한다. 성공해도 임의의 신규 SMILES에 encoder 실행이 필요한 비용을 별도 기록한다.
