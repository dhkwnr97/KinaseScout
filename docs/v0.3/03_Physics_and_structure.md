# 03 · 표적 표현과 AlphaFold Kinome 해석

[목차](README.md) · [수학](02_Mathematical_design.md) · [입력](07_Data_contract.md)

## 1. 검사 열을 실제 단백질에 연결한다

`assay_id`가 기본 키다. `gene_symbol, taxon, uniprot, isoform, domain_start, domain_end, construct, mutations, partners, family, klifs_id, pdb_id, chain, mapping_status, evidence_url, release, reviewer`를 기록한다. 사전 표기는 `verified, ambiguous, missing, excluded`로 제한한다. 원문 근거가 있는 일치만 verified로 한다. 이름 정규화나 밑줄 없는 열만으로 야생형(WT)을 확정하지 않는다. PYK2 같은 별칭과 이중 도메인, splice variant, 복합체를 점검한다. 같은 accession에 서로 다른 구성체가 있으면 분리한다.

1. 01의 초기 6개를 먼저 확인한 뒤 전체 192열을 점검한다. [UniProt](https://rest.uniprot.org/), [KLIFS](https://klifs.net/), [OpenCADD](https://opencadd.readthedocs.io/en/latest/databases_klifs.html), [RCSB 검색](https://search.rcsb.org/), [RCSB 메타데이터](https://data.rcsb.org/)를 이용한다. OpenCADD는 KLIFS 클라이언트다. 전체 DB 다운로드를 요구하지 않는다.
2. 명시적으로 요청한 공개 ID만 네트워크가 허용된 수집 명령으로 조회한다. 공급자, 질의, 버전, 가져온 시각, 응답 SHA-256, 이용 조건을 기록한다. 시간 제한, 429 재시도 제한, 오프라인 캐시 재생을 시험한다. 사용자 SMILES·측정값·케이스 파일을 전송하지 않는다. 공개 ID도 실행 중 자동 전송하지 않는다.
3. KLIFS 85위치의 정렬된 서열과 원래 잔기 번호, 삽입 코드, 관측 마스크를 보존한다. 같은 구성체의 여러 실험 구조 중 평가 분자와 동일한 리간드가 있는 복합체를 제외하고, 위치 충족도 내림차순, 해상도 오름차순(결측 마지막), PDB·chain ID 순으로 결정한다. 전체 벤치마크 분자를 일괄 배제해 표적 특징을 고정한다. 확인되지 않은 리간드 일치는 격리한다. 구조별 DFG·αC 상태와 결측을 남긴다.
4. 주 분석은 확인된 구성체, 단일 family, 표준 잔기 68/85개 이상인 경우만 사용한다. 68은 설계 기준이다. 나머지는 기존 점수로 남긴다. 초기 검사별, 전체 후보별, 실제 보정 가능한 분자별 비율을 각각 표시한다. [AFDB 예측 구조](https://alphafold.ebi.ac.uk/api-docs)는 별도 민감도 분석에만 사용한다. pLDDT·PAE는 신뢰 정보이며 결합력으로 변환하지 않는다.

## 2. 동일한 커널 인터페이스

각 위치의 표준 잔기 원핫 20차원을 순서대로 연결한다. 미관측은 영벡터다. 각 표적 행을 L2 정규화해 $F$를 얻는다. BLOSUM62는 해당 잔기의 표준 20개 열 점수 행을 위치별 정규화해 대체한다. 원래 치환표를 공분산으로 직접 쓰지 않는다. 쌍마다 다른 공통 위치 수로 나누면 양의 준정부호성이 깨질 수 있다. $G$의 대칭성, 단위 대각과 최소 고유값 $\ge-10^{-8}$을 검사한다. 결측 마스크만으로 만든 Gram도 보고해 구조 가용성 효과를 확인한다.

매핑 표와 특징 파일은 버전으로 고정한다. 입력 행을 섞어도 assay ID로 재정렬하면 같은 결과가 나와야 한다. 동일 단백질의 복제 열을 독립 표적으로 세지 않는다. 순열은 동일 구성체의 모든 복제 열을 함께 옮긴다.

## 3. 단백질 언어 모델(PLM) 파일럿

- 시작 조건은 주 패널의 초기 여섯 검사 중 5개 이상, 전체 192개 중 96개 이상이 공통 마스크에서 사용 가능하고 가중치 이용 조건이 확인된 경우다. 설계상 하한이며 생물학적 임계값은 아니다. 부족하면 매핑 개선을 먼저 한다.
- [ESM-2 35M](https://huggingface.co/facebook/esm2_t12_35M_UR50D)을 동결하고 평가 모드로 전체 kinase 도메인을 인코딩한다. 마지막 층의 대응 위치만 마스크 평균한 뒤 L2 정규화한다. 특수 토큰, 삽입, domain offset과 누락 검사를 추가한다. 서로 떨어진 85개를 이어 붙여 입력하지 않는다. 비교용으로 도메인 전체 평균도 저장한다.
- 같은 표적 마스크로 원핫을 다시 계산한다. 포켓 평균이 원핫·도메인 평균·계열 내 치환보다 낫지 않으면 확장하지 않는다. 통과하면 [ESM C 300M](https://huggingface.co/biohub/esmc-300m-2024-12)을 한 번 대조할 수 있다. [ESM3](https://huggingface.co/biohub/esm3-sm-open-v1)는 구조 토큰 유무를 같은 단백질에서 대조할 별도 연구로 보류한다.
- 모델 ID, revision, 토크나이저, dtype, pooling, 서열 해시, 가중치 해시, 라이선스와 최대 메모리를 저장한다. 학습·추론용 대형 라이브러리는 선택 의존성으로 분리한다. 배포 시 승인된 특징 캐시로 CPU 추론할 수 있어야 한다.

## 4. AlphaFold Kinome(AFK) 해석 계약

[DeepMind 발표](https://deepmind.google/blog/alphafold-kinome-mapping-the-internal-wiring-of-the-cell/)와 [Basu 등 연구 원문](https://storage.googleapis.com/deepmind-media/DeepMind.com/Blog/alphafold-kinome-mapping-the-internal-wiring-of-the-cell/Structure-based%20prediction%20of%20kinase%20signalling%20across%20evolution.pdf)을 근거로 한다. AFK의 예측 단위는 kinase와 기질 단백질의 인산화 부위다. 저분자 억제, 직접 결합, 세포 내 경로 변화에 대한 실험 증거로 쓰지 않는다.

**사용 흐름**. 먼저 추천 결과를 확정하고 해시를 기록한다. 별도 `explain`이 사용자가 지정한 기질 부위와 상위 추천 kinase를 연결한다. 사용자 입력이 없으면 `not_requested`로 끝낸다. 일반 AFDB 구조 API로 AFK 점수를 받을 수 있다고 가정하지 않는다. [공개 항목 예시](https://alphafold.ebi.ac.uk/entry/P04050)처럼 출처가 확인된 내보내기 또는 로컬 표를 허용한다.

| 로컬 표 필드 | 필수 검사 |
|---|---|
| taxon, substrate_accession, isoform, sequence_sha256, residue, position_1based | 종·서열·번호 체계 일치, 해당 위치의 S/T 확인. Y는 unsupported |
| kinase_accession, kinase_isoform, rank, pair_score | 확인된 추천 표적과 연결. 출처에 없는 값은 null로 보존 |
| site_trust, list_scope, source_url, release, license | 부위 단위 신뢰도와 개별 쌍 점수를 분리. 상위 일부 목록이면 top_k로 명시 |

결과 상태는 `matched, not_listed, unsupported, ambiguous, missing_source, not_requested`를 구분한다. top-k 미등재는 음성으로 변환하지 않는다. 예시 문구는 “추천한 검사와 연결된 kinase가 해당 기질의 S123 후보 목록에 포함됩니다. 이 화합물이 세포에서 그 부위의 인산화를 바꾸는지는 확인되지 않았습니다.”로 한다. 서열 불일치나 상충하는 중복은 ambiguous로 남긴다.

일반 AFDB 구조와 AFK의 조건을 각각 관리한다. [제공처](https://alphafold.ebi.ac.uk/)의 자료별 조건을 수집 시 재확인하고 AFK는 CC BY-NC 4.0 비상업 연구용 별도 캐시로 취급한다. 코드 패키지와 기본 모델에 포함하지 않는다. 추천 모듈이 AFK 파일을 읽지 못하게 의존 방향을 고정하고, AFK 입력의 추가·삭제·오염 전후에 추천 ID, 순서, 점수, 원본 해시가 동일한지 검사한다.
