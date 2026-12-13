# 05 · v0.3 연구 질문과 문헌 근거

[목차](README.md) · [문헌 목록](references.tsv) · [검색 기록](queries.tsv)

## 1. 범위와 근거 수준

2026-12-13 기준 연구 방향을 정하기 위한 표적 문헌 조사다. PubMed 검색식 15개에서 각 최대 35개, 합계 487개 검색 레코드를 받았다. 고유 PMID는 467개였다. 제목과 서지정보를 검토해 동일 PMID 및 동일 제목을 제거하고 184건을 보존했다. 이 중 183건은 DOI가 있고 모두 PubMed로 연결된다. 화학·생물학적 과제, 저표본 학습, 오염, 구조·물리 비용, 검정 설계에 쓰일 수 있는 자료를 남겼다. 일반적인 질환 예후나 특정 치료 효과가 주제인 자료는 대부분 제외했다.

184건 전체의 원문을 정독하거나 동일한 품질로 평가하지 않았다. 아래에서 구체적으로 사용하는 주요 연구는 초록·본문 또는 공식 자료와 대조했다. 그 밖의 행은 추적 가능한 후속 검토 목록이다. 검색 결과 제한, 출판 순서와 색인 시차의 영향을 받는다. 체계적 문헌고찰이나 통합 효과량 추정을 수행하지 않았다. 외부 연구의 성능 수치를 KinaseScout 기대 개선량으로 환산하지 않았다.

## 2. 직접 경쟁과 주장 가능한 신규성

| 근거 | 원 연구의 질문과 관찰 | 여기서 달라지는 결정 |
|---|---|---|
| [PKIS 원 논문](https://pubmed.ncbi.nlm.nih.gov/26501955/) · [Informer](https://pubmed.ncbi.nlm.nih.gov/31381559/) | 공개 억제제의 성질을 규명하고, 별도 연구에서 새로운 표적에 대한 화합물 선택을 탐구했다. 처리 행렬은 366개 분자, 변이 포함 224개 검사다. | 행렬 방향을 명시한다. 한 분자에서 추가로 검사할 열을 고른다. 192열은 이 프로젝트의 과거 필터다. |
| [Focused Mini Kinase Panel](https://pubmed.ncbi.nlm.nih.gov/29792797/) | 소수 검사로 전체 선택성을 추정하기 위해 패널을 설계한다. | 고정 패널의 선택성 추정과 다음 5개 중 최소 1개 발견을 별도 지표로 둔다. |
| [Bayes Optimal Informer Sets](https://pmc.ncbi.nlm.nih.gov/articles/PMC9376199/) | 이중 단계 선택과 관측의 가치를 함께 최적화한다. | 기존 5개가 주어지는 경우와 첫 패널부터 설계할 수 있는 경우를 분리한다. |
| [HuKSA](https://pubmed.ncbi.nlm.nih.gov/42913879/) | ECFP4와 유사도 가중 5-NN, 794개 화합물과 464개 kinase의 혼합 endpoint 자료. 외부 125개에서 주석된 표적의 top-10 회수 55.2%다. | 가장 직접적인 이웃 계열 선행이다. 알려진 표적 회수와 미측정 검사 발견을 구분한다. 5-NN 자체를 신규 알고리즘으로 주장하지 않는다. |
| [Kinome-wide profiling](https://pubmed.ncbi.nlm.nih.gov/28544552/) · [KinomeMETA](https://pubmed.ncbi.nlm.nih.gov/38752486/) | 다수 kinase에 대한 화합물 프로파일링과 표적 간 전이가 이미 활발한 연구 영역이다. | 단일 표적 모형 외에 다중 표적 대조를 둔다. 표적 전이와 화학 계열 전이를 따로 측정한다. |
| [Crowdsourced mapping](https://doi.org/10.1038/s41467-021-23165-1) | 계산 예측을 미탐색 화합물·표적 관계의 실험 검증과 연결했다. | 전향적 검증에서 두 정책의 합집합을 가린 상태로 평가하고 유리한 예측만 골라 검증하지 않는다. |

**논문으로 남길 질문**은 다음과 같다. 새 화학 계열에서 공개 검사와 미측정 검사 사이의 포켓 유사도가 v0.2가 놓친 양성을 구제하는가. 경험 공분산과 단백질 계열만으로 설명할 수 없는 이득이 있는가. 이 차이를 실제로 두 정책이 추천한 검사만 측정해 검증할 수 있는가. 이 질문들의 조합은 연구 제안이다. 문헌 검색만으로 전 세계 최초를 단정하지 않는다.

## 3. 데이터, 분할과 학습

| 근거 | 검토에서 얻은 판단 | 채택하는 대조 |
|---|---|---|
| [Luukkonen 등](https://pubmed.ncbi.nlm.nih.gov/37294674/) | 훈련과 시험의 화학 구조 차이가 큰 분할에서 성능이 크게 낮아지고 과제별 분할은 같은 분자의 다른 표적 정보를 누출할 수 있다. | 모든 열에서 동일한 전체 분자 그룹을 제외한다. 외부 보조 자료도 같은 기준으로 검색한다. |
| [KIPP](https://pubmed.ncbi.nlm.nih.gov/38291477/) | 141,086종·354 kinase를 비교했다. 다중과제 FP-GNN 평균 AUC 0.807, RF 특징 결합 0.825였다. | GNN과 지문·물성치 트리 모형을 같은 분할에서 비교한다. 이 연구의 AUC로 5개 성공률을 예측하지 않는다. |
| [여러 자료형의 결합과 쌍별 커널](https://pubmed.ncbi.nlm.nih.gov/39217147/) | 화합물·표적의 유사도를 쌍별 커널로 결합하고 실제 실험 선별에도 활용했다. | Kronecker 구조와 다중 출처를 고려한다. 출처·농도·assay type을 독립 head로 분리한다. |
| [결측과 다중과제](https://pubmed.ncbi.nlm.nih.gov/29789977/) · [표적 표현 평가](https://pubmed.ncbi.nlm.nih.gov/40899589/) | 결측 패턴과 검증 설계가 모형을 비교하는 조건이다. | 보간한 값을 평가의 정답으로 쓰지 않는다. 동일 패널, 마스크, 데이터 출처를 요구한다. |
| [Kinase 활성 절벽](https://pubmed.ncbi.nlm.nih.gov/42612264/) · [MoleculeACE](https://doi.org/10.1021/acs.jcim.2c01073) | 근접한 구조 쌍의 큰 활성 차이가 전반적 평균보다 어려운 별도 문제다. | 유사도별 층과 불일치 사례를 점검하되 시험 레이블로 라우팅하지 않는다. |
| [모델 선택 편향](https://www.jmlr.org/papers/v11/cawley10a.html) · [교차검증 분산](https://www.jmlr.org/papers/v5/grandvalet04a.html) | 같은 자료에서 모델과 평가 기준을 반복 선택하거나 폴드를 독립 표본처럼 간주하면 불확실성이 왜곡된다. | 내부 선택과 외부 동결 평가를 분리하고 고정 예측의 구간이 무엇을 포함하지 않는지 밝힌다. |

## 4. 단백질과 분자 물리

| 자료 | 어떤 근거가 있는가 | 기존 근거와 후속 가설 |
|---|---|---|
| [KLIFS](https://pubmed.ncbi.nlm.nih.gov/26496949/) · [공식 정의](https://www.klifs.net/faq.php) | 포켓의 85개 표준 위치를 구조 간에 비교할 수 있다. | 정렬이 확정된 표적에서 포켓 원핫을 가장 저렴한 구조 대조로 둔다. |
| [활성 부위 29잔기](https://pubmed.ncbi.nlm.nih.gov/34905358/) | kinase 친화도 과제에서 불연속 활성 부위의 짧은 표현이 전장 표현보다 유리했다. | ESM-2 크기를 키우기 전 동일 모델로 도메인 평균과 포켓 pooling을 비교한다. |
| [국소 구조 모티프](https://pmc.ncbi.nlm.nih.gov/articles/PMC12258146/) | 국소 결합부위의 구조 유사성이 약물 off-target 관계를 설명할 수 있다. | 알려진 주 표적을 전제하는 방법은 P1에서만 시험한다. |
| [ESM 계열](https://doi.org/10.1126/science.ade2574) · [AlphaFold](https://doi.org/10.1038/s41586-021-03819-2) · [AF3](https://doi.org/10.1038/s41586-024-07487-w) | 서열 표현과 구조 예측을 위한 기반 기술을 제공한다. | 예측 구조와 confidence는 별도 특징이다. 억제율 라벨로 쓰지 않는다. |
| [KinConfBench](https://pubmed.ncbi.nlm.nih.gov/42686818/) | 2,225개 human kinase chain에서 Boltz-2, Chai-1, Protenix, RoseTTAFold-All-Atom을 평가했다. 상태 분류 약 60–80%와 상태 다양성 부족이 함께 관찰됐다. | pose 일치율과 DFG·αC 상태를 별개로 확인한다. 이 연구 결과를 직접 시험하지 않은 AF3의 수치로 인용하지 않는다. |
| [Boltz-2 kinase 평가](https://pubmed.ncbi.nlm.nih.gov/42864408/) | WT 57쌍에서 실험 log IC50과의 상관은 Pearson 0.820, Spearman 0.816이었다. | 신호의 가능성은 있다. 작은 표본, 공개 학습 자료 중복 가능성, endpoint 차이 때문에 v0.3에서는 제외하고 향후 블라인드 재정렬 연구로 남긴다. |
| [USRCAT](https://pubmed.ncbi.nlm.nih.gov/23131020/) · [PKIS2 약리단](https://pmc.ncbi.nlm.nih.gov/articles/PMC13076861/) | 전역 형태와 작용기의 3D 분포를 별도 축으로 비교할 수 있다. | 이 프로젝트에서는 원척도 50% 혼합이 네 시드 모두 후보보다 낮았다. 포켓 접촉의 가치는 아직 미검증이다. |
| [GFN2-xTB](https://pubmed.ncbi.nlm.nih.gov/30741547/) · [원자 부분전하](https://pubmed.ncbi.nlm.nih.gov/42768791/) | 근사 전자구조와 전하 표현의 선택지다. | 후속 연구에서 기하를 고정하고 전하 모델의 차이만 측정한다. |
| [동적 단백질 표현](https://pubmed.ncbi.nlm.nih.gov/37641107/) · [kinome 자유에너지](https://pubmed.ncbi.nlm.nih.gov/40858617/) | 전자는 GPCR의 동적 표현, 후자는 Wee1 중심의 kinase 선택성 사례다. | 표적과 결합 모드의 동질성이 보장되는 하위 질문에서만 후속 연구한다. |

## 5. 독립성과 검정

| 근거 | 설계에 들어간 제한 |
|---|---|
| [KiRHub](https://pubmed.ncbi.nlm.nih.gov/42010121/) | 92개 임상 약물, 409개 WT와 349개 변이·융합 검사를 같은 758개 WT 열로 취급하지 않는다. 조건 이동과 표본 크기를 분리한다. |
| [PKIS2](https://pubmed.ncbi.nlm.nih.gov/28767711/) · [KCGS](https://pubmed.ncbi.nlm.nih.gov/33429995/) · [화학 단백질체 지도](https://doi.org/10.1038/s41589-023-01459-3) | 출처 이름이 달라도 같은 화합물이 존재할 수 있다. 결합과 활성 측정, 약물 중복을 먼저 감사한다. |
| [쌍의 차이 구간](https://pubmed.ncbi.nlm.nih.gov/33263202/) · [McNemar 검정력](https://pubmed.ncbi.nlm.nih.gov/1509223/) | 독립 쌍에서 불일치율과 실제 효과를 함께 명시한다. |
| [군집 대응쌍](https://pubmed.ncbi.nlm.nih.gov/12872299/) · [군집 McNemar 검정력](https://pubmed.ncbi.nlm.nih.gov/15236431/) | 여러 유사체를 독립 관측으로 세는 설계를 배제한다. 크기가 다른 계열을 어떻게 가중할지 모집 전에 정한다. |

## 6. v0.3에서 추가한 구분

[AlphaFold Kinome](https://deepmind.google/blog/alphafold-kinome-mapping-the-internal-wiring-of-the-cell/)의 kinase–기질 부위 예측과 kinase–억제제의 실험 측정은 관측 단위가 다르다. [해석 계약](03_Physics_and_structure.md)에 따라 부위 수준의 근거를 분리한다. [외부 데이터 계약](07_Data_contract.md)은 다운로드한 자료의 실제 열과 원천을 우선한다. 아래 184건은 v0.2에서 이어받은 검색 집합이며 새 자료를 그 수에 더하지 않았다.

## 7. 검색 기록 사용법

`references.tsv`는 section, query_id, title, year, journal, pmid, doi, url 순이다. 여러 검색에서 잡힌 논문은 보존한 첫 분류에만 놓았다. `queries.tsv`의 ID를 연결하면 검색식과 당시 반환 수를 확인할 수 있다. 주제 바깥과 중복을 제외한 뒤 남은 서지 목록과 본문의 근거표는 서로 다른 목적이다. 데이터베이스·공식 저장소·기초 통계 문헌 등 추가 웹 근거는 표에 직접 연결했다. 재검색 시 색인과 결과 순서가 바뀔 수 있으므로 PMID를 기준으로 추적한다.
