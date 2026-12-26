# 11 출시 후보와 포트폴리오 증빙

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 데스크톱·독립 설치 환경

**선행 조건** 00–04·09 판정표·10, 클러스터 실습은 별도 판정

**목표**는 설치 가능한 v0.5.0 후보와 실제 수행한 범위만 보여 주는 증거 묶음이다. 이 계획 수립은 태그 생성, Zenodo 게시 또는 유료 실행을 의미하지 않는다.

## 구현 체크리스트

- [x] 기준선, 연구 결과, 미승인 기능, 이전 버전의 동작과 차이를 CHANGELOG와 사용자 예시에 반영한다. 검증 자료가 부족하면 수치가 null인 사례를 정상 예시로 포함한다.
- [ ] 기본 wheel, 화학·MCP 선택 의존성, 연구 환경과 개발용 클러스터 이미지를 분리한다. 공개 코드·주석·docstring·공개 기술 문서는 영어로 유지한다. 개발 의존성이 사용자판에 들어오지 않는지 설치 목록을 비교한다.
- [ ] [Zenodo의 파일 관리](https://help.zenodo.org/docs/deposit/manage-files/)에 맞춰 연구 보관판과 작은 사용자판을 나눈다. 이용 근거, 파일별 SHA-256, 버전 DOI를 연결할 후보 manifest를 만들고 공개 전에는 발급되지 않은 DOI를 꾸며 쓰지 않는다.
- [ ] 승인된 모델·참조·자료만 포함한다. 공개 불가 원본, 파생물, 비밀값, 클러스터 토큰, 비용 명세의 개인정보와 개인 작업 경로를 검사한다. 네트워크가 없어도 마지막 검증판으로 복귀할 수 있게 한다.
- [x] 기존 tests/test_delivery.py, test_interfaces.py, test_profile_delivery.py, test_replay.py 회귀와 신규 구조·배포 시험을 CI에 연결한다. 기본 CI는 무과금이다. 실장비 시험은 분리된 기록으로 첨부한다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 11-T1 빌드 | 깨끗한 사본에서 잠금 의존성, pytest, Ruff, wheel 생성 성공. 새 가상환경에서 wheel만 설치해 원본 소스 경로 없이 공개 demo 성공 |
| 11-T2 배포 | 다운로드 또는 로컬 배포 후보의 모든 해시 일치, 고의 손상본 거부, 이전 판 복귀 후 동일 추천. 금지 자료 0건 |
| 11-T3 과학 | approval_matrix의 승인 범위와 공개 결과를 전수 대조해 불일치 0건. 미확정 구간과 지원하지 않는 모집단에 숫자 노출 0건 |
| 11-T4 증빙 | 모든 공개 성능·비용·장비 주장에 run_id와 재현 방법 연결. 미실행 항목은 계획으로 표기. 비밀값 검사 결과 0건 |
| 11-T5 독립 판정 | 제품, 과학, 선택적 다중 노드 실습, 클라우드 4개 판정을 따로 작성. 06 생략은 출시를 차단하지 않는다. 하나의 합격으로 나머지를 대체하지 않음 |

## 이력서와 면접에 남길 증거

| 경험 | 실제 수행 후 채울 문장 | 증빙 |
|---|---|---|
| 데이터 엔지니어링 | 공개 구조 {N}건의 증분 파이프라인을 운영하고 변경 {m}건에 대한 재실행 시간을 {a}에서 {b}로 측정했다 | 01·03 실행 그래프와 해시 |
| 분산 컴퓨팅 실습 | 물리 호스트 {n}대에 K3s 시험 Job을 한 번씩 배치하고 합성 입력의 분할 합계를 검증했다 | 06을 실제 수행한 경우의 노드·로그 기록 |
| GPU 운영 | 실제 GPU {h}시간 동안 공개 복합체 {n}건을 처리하고 품질 통과 건당 {c}의 비용을 확인했다 | 07·08 실측과 과금 내역 |
| 연구 소프트웨어 | {입력층}의 계열 제외 평가에서 {대조군} 대비 Brier 차이와 95% 구간을 보고했다 | 04·09 결과표 |

노트북 실습을 생략하면 06 이력 문장을 제외한다. 장애 복구는 05의 kind 실적으로 구분한다. 실제 임대가 없으면 GPU 비용 문장을 제외한다. kind만 사용했다면 물리 다중 노드라고 쓰지 않는다. 연구가 음성 결과면 개선 주장을 제거하고 검증 설계와 배포 판단을 설명한다.

**산출물**은 release_candidate.md, checksums, install_matrix.csv, rollback.md, evidence_index.md다. 미해결 차단 사유는 [판정 기록](12_evidence.md)에 남긴다.

**단계 종료** [이전 문서](10_delivery.md) · [다음 문서](12_evidence.md) · [판정 기록](12_evidence.md)

## 0.5.0 Research Preview decision

- [x] 11-T1 clean checkout e48f900 passed locked sync, Ruff, build and 109 tests with six skips (optional Torch, symlink permission and local data). The isolated wheel reported 0.5.0 and ran the toy CLI. [Windows and Linux CI](https://github.com/dhkwnr97/KinaseScout/actions/runs/51888347239) passed.
- [x] 11-T2 wheel and sdist files were scanned for unexpected raw inputs, credentials and private paths. Byte modification changed both digests. Reinstalling the verified 0.4.0 wheel preserved the toy selections. The fixture reader rejected payload corruption. No production Atlas ships.
- [x] 11-T3 no numerical approval keys. Public examples and automated tests exercise HOLD.
- [x] 11-T4 [Evidence and rollback](../RELEASE.md) identify the public case, software and withheld claims.
- [x] 11-T5 product limited to Research Preview. Scientific approvals withheld. Physical cluster and cloud execution omitted.
- [ ] No Zenodo archive or production structural delivery is claimed. Build and publication records live in GitHub Actions and the GitHub prerelease.
