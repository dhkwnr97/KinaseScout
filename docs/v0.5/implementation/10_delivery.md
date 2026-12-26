# 10 경량 Atlas와 한 문장 MCP 분석

[개발 목차](README.md) · [연구 계획](../RESEARCH_PLAN.md) · [판정 양식](12_evidence.md)

**실행 위치** 사용자 환경 모사·CPU·오프라인

**선행 조건** 02·04, 숫자 표시는 09

목표 요청은 “compound-A 하나로 실험할 kinase를 최대 5개 추천하고 이유와 성공 가능성을 알려줘”다. 별도 설치 도구가 Atlas를 준비한다. 분석 중에는 클러스터, 네트워크, GPU, 컨테이너 또는 외부 API 키가 필요 없어야 한다.

## 구현 체크리스트

- [x] [현재 연결 규약](../../connector.md)을 기준으로 src/kinasescout/case.py, connector.py, service.py, report.py와 plugin.py의 입출력 호환성을 점검한다. 자연어 인식은 호스트 skill, 수치와 보류 판단은 검증 가능한 로컬 코드에 둔다.
- [ ] 새 사례 준비 기능은 허용 폴더의 단일 SDF, SMILES 또는 기존 ID를 확인한다. 모호한 분자, 불명확한 관측 단위만 묻는다. 입력이 없으면 D0로 오인하지 말고 화합물 식별자를 요청한다. 구조가 있고 관측만 없으면 D0다.
- [ ] 코어에는 192개 순서표, 마스크, 거리 배열, 출처와 승인된 전처리를 저장한다. contact에는 허용 참조 지문과 위치별 관측·접촉 비트를 저장한다. 사용자 A의 유사도와 가중치는 로컬에서 다시 계산한다.
- [ ] 설치 도구는 신뢰하는 배포판의 manifest 해시로 버전별 묶음을 검증한다. 임시 위치에서 스키마·호환성 확인 후 활성 버전을 바꾼다. 중단되면 직전 검증판을 유지한다. 선택 자료가 없으면 검증된 축소 모형 또는 기본 추천으로 돌아간다.
- [ ] 큰 연구용 Parquet만 원격 부분 읽기를 시험한다. HTTP 206과 Content-Range를 확인한다. 200 전체 응답이면 설정한 전송 상한 전에 중단한다. 사내 모드는 표적별 요청을 보내지 않는다.
- [ ] inspect_input, run_analysis, get_evidence, export_report에서 동일한 입력·정책·Atlas ID를 사용한다. 세션과 버전이 바뀌면 재검사한다. 근거에 실험 구조, 정밀화본, 이식 구조, 도킹 참조, 사전 예측 참조와 실제 사용 목적을 표시한다.

## 시험과 통과 기준

| 시험 | 합격 조건 |
|---|---|
| 10-T1 직렬화 | 배포 전후 이웃 ID·순서·결측·보류 결정 동일, 수치 최대 절대 오차 1e-6 이하. 순서표 교환, 파일 손상, 버전 혼용 전부 감지 |
| 10-T2 오프라인 | GPU·Docker·자격 증명 없는 격리 환경에서 공개 D0·D1·D5 정상 실행. 빈 캐시에서도 원격 추론 0건. 기본 참조 자체가 없으면 설치 안내만 제공 |
| 10-T3 속도 | 구조 기본판 추가 다운로드 10 MiB 이하 목표. 동일 PC에서 준비 호출 5회 후 측정 100회, 로컬 분석 p95 5초 이내, 캐시 적중 전송 0 B. 설치·호스트 생성 시간 별도 보고 |
| 10-T4 호스트 | Codex와 Claude Code에서 동일 공개 사례로 추천·수치 상태·출처·보고서 일치. 실제 호스트 시험과 MCP 모의 시험 구분 |
| 10-T5 보류 | D1+ 미검증, 후보 부족, 잘못된 단위, 미승인 모델, 알려지지 않은 Atlas에서 성공 확률 임의 생성 0건. 91.13% 억제율을 성공 확률로 표현한 건수 0 |
| 10-T6 개인정보 | KinaseScout 프로세스의 외부 분석 요청 0건, 불필요한 원본 구조·개인 경로·비밀값 응답 0건. 호스트 자체 전송 정책은 별도 고지 |

**산출물**은 core, contacts, manifest.json, 공개 demo 보고서, 둘 이상의 호스트별 측정표다. [DuckDB 부분 읽기](https://duckdb.org/docs/extensions/httpfs/https), [Codex](https://developers.openai.com/codex/mcp/), [Claude Code](https://code.claude.com/docs/en/env-vars)를 참조한다. 보편적인 3분 제한을 가정하지 않는다.

**단계 종료** [이전 문서](09_validation.md) · [다음 문서](11_release.md) · [판정 기록](12_evidence.md)

## Local fallback check

A clean isolated Python installation and existing default policy passed D0, illustrative D1 and D5 probes without numerical probability display. CLI and stdio evidence are separate from the installation timing. No structural bundle, two-host or host privacy claim. See `runs/v0.5/10/fallback-0600/evidence.md` and [offline.py](../offline.py).

10-T1 partial. The isolated wheel read the Phase 01 fixture with a pinned manifest and reference. All nine target IDs, eight distances and one missing value matched. Tests rejected damaged bytes, an unexpected order, source scope, reference, format, manifest digest and Atlas ID. The final basic path p95 was 43.1 ms or less in three 100-call series. Full structural installation and rollback remain open.

## 0.5.0 Research Preview decision

- [x] 10-T1 synthetic reader only. Descriptive evidence is bundled in the wheel and has no active scoring Atlas.
- [x] 10-T2/T3 offline fallback passed on D0/D1/D5. See [wheel timings](../RELEASE.md).
- [x] 10-T5/T6 local withholding, no socket events and MCP response checks passed in tested cases.
- [ ] 10-T4 real cross-host parity and full structural delivery are outside this preview.
