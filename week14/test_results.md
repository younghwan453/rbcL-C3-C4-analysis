# 14주차 검증 결과

- rbcL Conda 환경의 Python 3.13.18 및 Biopython 1.88에서 총 28개 테스트가 통과했다. 기존 25건과 새 3건이다. 기존 그래프 코드에서 Matplotlib 및 seaborn의 향후 변경 경고가 출력됐다.
- 14주차 자동 테스트는 Table 1 근거 우선순위, 변경된 속명, 종내 변이, 속 추론 비활성화, 실제 GenBank의 벼과 판정과 CDS 번역, 잘린 응답, 배치 중복 제거와 캐시 재개·손상 복구를 다룬다.
- [보관 원본 검증 CSV](results/pilot_cds_revalidation.csv)는 기존 GenBank 30건을 읽은 결과다. 14건이 벼과 및 CDS 검증 기준을 통과하고 16건은 벼과 계통 범위 밖이어서 제외됐다.
- WCVP v16 공식 ZIP의 무결성과 학명 파일 파싱을 확인했다. accepted ID는 12,134개였다. 변경 속명, 종내 변이, 상충하는 근거의 처리를 실제 매칭 결과에서 확인했다.
- NCBI 실시간 ESearch와 Batch EFetch로 고유 accession.version 36건을 받았다. 24건의 CDS를 검증했고 12건을 제외했다. 같은 명령의 두 번째 실행에서 기존 스냅샷과 배치 gzip을 사용했다. [예비 감사표](results/ncbi_pilot_cds_audit.csv)
- Wiley의 보충표 다운로드는 HTTP 403이었다. Osborne XLS 파싱과 Taxonome 파일 연결은 원본을 확보한 뒤 검증한다.

## 2026-12-01 후속 검증

- 자동 테스트 33건이 통과했다. 기존 Matplotlib·seaborn 호환성 경고가 출력됐다.
- 실제 Taxonome 12,206행에서 WCVP 학명 대조를 완료했다. 모호명·불확실·잡종과 종하 이름의 처리 및 후속 자료의 분류 충돌 보류를 확인했다.
- 예비 GenBank 36건을 다시 읽어 CDS 검증 24건, 잠정 종별 대표 4개를 확인했다. MUSCLE 정렬과 코돈 역매핑을 실행했다.

- 전체 실행에서 NCBI 19,610건, 대표 1,003종의 CDS 번역 및 GC, 정렬, 핵 계통수, PNG를 대조했다. 시금치 PDB와 RefSeq의 번호를 실제 정렬에 연결했다. [전체 검증 기록](results/provisional/provisional_verification.json)
