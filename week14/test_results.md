# 14주차 검증 결과

- rbcL Conda 환경의 Python 3.13.18 및 Biopython 1.88에서 총 28개 테스트가 통과했다. 기존 25건과 새 3건이다. 기존 그래프 코드에서 Matplotlib 및 seaborn의 향후 변경 경고가 출력됐다.
- 새 테스트는 Table 1 근거 우선순위, 변경된 속명, 종내 변이, 속 추론 비활성화, 실제 GenBank의 벼과 판정과 CDS 번역, 잘린 응답, 배치 중복 제거와 캐시 재개·손상 복구를 다룬다. WCVP 입력 구조와 Entrez 응답 처리는 테스트용 입력으로 확인했다.
- [보관 원본 검증 CSV](results/pilot_cds_revalidation.csv)는 기존 GenBank 30건을 읽은 결과다. 14건이 벼과 및 CDS 검증 기준을 통과하고 16건은 벼과 계통 범위 밖이어서 제외됐다.
- Wiley·Kew 원본 다운로드, WCVP v16 및 보충표 파싱, NCBI 실시간 검색과 예비 EFetch는 외부 연결 차단으로 검증하지 못했다.
