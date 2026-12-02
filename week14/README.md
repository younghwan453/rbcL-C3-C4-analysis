# 14주차 · 벼과 rbcL 대규모 비교 연구 준비

**Large-scale Comparative Analysis of the rbcL Gene between C3 and C4 Grasses (Poaceae)**

벼과 식물의 C3 및 C4 광합성 유형에 따른 rbcL 유전자의 대규모 비교 분석

11~13주차의 30종 실험과 산출물은 Pilot Study로 보존한다. 표본을 확대하기 위해 벼과로 범위를 좁히고 출판된 광합성 자료와 NCBI 일괄 수집을 결합한다. 벼과 전체 종에 대해 학명을 하나씩 검색하는 작업은 이 설계에 필요하지 않다.

연구 모집단은 **Osborne et al. (2014)이 사용한 당시 벼과 11,087종**이다. 논문은 이 목록의 99.6%에 광합성 유형을 부여했다고 보고했으며, 여기에는 속 수준 추론과 C3–C4 중간형이 포함된다. WCVP v16은 당시 학명을 현재 accepted name으로 연결하는 기준으로 사용한다. 2014년 목록에 포함됐음이 확인되고, C3 또는 C4 근거와 완전한 rbcL CDS가 있는 종을 종당 한 건씩 분석한다. 포함 여부가 불명확한 종과 분할·통합으로 대응이 불명확한 종은 검토 대상으로 보류한다. [Osborne et al. 2014](https://doi.org/10.1111/nph.12942)

## 최초 실행 결과

| 작업 | 확인 결과 |
| --- | --- |
| Osborne Table 1 | 출판사 본문에서 열 `Taxon`, `Type`, `References`를 확인했다. 개별 종에 적용할 수 있는 근거 34행을 [근거 CSV](osborne_table1_evidence.csv)에 기록했다. 아종별 유형이 다르게 보고된 *Alloteropsis semialata*는 종 수준에서 `variable`로 기록했다. 동일 유형이 나열된 *Chaetobromus involucratus*의 아종들은 학명과 종 범위를 보충자료와 대조한 뒤 반영한다. |
| Osborne S2·S3·S4 및 관련 자료 | S2는 미분류 종과 분포 국가·동의어, S3는 속별 종 수와 근거, S4는 넓은 의미의 *Panicum* 종별 유형과 근거를 수록한다고 출판사가 설명한다. Wiley의 공식 다운로드와 대체 URL에서 HTTP 403이 반환됐다. Methods S1, Notes S1, Table S1도 같은 응답이었다. 실제 워크북의 시트·열·행 수는 미확인이다. |
| Taxonome | 논문이 가리키는 프로젝트와 공개된 옛 데이터 페이지 `grasses_ptype.html`을 확인했다. 옛 페이지는 HTTP 404였고, Wayback Machine과 Arquivo.pt에서 해당 페이지의 보존본을 찾지 못했다. PyPI의 Taxonome 1.5 소스 배포본에도 Kew 학명과 광합성 유형을 결합한 파일이 없었다. |
| WCVP v16 | Kew의 2026-06-04 flat-file ZIP을 받아 무결성을 확인했다. 실제 크기는 88,179,649 B이며, `wcvp_names.csv`는 파이프 구분 열 31개와 비압축 300,826,661 B로 구성된다. 매칭기가 사용한 9개 열을 모두 확인했다. 비잡종 accepted Poaceae 종 ID는 12,134개다. ZIP의 SHA-256은 `d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa`이다. |
| NCBI | 2026-11-30에 기존 `NCBI_EMAIL`로 검색하고 서로 다른 accession.version 36건을 Batch EFetch했다. [검색 스냅샷](results/ncbi_pilot_snapshot.json)과 [CDS 감사표](results/ncbi_pilot_cds_audit.csv)에 남겼다. |
| CDS 검증 | 신규 예비 36건 중 24건이 통과했다. 통과 CDS는 1,431–1,452 nt였다. 부분 위치 11건과 rbcL CDS의 식별 조건을 충족하지 못한 1건을 제외했다. 중복 종과 미동정 표본은 이후 종 단위 선정에서 걸러야 한다. [이전 GenBank 30건 재검증](results/pilot_cds_revalidation.csv)에서도 벼과 CDS 14건이 통과했다. |

WCVP의 12,134종에 Table 1 및 확인한 추가 근거를 적용하니 C3 9종, C4 11종, intermediate 7종, 종내 변이 1종, 근거가 있는 unknown 6종이 나왔다. 나머지 12,100종은 보충표와 속 범위 확인 전까지 미지정으로 남겼다. `Eragrostis walteri`의 C3 근거가 accepted name `Pratochloa walteri`(532405)에 연결됐고, `Alloteropsis semialata`는 종내 변이로 남았다. Table 1의 `Neurachne alopecuroides`는 원 인용 연구와 Kew에서 확인한 `N. alopecuroidea`로 연결했다. `N. annularis`와 `N. lanigera`는 후속 연구의 proto-Kranz 및 C2-like 관찰이 Table 1의 C3와 달라 두 근거를 보존하고 `unknown`으로 보류했다. [Osborne 본문 및 보충자료](https://doi.org/10.1111/nph.12942) · [Taxonome 논문](https://doi.org/10.1002/ece3.529) · [Kew WCVP v16](https://doi.org/10.34885/egs6-cp24) · [Christin et al.](https://doi.org/10.1093/jxb/ers282) · [Neurachne 후속 연구](https://doi.org/10.1093/plphys/kiae424)

추가 대조 후보로 Wei et al.의 12,153종 광합성 편집표 Appendix S3를 확인했다. Wiley 파일은 HTTP 403을 반환했고, 저자 Figshare v3의 자료 목록에는 해당 워크북이 없었다. [Wei et al.](https://doi.org/10.1111/jse.13021) · [저자 Figshare](https://doi.org/10.6084/m9.figshare.23302022.v3)

## 학명과 광합성 유형 매칭

1. Taxonome 통합 파일을 확보하면 버전, 라이선스, 학명 식별자, C3/C4 값과 근거 단위를 먼저 확인한다. 확보한 Osborne 워크북의 시트명, 헤더, 각 행의 의미를 확인한다. S2는 미확인 종의 제외 근거, S3는 단일 유형 속의 근거, S4와 Table 1은 종별 판정과 예외의 근거로 사용한다. Methods S1과 Notes S1에서 근거 유형을 대조한다.
2. `week14_match.py`는 WCVP의 Poaceae 종 레코드를 accepted 식별자와 synonym 연결로 통합한다. 원본에서 확인한 필드는 `plant_name_id`, `accepted_plant_name_id`, `taxon_rank`, `taxon_status`, `family`, `genus`, `species`, `genus_hybrid`, `species_hybrid`다. 학명 후보가 둘 이상이면 자동 선택하지 않는다. [WCVP 데이터 구조](https://doi.org/10.1038/s41597-021-00997-6)
3. 검토한 근거는 원본 표와 행을 추적할 수 있도록 `name,level,type,source` CSV로 정규화한다. `species`에는 종별 근거와 제외 근거를 넣고, 단일 유형의 안전한 범위가 확인된 속만 `genus`로 입력한다. S4에 종 이름이 있어도 유형의 근거가 속 규칙뿐이면 종별 실측 근거로 승격하지 않는다. 그런 행은 별도로 판정 근거를 확인한다. 보충파일의 실제 스키마에 맞춘 정규화 코드는 원본 확인 뒤 추가한다.
4. 종별 C3/C4, intermediate, unknown 또는 variable 판정을 속 규칙보다 먼저 적용한다. 모순은 보류하고 표준화 전 이름, 근거 출처, 매칭 실패를 남긴다. 보충표를 검토하기 전에는 속 추론을 비활성화한다. 활성화 후에도 다른 속의 동의어가 있는 종은 종별 근거 또는 분류 범위 검토가 필요하다. *Eragrostis walteri*의 종별 C3 근거와 Kew의 accepted name *Pratochloa walteri*는 이 경로의 확인 사례다. [Kew 학명 관계](https://powo.science.kew.org/taxon/60476560-2)
5. 2014년 당시 종 목록을 확보하면 포함 근거와 당시 학명을 기록하고 WCVP accepted ID에 연결한다. S3의 속 규칙을 적용하기 전에 각 종이 당시 목록에 있었는지 확인한다. 분석 표에는 `species`와 `genus_inferred`를 기록하고 모집단 안에서 C3와 C4만 포함한다. rbcL 서열이나 GC 특성은 광합성 유형 판정에 사용하지 않는다.

## NCBI 검색과 전체 수집 설계

모든 검색에 `txid4479[Organism:exp]`를 적용했다. 건수 단위는 nucleotide 레코드다. 첫 실행에서 NCBI가 긴 인용구를 제외하는 경고를 반환해 제목 검색을 짧은 어구의 조합으로 바꿨다. 엽록체 표제와 «complete sequence»를 조합한 첫 검색에서는 짧은 엽록체 표지 레코드도 나왔다. 보완 검색에서는 엽록체 유전체 후보에 50 kb 하한을 적용했다. 길이와 표제는 수집 구분에 사용하며, 실제 CDS와 유전체 완전성은 레코드별로 확인한다. 보완 검색의 query translation에는 경고가 없었다. [NCBI Poaceae Taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=4479&mode=Info) · [E-utilities 매개변수](https://www.ncbi.nlm.nih.gov/sites/books/NBK25499/)

| 검색 | 범위 | 건수 |
| --- | --- | --- |
| `rbcl_gene` | `rbcL[Gene]` | 19,412 |
| `rbcl_title` | 제목의 rbcL 또는 ribulose·carboxylase·large subunit 조합 | 13,299 |
| `rbcl_other` | 두 rbcL 검색의 합집합에서 plastome 후보를 제외 | 13,880 |
| `plastome` | 엽록체 조건, complete genome 또는 complete sequence 표제, 서열 50 kb 이상 | 5,730 |
| `union` | `rbcl_other`와 `plastome`의 합집합 | 19,610 |
| `rbcl_complete_cds_sample` | `rbcl_other`에서 제목에 complete CDS가 있고 길이가 1,400–2,500 nt인 예비 표본 후보 | 485 |

- 예비 EFetch에서 각 검색의 앞 12건을 확인했다. plastome 후보 12건과 complete CDS 제목으로 별도 표집한 짧은 레코드 12건이 모두 통과했고, 일반 `rbcl_other` 12건은 모두 제외됐다. 짧은 complete CDS 표본 12건은 모두 *Campeiostachys nutans*로 기록돼 있어 통과율을 전체 검색으로 일반화할 수 없다.
- 전체 수집 시 Entrez History에서 accession.version 목록을 고정하고 중복 accession을 제거한다. GenBank는 최대 50건씩 Batch EFetch하며, 실제 응답의 accession 세트와 완료된 레코드 구분자를 확인한다. gzip 원본과 검색 스냅샷을 저장하고 재실행 시 정상 배치를 재사용한다. 요청 시작 간격은 최소 0.37초이며 일시 오류와 HTTP 429에 재시도한다. 전체 수집의 종 수 상한은 두지 않는다.
- GenBank lineage, source 이름, Taxonomy ID, rbcL feature, strand, 정확한 좌표와 CDS 번역을 검증한다. 기존 12주차 검증기는 번역 주석 또는 버전이 있는 protein accession이 빠진 레코드를 보류한다. 이번 보완 배치에서 이 사유로 제외된 레코드는 없었다. 감사표의 `record_kind`는 용량 기록용 50 kb 기준이며, 최종 plastome 판정에는 organelle·완전성 주석을 추가 대조한다.
- 전체 실행 때 source taxid의 종 조상과 학명을 일괄 조회해 WCVP accepted ID에 연결한다. 명시된 아종·재배군은 종 계보를 확인하고 하이브리드, 모호한 source 및 불일치는 검토 목록에 기록한다. 종별로 검증을 통과한 후보에서 RefSeq plastome, GenBank plastome, RefSeq 직접 CDS, GenBank 직접 CDS 순으로 대표를 고른다. 같은 순위는 주석 근거와 accession.version으로 결정한다. 같은 종의 유효 후보 사이에서 CDS가 다른 경우 후보를 모두 기록한다. 종별 합치기와 대표 선정은 실시간 예비 배치 이후 연결할 단계다.
- 배치 검증을 마친 뒤 2014년 목록에 포함되고 C3 또는 C4로 확인된 종과 교집합을 계산한다. 누락 원인이 제목, taxonomy 또는 주석 검색에 있는지 확인한 다음 그 종에 한해 표적 검색으로 보완한다.

## 예상 저장 용량

NCBI 검색 19,610건을 예비 표본 크기로 환산하면 GenBank 원본은 비압축 약 **1.6 GB**, 개별 gzip 합산 약 **0.50 GB**다. WCVP ZIP을 더하면 압축 상태의 원본은 약 **0.59 GB**다. GB는 10억 바이트 기준이다. 이 추정에 최종 정렬·통계 산출물과 작업용 임시 공간은 포함하지 않았다.

plastome 후보 12건의 평균은 비압축 246,130 B, 개별 gzip 75,691 B였다. `rbcl_other`를 서열 길이별로 다시 검색하니 1–1,399 nt 12,443건, 1,400–2,500 nt 838건, 2,501–49,999 nt 28건, 50 kb 이상 571건이었다. 앞의 두 구간은 짧은 예비 원본 두 집합의 레코드당 평균을 적용했다. 중간 구간은 추가 표본 3건의 평균 비압축 약 25 KB와 임시 gzip 9 KB를 적용했고, 50 kb 이상 구간은 추가 표본 3건의 평균 비압축 245,526 B와 plastome gzip 평균을 적용했다. 같은 종의 레코드가 많은 예비 표본과 배치 압축 효과에 따라 실제 값은 달라질 수 있다. WCVP ZIP과 GenBank gzip은 필요한 파일 또는 배치 단위로 읽는다.

## 전체 분석 계획

| 분석 | 비교 범위 |
| --- | --- |
| Analysis 1 | Osborne 2014 모집단에서 선정된 전체 Poaceae C3 vs. C4 |
| Analysis 2 | PACMAD clade 내부 C3 vs. C4 |
| Analysis 3 | Panicoideae 내부 C3 vs. C4 |

Soreng 분류와 GrassBase 종·속·족·아과 표를 WCVP 학명으로 교차 대조한다. GPWG III의 핵 유전자 계통 및 분류 메타데이터로 PACMAD 배치와 계통 보정에 들어갈 표본 범위를 확인한다. PACMAD에는 Panicoideae, Aristidoideae, Chloridoideae, Micrairoideae, Arundinoideae, Danthonioideae가 포함된다. [Soreng et al. 2022](https://doi.org/10.1111/jse.12847) · [GrassBase v2](https://zenodo.org/records/22302582) · [GPWG III](https://doi.org/10.1111/nph.20263) · [GPWG III 자료](https://zenodo.org/records/13778480)

기존 `week12_gc.nucleotide_metrics`와 `week13_composition.sequence_composition`을 재사용해 GC, GC1/2/3, codon usage, RSCU, 아미노산 조성, molecular weight, pI, GRAVY를 종별로 계산한다. 단백질 MSA에서 정렬 열별 coverage, gap, 보존·가변 상태와 기준 단백질 좌표를 기록한다. 각 범위에서 C3/C4별 종 수, 아과·족·속 분포와 주요 효과 크기를 제시하고, 속 수준 추론 종을 뺀 데이터로 다시 계산한다. 종 간 공유 조상과 유형별 계통 편중이 효과를 설명할 수 있으므로, 계통수를 확보한 범위에서는 핵 계통 기반의 비교 또는 독립적인 유형 전환 단위를 고려한다. 세 범위는 포함 관계가 있다. 표본 확보 및 정렬·형질 비교는 이번 실행에서 시작하지 않았다.

## 재현 명령

아래는 이전 실행에 사용한 명령이다. 보충자료 6개가 확보된 상태에서는 2026-12-02 보고서의 로컬 입력 실행 순서를 사용한다.

```powershell
python scripts/week14_sources.py download
python scripts/week14_sources.py inspect week14/cache/sources/nph12942-sup-0004-TableS2.xls week14/cache/sources/nph12942-sup-0005-TableS3.xls week14/cache/sources/nph12942-sup-0006-TableS4.xls week14/cache/sources/wcvp_v16.zip
python scripts/week14_match.py week14/cache/sources/wcvp_v16.zip
python scripts/week14_ncbi.py counts
python scripts/week14_ncbi.py pilot --sample-complete-cds --output week14/cache/pilot_refined
python scripts/week14_ncbi.py offline --genbank (Get-ChildItem data/raw -Filter *.gb | Sort-Object Name | ForEach-Object { $_.FullName }) --output week14/results/pilot_cds_revalidation.csv
python -m unittest discover -s tests

## 2026-12-01 후속 작업

[후속 실행 보고서](continuation_2026-12-01.md)에 복구한 Taxonome 원본, WCVP 대조, 후속 논문 교차검증 및 정렬 결과를 기록했다.

## 2026-12-02 확장 분석

[확장 보고서](continuation_2026-12-02.md)에 Table S1–S4, 역사적 모집단 및 현대 WCVP 연결, NCBI 검색 범위, 기존 1,003종과 비교 결과를 기록했다. [결과 폴더](results/expanded_osborne/)에 Dataset A–E, 선정·제외 감사표, 정렬과 300 dpi 그림을 저장했다.
