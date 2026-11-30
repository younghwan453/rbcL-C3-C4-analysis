# 14주차 · 벼과 rbcL 대규모 비교 연구 준비

**Large-scale Comparative Analysis of the rbcL Gene between C3 and C4 Grasses (Poaceae)**

벼과 식물의 C3 및 C4 광합성 유형에 따른 rbcL 유전자의 대규모 비교 분석

11~13주차의 30종 실험과 산출물은 Pilot Study로 보존한다. 표본을 확대하기 위해 벼과로 범위를 좁히고 출판된 광합성 자료와 NCBI 일괄 수집을 결합한다. 벼과 전체 종에 대해 학명을 하나씩 검색하는 작업은 이 설계에 필요하지 않다.

## 최초 실행 결과

| 작업 | 확인 결과 |
| --- | --- |
| Osborne Table 1 | 출판사 본문에서 열 `Taxon`, `Type`, `References`를 확인했다. 개별 종에 적용할 수 있는 근거 34행을 [근거 CSV](osborne_table1_evidence.csv)에 기록했다. 아종별 유형이 다르게 보고된 *Alloteropsis semialata*는 종 수준에서 `variable`로 기록했다. 동일 유형이 나열된 *Chaetobromus involucratus*의 아종들은 학명과 종 범위를 보충자료와 대조한 뒤 반영한다. |
| Osborne S2·S3·S4 및 관련 자료 | Wiley의 파일명과 설명을 확인했다. S2는 미분류 종과 분포 국가·동의어, S3는 속별 종 수와 근거, S4는 넓은 의미의 *Panicum* 종별 유형과 근거를 수록한다. Methods S1, Notes S1, Table S1의 파일명도 확인했다. 보충표 링크가 HTTP 403을 반환했고 로컬 다운로드는 WinError 10013으로 중단됐다. 워크북의 시트·실제 헤더·행 수는 미확인이다. |
| Taxonome | 논문이 지목한 Bitbucket 사이트, 영구 링크와 GrassPortal을 우선 확인했다. Kew 학명과 광합성 유형을 결합한 원본 파일은 확보하지 못했다. |
| WCVP v16 | Kew에서 2026-06-04 릴리스와 flat-file ZIP의 표시 크기 84.09 MB, CC BY 3.0을 확인했다. 공식 파일 링크의 CDN 리디렉션에서 웹 도구가 실패했고 로컬 다운로드는 WinError 10013으로 중단됐다. v16 원본 열과 종 수는 미확인이다. |
| NCBI | 기존 `NCBI_EMAIL`이 설정된 상태에서 `counts`, `pilot`을 각각 실행했다. 첫 ESearch 연결이 WinError 10013으로 중단됐다. 아래 검색식의 건수는 모두 미확인이고 신규 Batch EFetch는 실행되지 않았다. |
| CDS 검증 | [기존 GenBank 30건 재검증](results/pilot_cds_revalidation.csv)에서 벼과 14건이 통과했고 벼과 밖 16건이 제외됐다. 통과한 14건은 모두 plastome이며 CDS는 1,428–1,452 nt였다. 이번 실행에서 다운로드한 서열은 0건이다. |

자료에 등재된 잠정 intermediate 4건은 `unknown`으로 보류했다. S2·S3·S4와 WCVP v16을 실제로 읽은 결과가 확보되기 전에는 최종 라벨과 종 수를 산출할 수 없다. [Osborne 본문 및 보충자료](https://doi.org/10.1111/nph.12942) · [Taxonome 논문](https://doi.org/10.1002/ece3.529) · [Kew WCVP v16](https://doi.org/10.34885/egs6-cp24)

## 학명과 광합성 유형 매칭

1. Taxonome 통합 파일을 확보하면 버전, 라이선스, 학명 식별자, C3/C4 값과 근거 단위를 먼저 확인한다. 확보한 Osborne 워크북의 시트명, 헤더, 각 행의 의미를 확인한다. S2는 미확인 종의 제외 근거, S3는 단일 유형 속의 근거, S4와 Table 1은 종별 판정과 예외의 근거로 사용한다. Methods S1과 Notes S1에서 근거 유형을 대조한다.
2. `week14_match.py`는 WCVP의 Poaceae 종 레코드를 accepted 식별자와 synonym 연결로 통합한다. 문서에 공개된 필드명 `plant_name_id`, `accepted_plant_name_id`, `taxon_rank`, `taxon_status`, `family`, `genus`, `species`, `genus_hybrid`, `species_hybrid`를 요구한다. WCVP 배포본의 스키마는 수신 후 재확인한다. 학명 후보가 둘 이상이면 자동 선택하지 않는다. [WCVP 데이터 구조](https://doi.org/10.1038/s41597-021-00997-6)
3. 검토한 근거는 원본 표와 행을 추적할 수 있도록 `name,level,type,source` CSV로 정규화한다. `species`에는 종별 근거와 제외 근거를 넣고, 단일 유형의 안전한 범위가 확인된 속만 `genus`로 입력한다. S4에 종 이름이 있어도 유형의 근거가 속 규칙뿐이면 종별 실측 근거로 승격하지 않는다. 그런 행은 별도로 판정 근거를 확인한다. 보충파일의 실제 스키마에 맞춘 정규화 코드는 원본 확인 뒤 추가한다.
4. 종별 C3/C4, intermediate, unknown 또는 variable 판정을 속 규칙보다 먼저 적용한다. 모순은 보류하고 표준화 전 이름, 근거 출처, 매칭 실패를 남긴다. 보충표를 검토하기 전에는 속 추론을 비활성화한다. 활성화 후에도 다른 속의 동의어가 있는 종은 종별 근거 또는 분류 범위 검토가 필요하다. *Eragrostis walteri*의 종별 C3 근거와 Kew의 accepted name *Pratochloa walteri*는 이 경로의 확인 사례다. [Kew 학명 관계](https://powo.science.kew.org/taxon/60476560-2)
5. 분석 표에는 `species`와 `genus_inferred`를 기록하고 C3와 C4만 포함한다. rbcL 서열이나 GC 특성은 광합성 유형 판정에 사용하지 않는다.

## NCBI 검색과 전체 수집 설계

모든 검색에 `txid4479[Organism:exp]`를 적용한다. 건수 단위는 nucleotide 레코드다. `rbcl_gene`과 `rbcl_title`은 겹칠 수 있으며 전체 건수는 `union`에서 따로 확인한다. 실제 검색식과 Entrez의 query translation은 성공 시 스냅샷에 기록된다. [NCBI Poaceae Taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=4479&mode=Info) · [E-utilities 매개변수](https://www.ncbi.nlm.nih.gov/sites/books/NBK25499/)

| 검색 | 범위 | 건수 |
| --- | --- | --- |
| `rbcl_gene` | `rbcL[Gene]` | 미확인 |
| `rbcl_title` | rbcL 또는 Rubisco large subunit 전체 표현을 제목에서 검색 | 미확인 |
| `rbcl_other` | 두 검색의 합집합에서 plastome 검색 집합을 제외 | 미확인 |
| `plastome` | 엽록체 필터 또는 엽록체·plastid·plastome 표제와 complete genome·complete sequence 표제의 결합 | 미확인 |
| `union` | `rbcl_other`와 `plastome`의 합집합 | 미확인 |

- 예비 실행은 두 배치 집합에서 각각 최대 12건을 EFetch한다. 실시간 검증 뒤 전체 수집에서는 Entrez History에서 accession.version 목록을 고정하고 두 검색의 중복 accession을 제거한다. GenBank는 최대 50건씩 Batch EFetch하며, 실제 응답의 accession 세트와 완료된 레코드 구분자를 확인한다. gzip 원본과 검색 스냅샷을 저장하고 재실행 시 정상 배치를 재사용한다. 요청 시작 간격은 최소 0.37초이며 일시 오류와 HTTP 429에 재시도한다. 전체 수집의 종 수 상한은 두지 않는다.
- GenBank lineage, source 이름, Taxonomy ID, rbcL feature, strand, 정확한 좌표와 CDS 번역을 검증한다. 기존 12주차 검증기를 사용하므로 번역 주석 또는 버전이 있는 protein accession이 빠진 레코드도 보류된다. 실시간 예비 배치에서 해당 제외 수와 실제 완전성을 확인한 뒤 최종 기준을 확정한다. 현재 감사표의 `record_kind`는 용량 기록용 50 kb 기준이며, 최종 plastome 판정은 organelle·완전성 주석을 추가 대조한다.
- 전체 실행 때 source taxid의 종 조상과 학명을 일괄 조회해 WCVP accepted ID에 연결한다. 명시된 아종·재배군은 종 계보를 확인하고 하이브리드, 모호한 source 및 불일치는 검토 목록에 기록한다. 종별로 검증을 통과한 후보에서 RefSeq plastome, GenBank plastome, RefSeq 직접 CDS, GenBank 직접 CDS 순으로 대표를 고른다. 같은 순위는 주석 근거와 accession.version으로 결정한다. 같은 종의 유효 후보 사이에서 CDS가 다른 경우 후보를 모두 기록한다. 종별 합치기와 대표 선정은 실시간 예비 배치 이후 연결할 단계다.
- 배치 검증을 마친 뒤 유형이 확인된 WCVP 종과 교집합을 계산한다. 누락 원인이 제목, taxonomy 또는 주석 검색에 있는지 확인한 다음 그 종에 한해 표적 검색으로 보완한다.

## 예상 저장 용량

기존 원본 14개 Poaceae plastome의 파일당 평균은 비압축 286,283 B, 개별 gzip 79,533 B였다. 직접 CDS 저장 크기의 임시 참고치는 기존 Pilot의 **벼과 밖** rbcL 직접 레코드 4건에서 측정한 평균 4,940 B, gzip 2,227 B이다. Poaceae 직접 레코드에는 미검증인 참고치이며 길게 이어진 레코드가 포함되면 증가할 수 있다.

| 추가 원본 1,000건 기준 | 비압축 | gzip |
| --- | ---: | ---: |
| Poaceae plastome 관측 평균을 적용 | 286 MB | 80 MB |
| 짧은 직접 rbcL 레코드 참고치를 적용 | 4.9 MB | 2.2 MB |

Kew 배포본 표시 크기 84.09 MB에, 두 검색의 실제 레코드 수와 유형별 샘플 평균 바이트를 곱한 값을 더해 캐시 공간을 산정한다. gzip으로 받은 원본을 일괄 풀지 않고 배치별로 읽는다. WCVP ZIP도 필요한 학명 표를 직접 읽도록 설계했다. 현재 Entrez 검색 건수와 실시간 배치 압축률은 미확인이므로 총 용량은 산정 보류 상태다.

## 전체 분석 계획

| 분석 | 비교 범위 |
| --- | --- |
| Analysis 1 | 전체 Poaceae C3 vs. C4 |
| Analysis 2 | PACMAD clade 내부 C3 vs. C4 |
| Analysis 3 | Panicoideae 내부 C3 vs. C4 |

Soreng 분류와 GrassBase 종·속·족·아과 표를 WCVP 학명으로 교차 대조한다. GPWG III의 핵 유전자 계통 및 분류 메타데이터로 PACMAD 배치와 계통 보정에 들어갈 표본 범위를 확인한다. PACMAD에는 Panicoideae, Aristidoideae, Chloridoideae, Micrairoideae, Arundinoideae, Danthonioideae가 포함된다. [Soreng et al. 2022](https://doi.org/10.1111/jse.12847) · [GrassBase v2](https://zenodo.org/records/22302582) · [GPWG III](https://doi.org/10.1111/nph.20263) · [GPWG III 자료](https://zenodo.org/records/13778480)

기존 `week12_gc.nucleotide_metrics`와 `week13_composition.sequence_composition`을 재사용해 GC, GC1/2/3, codon usage, RSCU, 아미노산 조성, molecular weight, pI, GRAVY를 종별로 계산한다. 단백질 MSA에서 정렬 열별 coverage, gap, 보존·가변 상태와 기준 단백질 좌표를 기록한다. 각 범위에서 C3/C4별 종 수, 아과·족·속 분포와 주요 효과 크기를 제시하고, 속 수준 추론 종을 뺀 데이터로 다시 계산한다. 종 간 공유 조상과 유형별 계통 편중이 효과를 설명할 수 있으므로, 계통수를 확보한 범위에서는 핵 계통 기반의 비교 또는 독립적인 유형 전환 단위를 고려한다. 세 범위는 포함 관계가 있다. 표본 확보 및 정렬·형질 비교는 이번 실행에서 시작하지 않았다.

## 재현 명령

Python 3.13.18과 Biopython 1.88인 rbcL 환경에서 아래 명령을 실행한다. XLS 검사에는 이 환경에 현재 없는 `xlrd`가 필요하다. `inspect`에는 다운로드 또는 전달받은 파일을 지정한다.

```powershell
python scripts/week14_sources.py download
python scripts/week14_sources.py inspect week14/cache/sources/nph12942-sup-0004-TableS2.xls week14/cache/sources/nph12942-sup-0005-TableS3.xls week14/cache/sources/nph12942-sup-0006-TableS4.xls week14/cache/sources/wcvp_v16.zip
python scripts/week14_match.py week14/cache/sources/wcvp_v16.zip
python scripts/week14_ncbi.py counts
python scripts/week14_ncbi.py pilo
python scripts/week14_ncbi.py offline --genbank (Get-ChildItem data/raw -Filter *.gb | Sort-Object Name | ForEach-Object { $_.FullName }) --output week14/results/pilot_cds_revalidation.csv
python -m unittest discover -s tests
