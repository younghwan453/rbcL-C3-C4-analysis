# 14주차 후속 연구 · 2026-12-02

Osborne et al.의 로컬 보충자료 6개와 기존 GenBank 캐시를 사용해 역사 모집단의 C3·C4 완전 rbcL CDS 비교를 **1,363종**으로 확대했다. C3 793종과 C4 570종이다. 1,003종 잠정 표본에 360종이 추가됐고 제외된 기존 종은 없었다. [결과 폴더](results/expanded_osborne/) · [모집단 복원 보고서](results/expanded_osborne/population_reconstruction_report.md)

## 기존 연구와 입력 자료

이전 실행에서는 Wiley가 HTTP 403을 반환해 Taxonome의 유형 필드로 잠정 분류했다. 완전 CDS 6,632건 중 2,955건이 당시의 학명·유형·레코드 조건을 충족했고, 종당 하나를 선정해 1,003종이 됐다. 당시 조건은 종하 source 이름, 상충하는 학명과 유형, 완전성 표기가 없는 큰 레코드 등을 보류했다. 모집단 후보의 숫자에 인위적인 상한을 적용하는 과정은 없었다. [2026-12-01 실행 보고서](continuation_2026-12-01.md)

보충자료의 바이너리 Word는 OLE 스트림과 본문 piece table에서 읽었고, DOCX는 OOXML 본문, 구형 XLS는 xlrd로 읽었다. S2/S3/S4의 실제 시트는 각각 `Sheet1`, `Table S1`, `Table S2`였다. Excel 행 번호, Notes의 문단 위치, Word 표의 순번 및 원본 근거를 기록했다. [출처·용량·형식·SHA-256](results/expanded_osborne/osborne_source_inventory.csv) · [파싱 감사표](results/expanded_osborne/osborne_parse_audit.csv)

| 표 | 확인 결과 |
| --- | --- |
| S1 | 측정 자료 100행, 기재명 기준 96종과 종하 표본. Methods S1의 97종 설명과 파싱한 이름 수의 차이는 해소되지 않았다. |
| S2 | 미확정 43개 고유 역사적 이름과 동의어 연속행 2개. 논문 본문의 41종 집계와 파일의 차이를 그대로 기록했다. |
| S3 | 역사적 속 708개. 원문 C3 391, C4 306, 혼합·예외 표기 9, unknown 2. |
| S4 | 역사적 종 이름 463개. C3 252, C4 169, unknown 41 및 잠정 중간형 기재 1. 근거 분류는 이 연구 실측 94, 종별 문헌 근거 326, 분류학적 추론 1, 미확정 42였다. |

Methods S1의 해부학, 안정동위원소, 생리·생화학 판정을 참조했다. S1의 저자 제시 탄소동위원소 범위를 증거로 사용하되 문헌상 중간형을 덮어쓰는 데 쓰지 않았다. 단일 유형 S3는 당시 속 범위에 한해 적용했다. `Panicum`과 `Streptostachys`의 넓은 속 개념과 혼합 속에는 종 판정이 필요했다. `Aristida longifolia`와 `Eragrostis walteri`는 종별 예외로 처리했다. `Chaetobromus`의 종하 실측과 `Stipagrostis paradisea`의 C4 근거를 확인했다. `Neurachne`의 후속 문헌과 충돌하는 판정은 보류했고, `Steinchisma`의 중간형과 `Alloteropsis semialata`의 종내 변이를 유지했다. S2의 이름 43개는 모두 unknown으로 남겼다. `Urochloa fragrans`의 이견도 근거 감사표에 보존했다. [Osborne et al.](https://doi.org/10.1111/nph.12942) · [Neurachne 후속 연구](https://doi.org/10.1093/plphys/kiae424) · [Yogadasan et al.](https://doi.org/10.1093/gbe/evad129)

## 모집단과 NCBI 커버리지

| 단계 | 실측 수 | 단위 |
| --- | ---: | --- |
| Osborne 논문 보고 모집단 | 11,087 | 종 |
| Dataset A에서 복원한 역사적 후보 | 11,289 | 고유 이명법 이름 |
| 인정명 직접·동의어 포함 매칭 | 10,424 | 역사적 이름 |
| WCVP 대응 보류 | 865 | 역사적 이름 |
| WCVP로 연결된 역사적 후보 | 10,180 | 고유 현대 종 ID |
| 기존 캐시에서 완전 CDS가 있어 표적 검색을 생략 | 1,266 | 고유 현대 종 |
| 표적 일괄 검색 완료 | 8,914 | 고유 현대 종 |
| 검색 또는 기존 스냅샷 확인 | 10,180 | 고유 현대 종 |
| 다운로드된 전체 accession.version | 20,871 | 레코드 |
| 완전 CDS 검증 통과 | 6,632 | 레코드 |
| 연결된 완전 CDS 확보 | 1,371 | 고유 현대 종 |
| 부분 rbcL만 확인 | 1,731 | 고유 현대 종 |
| 완전성·번역 등 검증 실패 | 41 | 고유 현대 종 |
| 사용한 검색식에서 연결 가능한 서열 미발견 | 7,037 | 고유 현대 종 |
| 완전 CDS가 있으나 C3/C4 비교에 미포함 | 8 | 고유 현대 종 |
| Dataset B 최종 C3 / C4 | 793 / 570 | 고유 현대 종 |
| Dataset B의 논문 집계 대비 비율 | 12.29% | 1,363 / 11,087 |
| 잠정 표본 대비 추가 / 제외 | 360 / 0 | 고유 현대 종 |

논문 모집단과 역사적 후보 11,289개 사이의 정확한 일대일 관계는 미확정이다. 논문 집계 대비 비율은 해당 분모를 사용한 규모 비교다. 현대 WCVP에 연결된 역사적 후보 기준으로는 1,363/10,180, 약 13.39%를 분석했다. 현대 종 기준 분류는 C3 5,833, C4 4,299, intermediate 5, variable 1, unknown 36, conflict 6이다. 역사적 이름 기준은 [모집단 복원 보고서](results/expanded_osborne/population_reconstruction_report.md)에 제시했다.

기존 배치 393개를 압축 해제해 19,610개 accession.version, 기존 감사값 및 SHA-256을 대조했다. 압축 합계는 759,155,698바이트였다. NCBI Taxonomy의 종 조상과 WCVP의 인정명·동의어를 이용해 종하 이름을 연결했다. 기존에 받지 않은 287건을 보완 검색으로, 974건을 309개 표적 질의 그룹으로 추가 다운로드했다. 표적 검색에서 확인한 대형 핵 염색체 4건은 Entrez 요약으로 확인해 다운로드 후보에서 제외했다. 기록된 표적 조회·다운로드 실패는 0건이다. 새로 받은 1,261건 중 완전 CDS를 추가한 경우는 없었고 부분 서열 커버리지는 증가했다. `sequence_not_found`는 실제 수행한 질의와 학명 연결의 범위를 의미한다. WCVP 보류 이름 865개에는 그 상태를 적용하지 않았다. [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25497/?report=printable) · [커버리지](results/expanded_osborne/species_coverage.csv)

GenBank의 엄격한 CDS 검증과 대표 선정 우선순위는 기존과 같다. 검증에는 Poaceae 계통, rbcL 주석, 좌표·방향·reading frame, 모호 염기, 내부 종결, 유전부호와 주석 번역을 사용했다. 엽록체 출처가 확인됐어도 전체 게놈 완전성 표기가 없어 보류된 길이 50 kb 이상의 후보를 재검토했다. 476개 중 색소체 출처 471개에는 완전 **CDS** 순위를 적용했고, 미토콘드리아 출처 5개는 계속 보류했다. 이 변경 전 Dataset B는 1,259종, 적용 후에는 1,363종이었다. 선정된 네 기존 대표 accession이 바뀌었다. 종 수 증가 원인은 기존 캐시의 학명·분류 재연결 256종과 색소체 출처 검토 104종이다. 실제 CDS가 동일한 다른 종은 유지했고, Dataset B의 종별 대표는 1,363개, 고유 DNA 서열은 843개였다. [큰 레코드 감사표](results/expanded_osborne/large_record_source_review.csv) · [대표 후보](results/expanded_osborne/candidate_accessions.csv)

## 비교 결과

종결 코돈을 제외한 종별 GC 평균의 비교다. 기존 CSV의 값은 독립적으로 재집계했다. 세 범위 모두 확장 후 C4 평균 GC가 더 낮았다. 기존 1,003종만 유지하고 대표 서열을 바꿨을 때 벼과 전체 효과 변화는 약 −0.00023%p였다. 기존 종의 유형 변경은 없었고, 같은 GC 계산식을 사용했다. 표본 구성 확대가 관찰된 변화의 대부분을 설명한다. [단계별 비교](results/expanded_osborne/baseline_vs_expanded.csv)

| 범위 | 잠정 C3 / C4 | 확장 C3 / C4 | 확장 C3 GC (%) | 확장 C4 GC (%) | 잠정 C4−C3 (%p) | 확장 C4−C3 (%p) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Poaceae | 606 / 397 | 793 / 570 | 43.995 | 43.637 | −0.376 | −0.359 |
| PACMAD | 54 / 397 | 73 / 570 | 44.007 | 43.637 | −0.388 | −0.370 |
| Panicoideae | 25 / 268 | 35 / 394 | 43.995 | 43.491 | −0.581 | −0.504 |

Dataset C의 종별 근거 30종(C3 14, C4 16)에서 벼과 전체 차이는 −0.008%p였다. Panicoideae에서는 −0.044%p였다. 근거가 엄격한 소표본에서도 방향은 같았지만 차이 크기가 크게 줄었다. 표본의 계통 구성과 NCBI 등재 편향을 고려해야 한다. [그룹별 지표](results/expanded_osborne/group_metrics.csv) · [아과·속 분포](results/expanded_osborne/taxonomic_distribution.csv)

MUSCLE 5.3 `-super5`에서 고유 단백질 508개를 정렬한 뒤 모든 종에 복원했다. 단백질 정렬은 507열이며 CDS 정렬은 1,521열이다. 완전 커버리지 보존열은 338개, 가변열은 153개였다. 시금치 NP_054944.1과 PDB 1RCX를 대조하고 옥수수 NP_043033.1을 통해 149번과 309번을 다시 매핑했다. 이번 정렬에서도 각각 157열과 317열이었고, 두 위치의 커버리지는 100%였다. [좌표 대조](results/expanded_osborne/reference_position_map.csv) · [정렬 및 잔기 빈도](results/expanded_osborne/)

| 시금치 위치 | 잔기 | C3 (n=793) | C4 (n=570) |
| --- | --- | ---: | ---: |
| 149 | A | 0 (0.00%) | 0 (0.00%) |
| 149 | D | 21 (2.65%) | 0 (0.00%) |
| 149 | E | 11 (1.39%) | 0 (0.00%) |
| 149 | H | 0 (0.00%) | 18 (3.16%) |
| 149 | L | 69 (8.70%) | 0 (0.00%) |
| 149 | N | 0 (0.00%) | 2 (0.35%) |
| 149 | Q | 692 (87.26%) | 550 (96.49%) |
| 309 | I | 1 (0.13%) | 259 (45.44%) |
| 309 | M | 792 (99.87%) | 311 (54.56%) |

D149A는 두 그룹에서 A가 관찰되지 않았다. M309I의 I 비율 차이는 잠정 C3 1/606, C4 203/397에서 확장 후 C3 1/793, C4 259/570으로 유지됐다. 옥수수 좌표 기준 추가 후보에는 468번 D(C3 2/793, C4 501/570)와 359번 S(C3 54/793, C4 534/570)가 있다. 빈도 차이는 기술적 결과이며, Kapralov et al.의 *Flaveria* 결과를 벼과의 기능 검증으로 해석할 수 없다. [후보 잔기 CSV](results/expanded_osborne/candidate_residues.csv) · [Kapralov et al. 2011](https://doi.org/10.1093/molbev/msq335)

GPWG III 핵 계통수 1,153개 말단에서 Dataset B 454종(C3 221, C4 233)을 연결했다. 잠정 분석의 292종에서 커버리지가 늘었다. 매칭 표본으로 가지치기한 계통수에서 유형이 다른 비중복 자매 말단 쌍은 전체 벼과와 PACMAD에서 각각 3쌍, Panicoideae에서 1쌍이었다. 자매쌍 평균 차이는 각각 −0.327, −0.327, −0.070%p였다. 표본이 적고 전체 모집단의 독립 전환을 대표하는지 확인할 수 없어 PGLS와 인과 추론을 수행하지 않았다. [핵 계통 커버리지](results/expanded_osborne/nuclear_tree_coverage.csv) · [자매종 비교](results/expanded_osborne/nuclear_sister_pair_summary.csv) · [GPWG III 자료](https://zenodo.org/records/13778480)

## 산출물과 재현

- Dataset A는 [역사적 모집단과 확보 상태](results/expanded_osborne/dataset_a_historical_population.csv)다.
- Dataset B는 [전체 CDS 분석 종](results/expanded_osborne/dataset_b_full_length_rbcl.csv)과 CDS·단백질 및 정렬 FASTA다.
- Dataset C는 [종별 실측·문헌 근거가 있는 30종](results/expanded_osborne/dataset_c_species_evidence.csv)이다.
- Dataset D는 [부분 서열 1,731종과 accession 목록](results/expanded_osborne/dataset_d_partial_accessions.csv) 및 FASTA 4,563건이다. 좌표 확인이 안 된 일부 독립 레코드는 표제 기반의 원시 조각으로 표시했다. 공통 상동 구간을 정하지 않아 조성·잔기 분석에 사용하지 않았다.
- Dataset E는 [현대 WCVP 종의 확장 표본](results/expanded_osborne/dataset_e_current_poaceae.csv) 1,366종(C3 795, C4 571)이다. 이 중 Dataset B 밖의 종은 3개다. WCVP 12,484개 전체 목록은 별도 CSV에 보존했다.
- 13종류의 [300 dpi 그림](results/expanded_osborne/figures/)은 실제 CSV에서 작성했다. [검증 JSON](results/expanded_osborne/verification.json) · [실행 로그](results/expanded_osborne/execution_log.txt)

작업 사본은 기존 원격 이력 `6dff536`에서 시작했다. 기존 Pilot, 1,003종 잠정 결과와 원본 보충자료를 유지했다. 로컬 rbcL Conda의 Python 3.13.18, Biopython 1.88, pandas 3.1.1, Matplotlib 3.11.2를 사용했다. xlrd 2.0.2와 olefile 0.47은 쓰기 가능한 패키지 경로에 설치해 같은 환경에서 불러왔다. MUSCLE은 기존 Windows 5.3 빌드를 사용했다. [공식 MUSCLE 5.3 배포](https://github.com/rcedgar/muscle/releases/tag/v5.3)

다음은 저장소 루트에서 실행한다. 원본 보충자료 6개는 로컬 파일을 `week14/cache/sources/`에 복사한다. Taxonome, WCVP, GPWG III, 시금치 및 구조 원본과 기존 NCBI 캐시의 출처는 [이전 실행 보고서](continuation_2026-12-01.md)에 있다. 보충자료와 GenBank 캐시, NCBI 인증·연락 정보를 저장소에 포함하지 않는다. NCBI 조회는 `NCBI_EMAIL` 환경변수를 읽고 재시도·요청 간격·체크포인트를 적용한다.

~~~powershell
conda activate rbcL
python -m pip install xlrd==2.0.2 olefile==0.47
$src = 'week14/cache/sources'
$out = 'week14/results/expanded_osborne'
$bulk = 'week14/cache/bulk'
$add = 'week14/cache/expanded_ncbi'
$target = 'week14/cache/expanded_targeted'
$provisional = 'week14/results/provisional'
$muscle = 'C:/rbcL_project/.tools/muscle.exe'
python scripts/week14_osborne_sources.py $src $out
python scripts/week14_osborne_population.py $src $out
python scripts/week14_expanded_cache.py $bulk $out
python scripts/week14_expanded_ncbi.py taxonomy $bulk $add
python scripts/week14_expanded_ncbi.py search $bulk $add
python scripts/week14_expanded_cache.py $bulk $out --extra $add
python scripts/week14_osborne_targeted.py $src $out $bulk $add $target
python scripts/week14_expanded_cache.py $bulk $out --extra $target --label targeted --previous $add
python scripts/week14_expanded_ncbi.py taxonomy $bulk $target --audit "$out/supplemental_cache_records.csv" "$out/targeted_cache_records.csv"
python scripts/week14_expanded_cache.py $bulk $out --review-large
python scripts/week14_osborne_analyze.py $src $out $provisional --lineage-paths "$add/taxonomy_lineage.json" "$target/taxonomy_lineage.json" --targets $target
python scripts/week14_osborne_alignment.py $out $src $provisional $muscle
python scripts/week14_osborne_figures.py $out
python -m unittest discover -s tests -v
~~~

Git commit과 push는 사용자 승인 대기 상태다.


### 테스트 실행 기록

기존 체크아웃에는 14주차 보고 당시의 33건과 이미 올라온 15주차 테스트 4건이 있었다. 이번에 18건을 추가해 총 55건을 실행했다. PASS 55, FAIL 0, NOT RUN 0이다. 테스트 집계와 별도로, 표본 부족 때문에 계통 회귀를 수행하지 않았으며 Dataset D는 부분 서열 아카이브로 사용했다.
