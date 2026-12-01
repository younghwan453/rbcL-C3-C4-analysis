# 14주차 후속 실행 · 2026-12-01

## Taxonome 원본 복구와 학명 대조

Software Heritage가 보존한 Taxonome 웹사이트의 `grasses_ptype` 페이지에서 저자 공개 Dropbox 링크를 복구했다. 안내에는 2013-09-25 Kew 학명 자료와 Osborne 연구의 분류를 연결했다고 적혀 있다. 원본 `Kew_grass_ptype.jsonlines`는 7,521,780 B이고 SHA-256은 `0e51208fc031f444a266d4069ea01f86aa28fc293b0fb7b0d1512f548a5fe158`이다. [Taxonome 보존 문서](https://archive.softwareheritage.org/api/1/content/sha1_git:0475a25273360d17fda36d2b6bb8167b7a9579bc/raw/) · [저자 공개 JSONLines](https://www.dropbox.com/s/pc9z0n1dzxk5y0c/Kew_grass_ptype.jsonlines?dl=1)

12,206개 행 중 이명법 이름 12,070개와 종하 분류군 136개가 있다. 불확실·잡종 표시 행을 제외한 역사적 이명법 이름은 11,289개다. 논문에 보고된 모집단 11,087종과 행별 대응은 추가 확인이 필요하다. 원본 JSON의 광합성 유형 필드는 종별 관찰과 속 수준 추론을 구분하지 않는다. Wiley의 직접 다운로드 및 대체 경로는 이번에도 HTTP 403을 반환해 S2·S3·S4의 시트와 근거 열을 확인할 수 없었다. [Osborne et al. 2014](https://doi.org/10.1111/nph.12942)

WCVP v16의 정확한 학명·동의어로 이름을 연결했다. 종으로 연결된 원본 9,401행은 현행 종 ID 9,225개에 대응했다. 여러 ID가 연결되는 1,494행, 역사적 주 이름에 대응이 없고 동의어만 연결되는 167행, 직접 대응이 없는 228행은 보류했다. 잠정 C3 5,279종과 C4 3,893종을 확보했다. 이 분류 후보는 NCBI CDS 유무를 확인하기 전의 수다. [WCVP v16](https://doi.org/10.34885/egs6-cp24)

Yogadasan et al. 보충표 S1 135행을 별도로 대조했다. 두 자료에서 이진 분류를 비교할 수 있는 85종 중 84종이 일치했다. `Brachiaria fragrans`의 현행 학명 `Urochloa fragrans`는 Taxonome에서 C4, 후속 보충표에서 C3로 기록되어 잠정 CDS 표본에서 보류했다. 42종은 대조할 잠정 Taxonome 분류가 없었고, 7종은 WCVP에 직접 대응하지 않았으며 1종은 학명이 모호했다. [Yogadasan et al. 2023](https://doi.org/10.1093/gbe/evad129) · [보충자료 원본](https://www.ebi.ac.uk/biostudies/studies/S-EPMC10368328) · [Kew 학명 대응](https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:77368981-1) · [행별 대조표](results/yogadasan_archive_crosscheck.csv)

## 예비 배치로 검사한 분석

GenBank 예비 배치 36건 중 24건의 CDS가 검증을 통과했다. 정확한 source 학명, 분류 근거, 완전성 조건을 적용해 16개 잠정 레코드를 확보하고 종당 하나를 골라 C3 2종, C4 2종을 비교했다. MUSCLE 5.3의 단백질 정렬은 485열이며 관찰된 잔기가 두 종류 이상인 열은 37개였다. 네 종 모두 정렬에서 공백을 제거한 단백질과 원래 번역이 일치했고, 코돈 역매핑은 종결 코돈을 제외해 세 염기 단위를 유지했다. 참조 잔기 번호는 옥수수 `Zea mays`의 무공백 단백질 좌표다. [MUSCLE 5 문서](https://drive5.com/muscle5/manual/cmd_align.html)

현재 자동 테스트는 33건이다. 새 테스트는 역사적·현행 학명의 다대일 연결과 모호성, 종하 근거 충돌, CDS 역매핑, 참조 좌표를 검사한다. 후보의 비교 대상은 자연계의 유형별 무작위 표본보다 GenBank 등재와 주석 품질에 영향을 받는다. 아과는 GenBank 분류를 사용하며, 집단 평균 차이는 기술통계다.

## 전체 조회 범위의 수집·비교 결과

NCBI 조회에서 확정한 accession.version **19,610건**을 393개 배치로 받아 전체 목록과 대조했다. 완전한 `rbcL` CDS **6,632건**이 검증을 통과했고 12,978건은 제외됐다. 압축 원본 GenBank의 실제 합계는 0.759 GB다. 배치 원본, 검증 CSV와 검색 스냅샷은 로컬 캐시에 저장했다. [검증 기록](results/provisional/provisional_verification.json)

검증 레코드 중 2,955건을 잠정 분류 및 선택 조건에 연결했다. 종별로 대표 하나를 골라 **1,003종(C3 606종, C4 397종)**을 분석했다. NCBI source가 종하 이름이나 미동정 문자열로만 제시되는 경우는 종 계보 확인 전까지 보류했다. 분류 근거가 상충하거나 WCVP 대응이 모호한 경우도 보류했다. Taxonome과 별도 검토한 종별 근거가 일치하는 대표 9종(C3 4종, C4 5종)의 값은 집단 요약에 따로 포함했다. [종별 비교표](results/provisional/provisional_species_metrics.csv) · [대표 선정 감사표](results/provisional/provisional_candidate_accessions.csv)

아래는 종결 코돈을 제외한 종별 GC의 단순 평균이다. 가장 큰 평균 차이는 Panicoideae에서 0.581%p였고, 세 비교 범위 모두 잠정 C4 표본의 평균이 더 낮았다. 표본은 GenBank 등재 여부와 주석 품질에 따라 달라진다. 집단의 계통 구성 차이도 함께 고려해야 한다.

| 비교 범위 | C3 종 수 | C4 종 수 | C3 평균 GC (%) | C4 평균 GC (%) | C4−C3 (%p) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Poaceae | 606 | 397 | 44.021 | 43.646 | −0.376 |
| PACMAD | 54 | 397 | 44.034 | 43.646 | −0.388 |
| Panicoideae | 25 | 268 | 44.072 | 43.491 | −0.581 |

![잠정 집단의 CDS GC 분포](results/provisional/provisional_gc.png)

[집단별 기술통계](results/provisional/provisional_group_metrics.csv) · [아미노산 조성](results/provisional/provisional_amino_acid_composition.csv) · [코돈 조성 및 RSCU](results/provisional/provisional_codon_composition.csv)

MUSCLE 5.3 단백질 정렬은 497열이며 관찰 잔기가 두 종류 이상인 열은 131개였다. 코돈 역매핑으로 만든 CDS 정렬은 1,491열이다. 시금치 PDB 1RCX 저자 체인 L과 RefSeq NP_054944.1의 149·309번을 확인하고, 옥수수 NP_043033.1의 동등 위치를 통해 정렬 157열과 317열에 연결했다. 시금치는 좌표 대조에만 쓰였다. 309번의 아이소류신(I)은 잠정 C3에서 1/606종, C4에서 203/397종에서 관찰됐다. [Kapralov et al. 2011](https://doi.org/10.1093/molbev/msq335) · [PDB 1RCX](https://www.rcsb.org/structure/1RCX) · [시금치 RefSeq](https://www.ncbi.nlm.nih.gov/protein/NP_054944.1) · [좌표 대조표](results/provisional/provisional_spinach_position_map.csv) · [종별 잔기](results/provisional/provisional_species_candidate_residues.csv)

[단백질 정렬](results/provisional/provisional_aligned_protein.fasta) · [CDS 정렬](results/provisional/provisional_aligned_cds.fasta) · [잔기 빈도](results/provisional/provisional_residue_profile.csv)

GPWG III 공개 핵 계통수의 1,153개 말단 중 잠정 표본 292종(C3 150종, C4 142종)을 명확히 연결했다. 해당 말단만 남긴 부분 계통수와 대응표를 만들었다. 계통을 보정한 비교 검정은 표본 확정 뒤 수행할 단계다. [GPWG III 데이터](https://zenodo.org/records/13778480) · [핵 계통수 대응표](results/provisional/provisional_nuclear_tree_coverage.csv) · [부분 핵 계통수](results/provisional/provisional_nuclear_species_tree.nwk)

자동 테스트 33건이 통과했다. 전체 accession 목록, 1,003개 대표 CDS 번역, GC 독립 재계산, 두 정렬의 공백 위치, 핵 계통수 말단 및 300 dpi PNG를 대조했다. Osborne S2·S3·S4 원본의 접근 제한으로 논문 모집단의 행별 대조와 속 추론을 제외한 민감도 분석은 남아 있다. [전체 산출물 검증](results/provisional/provisional_verification.json)

## 재실행 명령

rbcL Conda 환경을 활성화한 뒤 저장소 루트에서 실행한다. Taxonome, WCVP, Yogadasan, GPWG III, 시금치 RefSeq 및 구조 원본은 위 출처에서 확보해 같은 파일명으로 캐시에 둔다. MUSCLE 경로는 현재 설치 위치를 사용한다. NCBI 원본 수집은 검증된 압축 배치를 다시 사용한다.

~~~powershell
python scripts/week14_taxonome.py week14/cache/sources/Kew_grass_ptype.jsonlines week14/cache/sources/wcvp_v16.zip --output week14/cache/taxonome_matches
python scripts/week14_crosscheck.py week14/cache/sources/evad129_supplementary_data.docx week14/cache/sources/wcvp_v16.zip week14/cache/taxonome_matches/taxonome_wcvp.csv week14/results/yogadasan_archive_crosscheck.csv
python scripts/week14_ncbi.py bulk --output week14/cache/bulk
python scripts/week14_screen.py --wcvp week14/cache/sources/wcvp_v16.zip --archive-types week14/cache/taxonome_matches/taxonome_wcvp.csv --crosscheck week14/results/yogadasan_archive_crosscheck.csv --collection week14/cache/bulk --output week14/results/provisional
python scripts/week14_align.py --screen week14/results/provisional --muscle C:/rbcL_project/.tools/muscle.exe --output week14/results/provisional
python scripts/week14_tree_coverage.py --wcvp week14/cache/sources/wcvp_v16.zip --tree-archive week14/cache/sources/astralpro_trees.zip --tree-metadata week14/cache/sources/gpwgIII_samples_metadata_taxonomy.tsv --screen week14/results/provisional --output week14/results/provisional
python scripts/week14_reference_sites.py --spinach week14/cache/sources/NP_054944.1.fasta --structure week14/cache/sources/1RCX.cif --aligned week14/results/provisional
python -m unittest discover -s tests
~~~
