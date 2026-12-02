# 15주차 후속 연구 · Osborne 확장 표본

14주차에서 검증한 완전 rbcL CDS 1,363종으로 기존 15주차 통계 분석을 다시 실행했다. 전체 벼과의 GC 차이는 유지됐으며 GC3의 평균 차이는 거의 사라졌다. [14주차 확장 보고서](../week14/continuation_2026-12-02.md)

## GC와 GC3

차이의 단위는 C4−C3 평균의 퍼센트포인트다. Welch 95% 구간과 p값은 종을 독립 관측으로 취급한 탐색적 지표다. 아미노산 조성과 코돈 빈도는 합이 100%인 조성 자료이며 BH 보정은 기존 15주차와 같이 지표 계열별로 적용했다.

| 비교 범위 | 확장 C3 / C4 | 확장 GC (%p) | 기존 GC3 (%p) | 확장 GC3 (%p) | 확장 GC3 95% 구간 (%p) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Poaceae | 793 / 570 | -0.359 | -0.124 | -0.002 | -0.097 ~ +0.092 |
| PACMAD | 73 / 570 | -0.370 | -0.478 | -0.417 | -0.638 ~ -0.197 |
| Panicoideae | 35 / 394 | -0.504 | -0.674 | -0.545 | -0.706 ~ -0.383 |

전체 벼과의 GC1 차이는 -1.052%p로 코돈 위치별 차이 중 가장 컸다. 종 수준의 실측·문헌 근거를 요구한 30종에서 전체 GC 차이는 -0.008%p였고 95% 구간은 -0.243~+0.227%p였다.

## 잔기와 계통 민감도

시금치 참조에 연결된 309번의 Isoleucine은 C3 1/793종과 C4 259/570종에서 관찰됐다. 149번 Alanine의 빈도는 두 유형 모두 0이었다. 두 위치는 14주차 좌표표를 단백질 정렬에 적용해 다시 집계했다.

광합성 유형이 모두 포함된 속은 2개였으며 두 속의 GC 차이 방향은 달랐다. GPWG III 핵 계통수에 연결된 454종 가운데 가지치기 후 유형이 다른 자매 말단은 3쌍이었다. GC는 C4가 낮은 쌍 2개와 동률 1개였다. 대응쌍 수가 적어 이 비교를 전체 벼과의 독립적인 전환 효과로 일반화할 수 없다.

![확장 GC 및 309번 잔기 비교](results/expanded_osborne/expanded_gc_and_residues.png)

## 재현 및 검증

저장소 루트에서 rbcL 환경을 활성화하고 다음 명령을 실행한다.

~~~powershell
python -B scripts/week15_osborne_statistics.py
~~~

[Welch 비교](results/expanded_osborne/welch_tests.csv) · [잔기 Fisher 검정](results/expanded_osborne/site_fisher_tests.csv) · [속 내 비교](results/expanded_osborne/within_genus_differences.csv) · [핵 계통수 자매종](results/expanded_osborne/nuclear_sister_differences.csv) · [부호 검정](results/expanded_osborne/paired_sign_tests.csv) · [민감도 표](results/expanded_osborne/sensitivity_descriptives.csv)

CSV 6개의 행·열 구조와 300 dpi PNG를 검사했다. 자동 테스트 결과는 PASS 55, FAIL 0, NOT RUN 0이다. [검증 JSON](results/expanded_osborne/verification.json) · [테스트 로그](results/expanded_osborne/test_results.log)
