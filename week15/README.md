# 15주차 · 벼과 rbcL 탐색 통계와 최종 보고서

## Abstract

14주차에 확보한 잠정 벼과 표본 1,003종(C3 606종, C4 397종)의 완전한 `rbcL` CDS와 단백질을 종 단위로 비교했다. 전체 표본의 평균 GC는 C3 44.021%, C4 43.646%로 차이는 −0.376%p였다. 시금치 좌표 309번의 아이소류신은 C3 1/606종, C4 203/397종에서 관찰됐다. 같은 속에 두 유형이 있는 경우는 2속이었고, 공개 핵 계통수 부분집합에서 유형이 다른 직접 자매 말단은 1쌍이었다. 계통과 표본 구성의 영향을 포함한 관찰 결과다. [재현성 기록](results/reproducibility.json)

## Introduction

`rbcL`은 엽록체 Rubisco 큰 소단위체를 암호화한다. 벼과에서 C4의 반복적인 진화와 엽록체 유전자 변화 사이의 관계가 보고됐다. *Flaveria* 연구에서 제시된 149번과 309번은 벼과 표본에서도 확인할 수 있는 비교 위치다. 기존 11~13주차의 30종은 예비 연구로 보존했고, 대규모 비교에는 확인 가능한 벼과 종을 사용했다. [Christin et al.](https://doi.org/10.1093/molbev/msn178) · [Kapralov et al.](https://doi.org/10.1093/molbev/msq335) · [14주차 자료](../week14/continuation_2026-12-01.md)

## Research Questions and Hypotheses

- 전체 GC와 세 번째 코돈 위치의 GC(GC3)가 C3와 C4 사이에서 달라지는지 양측으로 비교했다.
- 아미노산 비율, 의미 코돈 빈도와 상대적 동의 코돈 사용량(RSCU)의 차이를 살폈다.
- 시금치 좌표 149A와 309I의 빈도를 비교하고, 범위를 PACMAD·Panicoideae 또는 가까운 분류군으로 줄였을 때 관찰이 어떻게 달라지는지 확인했다.

## Materials and Methods

14주차 고정 커밋 `095380a`의 종별 표, 조성표, 잔기표와 핵 계통수 부분집합을 사용했다. 표본은 Taxonome 기록을 WCVP와 대조하고 완전 CDS를 확인한 종으로 구성됐다. 종별 대표 레코드는 한 건이다. GC와 코돈 지표는 종결 코돈을 제외한다. 관측된 해당 아미노산이 없어 RSCU를 정의할 수 없는 경우는 결측으로 유지했다. [입력 및 선정 절차](../week14/continuation_2026-12-01.md)

연속형 지표에는 양측 Welch 검정을 사용했다. C4−C3 평균 차이, 표본 표준편차, Hedges g와 평균 차이의 95% 신뢰구간을 기록했다. 표본이 부족하거나 두 집단 모두 상수인 비교의 검정값은 비웠다. 149A와 309I에는 양측 Fisher 정확 검정을 사용했으며 빈도와 C4 대 C3 오즈비를 기록했다. 세 범위를 합쳐 핵심 지표, 아미노산, 코돈 빈도, RSCU, 후보 잔기별로 BH 보정을 적용했다. 세 범위는 포함 관계에 있으며 신뢰구간은 개별 비교 기준이다. [SciPy Welch 검정](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html) · [SciPy Fisher 검정](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.fisher_exact.html) · [statsmodels 다중검정](https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html)

두 유형이 관찰된 각 속에서 유형별 종 평균을 구하고 속에 같은 가중치를 주었다. 공개 GPWG III 핵 계통수와 연결된 292종에서는 유형이 서로 다른 직접 자매 말단 쌍을 사용했다. 두 설계 각각에서 GC, GC3, 309I 차이의 부호를 요약하고 동률을 제외한 정확 부호 검정을 적용했다. 핵 계통수의 말단 기준은 가지 길이 모형 없이 가까운 표본을 찾는 데 사용했다. 과거 30종과 종별 근거가 확인된 소표본도 기술통계로 따로 확인했다. [GPWG III 핵 계통수](https://doi.org/10.1111/nph.20263)

## Results

| 범위 | C3/C4 종 수 | GC 평균 차이 (%p) | GC 95% CI (%p) | GC Hedges g | GC3 평균 차이 (%p) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Poaceae | 606/397 | −0.376 | −0.416 ~ −0.335 | −1.205 | −0.124 |
| PACMAD | 54/397 | −0.388 | −0.480 ~ −0.297 | −1.156 | −0.478 |
| Panicoideae | 25/268 | −0.581 | −0.681 ~ −0.480 | −2.794 | −0.674 |

전체 GC의 종별 표준편차는 C3 0.293%p, C4 0.338%p였다. Poaceae 전체의 탐색적 BH 보정값은 GC 약 2.75 × 10⁻⁶⁰, GC3 약 0.0342였다. 조성 비교를 포함한 Welch 표는 447행이다. 검정 가능한 항목 중 BH 보정값 0.05 미만은 핵심 지표 18/21, 아미노산 52/60, 코돈 빈도 134/183, RSCU 121/177이었다. 항목별 표에서 평균·표준편차·결측과 효과 방향을 확인할 수 있다. [전체 Welch 결과](results/welch_tests.csv)

149A는 1,003종 모두에서 관찰되지 않아 검정 가능한 변이가 없었다. 309I는 C3 1/606종(0.17%)과 C4 203/397종(51.13%)에서 관찰됐다. 전체 표본의 오즈비는 약 633이고 탐색적 BH 보정값은 약 6.71 × 10⁻⁹⁸이었다. Panicoideae에서 C3의 309I 관측값이 0건이어서 표본 오즈비는 무한대다. [후보 잔기 결과](results/site_fisher_tests.csv)

![세 비교 범위의 GC 차이와 309I 빈도](figures/provisional_gc_and_residues.png)

- **속 내 비교:** *Neurachne*의 C4−C3 GC 차이는 −0.139%p, *Panicum*은 +0.068%p였다. 두 속에서 309I 차이는 각각 +1.0과 0이었다. [속 비교표](results/within_genus_differences.csv)
- **핵 계통수:** 유형이 다른 직접 자매 말단은 C3 *Neurachne tenuifolia*와 C4 *Neurachne muelleri* 한 쌍이었다. GC 차이는 −0.070%p, GC3 차이는 0이었다. 309I는 C4 쪽에서 관찰됐다. [자매 말단 비교표](results/nuclear_sister_differences.csv) · [정확 부호 검정](results/paired_sign_tests.csv)
- **민감도 확인:** 종별 근거가 확인된 9종에서는 309I가 C3 0/4종, C4 3/5종이었다. 기존 30종 전체의 GC3 평균 차이는 C4−C3 +0.140%p였다. *Flaveria*, *Atriplex*, *Cyperus*, Cleomaceae와 기존 외떡잎·진정쌍떡잎 층은 별도로 요약했다. [민감도와 예비표본 기술통계](results/sensitivity_descriptives.csv)

## Discussion

GC의 전체 평균 차이는 Panicoideae 안에서도 관찰됐지만, 두 유형이 있는 두 속에서는 차이의 방향이 서로 달랐다. 309I의 빈도 차이도 계통에 따라 달라졌다. 이 결과는 서열에 근거한 관찰이며 광합성 유형, 계통 및 표본 선택의 영향이 섞여 있다. 높은 집단 오즈비는 개별 종 분류 성능이나 효소 활성 측정값으로 해석하기 어렵다. 코돈과 아미노산 비율은 합이 100%인 조성 자료이므로 항목별 검정 사이의 의존성을 고려해야 한다.

## Limitations

Osborne 원본 보충표 S2·S3·S4의 접근 제한으로 11,087종 모집단과의 행별 대조와 속 추론 여부의 완전한 구분이 남아 있다. 해당 자료에 근거한 모집단의 포함 여부와 분류를 확정한 뒤 전체 결과를 다시 계산할 수 있다. 핵 계통수는 292종을 포함했고 유형이 다른 직접 자매 말단은 한 쌍이므로 계통을 보정한 효과를 추정하기에는 정보가 제한적이다. 종을 독립으로 처리한 p값과 BH 보정값은 탐색 지표로 해석한다. 실제 Rubisco 효소 활성이나 발현량은 측정 범위 밖이다. [Osborne et al.](https://doi.org/10.1111/nph.12942)

## Conclusion

잠정 벼과 표본에서 C4 집단의 평균 GC와 GC3가 더 낮았고 309I의 빈도는 더 높았다. 가까운 분류군 비교에서 GC 차이의 방향이 달라져, 광합성 유형 자체에 대한 결론은 표본 검증과 더 많은 독립 계통 비교가 필요하다.

## References

[참고문헌과 공식 문서](references.md)

## 실행과 검증

기존 Windows `rbcL` Conda 환경과 Python 3.13.18, Biopython 1.88, SciPy 1.18.1, statsmodels 0.15.0을 사용했다. 저장소 루트에서 실행한다.

~~~powershell
conda activate rbcL
python scripts/week15_statistics.py
python -m unittest discover -s tests
python scripts/verify_week15.py
~~~

고정된 14주차 Git 입력의 깨끗한 사본에 15주차 코드와 테스트를 복사해 실행했다. 통계 CSV 6개와 300 dpi PNG 1개가 바이트 단위로 일치했고 테스트 37건이 통과했다. 이 검증은 저장된 12·14주차 입력에서 15주차 산출물을 다시 생성하는 범위다. [실행 기록과 SHA-256](results/reproducibility.json) · [테스트 결과](test_results.md)

## 2026-12-02 · Osborne 확장 통계 분석

14주차 확장 표본 1,363종으로 통계 비교를 다시 실행했다. [후속 연구 보고서](continuation_2026-12-02.md) · [확장 결과](results/expanded_osborne/)
