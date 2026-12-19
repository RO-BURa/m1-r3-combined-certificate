# m₁(ℝ³) ≤ 0.141617055 — 격자 창 인증서와 Wong의 앵커 구면 인증서를 합친 인증서

주장: 단위거리를 피하는 ℝ³의 가측집합의 상밀도는 **0.141617055 이하** (< 1/7). 따라서 χ_m(ℝ³) ≥ 8.
상태: 기계 검증된 인증서 (검증기 1개). 수학자 검토는 받지 않음. 작성일 2026-12-19 (KST). 계산과 문서 작성에 AI Assistant를 사용함.

*English summary.* Combining my earlier lattice-window certificate (m₁(ℝ³) ≤ 0.141722637, repository m1-r3-below-one-seventh) with the finite rows and the
anchored-shell block of K. T. Wong (arXiv:2612.19123, m₁(ℝ³) ≤ 0.141822), reweighted, gives m₁(ℝ³) ≤ 0.141617055.
Both certificates are linear inequalities in the same spectral measure of a periodic unit-avoiding set, so a nonnegative
combination followed by one kernel check is a valid proof. `python3 verify_combined.py combined.json` checks everything.

## 이전 결과와의 관계

| 상계 | 출처 | 방법 |
|---|---|---|
| 0.141822 (Lean: 57/400) | K. T. Wong, arXiv:2612.19123 v2, Zenodo doi:10.5281/zenodo.24761764 (2026-12-05) | 유한 Boolean 행 + 점유된 점을 중심으로 한 구면 블록(구면조화, PSD 다리, 재뿌리내리기) |
| 0.141722637 | 내 이전 저장소 github.com/RO-BURa/m1-r3-below-one-seventh (커밋 f5f47e2) | 격자 창 4개 + 합동류 + 컷 8개 + F′(1) = 0 |
| **0.141617055** | 이 묶음 | 위 두 인증서를 하나의 커널로 합침 |

Wong의 Zenodo 기록(2026-12-05)이 내 이전 노트(2026-12-14)보다 먼저 공개됐다. 이 묶음은 내 결과와 Wong의 결과를 합쳐 둘 중 낮은 상계를 약 1.06 × 10⁻⁴ 더 낮춘 것이다.

## 검증

필요: Python 3, numpy, python-flint. 약 80초 (4코어).

```
python3 verify_combined.py combined.json
```

예상 출력의 마지막 줄:

```
RESULT: every measurable set in R^3 avoiding unit distances has upper density <= 0.141617055   (verified; ...)
        This is smaller than 1/7, so the measurable chromatic number of R^3 is at least 8.
```

`combined.json`은 두 원본 인증서의 SHA-256을 담고 있어서, 원본이 바뀌면 검증이 멈춘다.

## 무엇을 확인하나 (자세한 유도는 `verify_combined.py` 머리말)

S를 주기적이고 단위거리를 피하는 밀도 δ의 집합, ν_m = |f̂(m)|², t_m = 2π|m|/L 라 하자. 두 인증서는 모두 같은 ν에 대한 부등식이다.

1. **창 부분 (W)** — `cert_m3_twoscale.json`. 기존 검증기 `verify_m3.py`의 1–3단계를 그대로 다시 한다: 네 창의 모든 독립집합 열거(μ_w), 합동류(라벨마다 정확히 합동이고 계수 합 0), 컷 8개.
   결과: Σ_m ν_m K_W(t_m) ≤ Σμ_w − G₁′δ, K_W(t) = Σ_d C′(d) sinc(td).
2. **앵커 부분 (A)** — Wong의 `sharp.json`. 행 18개 각각의 모든 합법 마스크(78 067개)가 음이 아님을, 구면 블록의 (C1)·(C2) 양의 준정부호(정확한 유리수 소거), ℓ ≤ 1024 지배 조건과 그 너머의 꼬리, (C3) 궤도 균형을 Wong의 검사 루틴(`anchored_rows.py`, 원본 그대로 복사)으로 다시 확인한다. Wong의 측도는 μ = ν/δ 이므로 각 행·블록 i는 Σ_m ν_m Ψ_i(t_m) ≤ δB_i 가 된다. Ψ_i에는 sinc 항과 구면 베셀 곱 j_ℓ(at)j_ℓ(bt) (ℓ ≤ 7)이 들어 있다.
3. **결합** — 음이 아닌 가중치 θ_i (`row_weights`, `block_weights`, 모두 10¹²로 나눔)와 자유 계수 β (F(1) = 0), κ (F′(1) = 0)로
   K(t) = K_W(t) + Σθ_iΨ_i(t) − β sinc t − κ cos t.
   모든 t > 0에서 K(t) ≥ γ 임을 Arb 구간연산으로 확인한다: [0, T]는 값·도함수 구간과 2차 도함수 상한(구간별, Rayleigh 공식에서 얻은 포락선 사용)으로 덮고, t ≥ T는 명시적인 꼬리 한계로 처리한다.
4. 그러면 (K(0) − γ)δ² + (G₁′ − Σθ_iB_i + γ)δ − Σμ_w ≤ 0 이고, Q(B) > 0인 B = 0.141617055가 상계다.

이번 인증서의 값: K(0) = 10.2520850, γ = −0.023126641, κ = −0.00145, Σθ_iB_i = 0.5998859, Σμ_w = 0.0169858163, q₂ = 10.2752117, q₁ = −1.3352033, T = 5551.1, 커널 평가 24 020회.

가중치가 붙은 Wong의 행: 작은 축척의 공선 삼각형(tri-opt) 여러 개, rot3, layer-fit, FitQ3, flex, mirror 일부, 그리고 구면 블록(가중치 약 0.414). Wong 자신의 가중치와는 크게 다르다. 원래 가중치 그대로 두 인증서를 섞으면 이득이 없었다(약 10⁻⁸). 이득은 가중치를 다시 고른 데서 나온다.

## 파일

| 파일 | 내용 | 출처·라이선스 |
|---|---|---|
| `verify_combined.py` | 합친 인증서의 검증기 | 이 묶음 |
| `anchored_rows.py` | Wong의 행·블록 검사 루틴 (원본 그대로) | K. T. Wong, `verify_chi8_rational.py`, CC BY 4.0 (MIT도 가능) |
| `combined.json` | 가중치, β, κ, γ, 두 원본의 SHA-256 | 이 묶음 |
| `cert_m3_twoscale.json` | 격자 창 인증서 (내 이전 저장소) | RO-BURa/m1-r3-below-one-seventh, 커밋 f5f47e2 |
| `sharp.json` | Wong의 Theorem 1.2 인증서 (원본 그대로) | doi:10.5281/zenodo.24761764, CC BY 4.0 |
| `search/make_cert.py`, `search/wprof.py` | 가중치를 찾은 부동소수 LP (증명에는 쓰이지 않음) | 이 묶음 |
| `verify_output.txt` | 검증기 실행 기록 | |
| `SHA256SUMS.txt` | 모든 파일의 SHA-256 | |

가중치를 다시 찾으려면 (약 5분, numpy·scipy 필요):

```
python3 search/make_cert.py cert_m3_twoscale.json sharp.json 0.141625 combined_new.json
```

## 한계와 주의

- 수학자 검토 없음. 검증기는 하나다(기존 저장소처럼 따로 짠 두 번째 검증기는 아직 없다).
- 앵커 부분의 타당성은 Wong의 검사 루틴에 기댄다. 그 루틴과 Proposition 5.5의 증명은 Wong의 것이고, Theorem 1.1 쪽은 Lean으로 형식화돼 있지만 `sharp.json`(Theorem 1.2)은 형식화되지 않았다.
- 2차 도함수 상한은 부동소수로 계산하고 10⁻⁹만큼 키워 쓴다(기존 `verify_m3.py`와 같은 방식). 커널 값 자체는 Arb 구간연산이다.
- 값은 최적이 아니다. 창 계수까지 함께 다시 최적화하면 더 내려갈 수 있다.

## 인용

- K. T. Wong, The measurable chromatic number of three-dimensional Euclidean space is at least eight, arXiv:2612.19123; Zenodo doi:10.5281/zenodo.24761764.
- RO-BURa, m₁(ℝ³) < 1/7 — 인증서와 검증기, github.com/RO-BURa/m1-r3-below-one-seventh.
- F. M. de Oliveira Filho, F. Vallentin, Fourier analysis, linear programming, and densities of distance avoiding sets in ℝⁿ, JEMS 12 (2010).
- G. Ambrus, A. Csiszárik, M. Matolcsi, D. Varga, P. Zsámboki, The density of planar sets avoiding unit distances, arXiv:2207.14179.
