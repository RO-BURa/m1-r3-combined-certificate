# m₁(ℝ³) ≤ 0.134048857 — 고차 앵커 구면 완화

주장: 단위거리를 피하는 ℝ³의 가측집합의 상밀도는 **0.134048857 이하**. 따라서 χ_m(ℝ³) ≥ 8.
상태: 기계 검증된 인증서 (검증기 1개). 수학자 검토는 받지 않음.
작성일 2026-12-21 (KST). 계산과 문서 작성에 AI Assistant를 사용함.

*English summary.* A Lagrangian (dual) certificate for a single-anchored relaxation: the conditional triple density
m_ij(c) of points on shells of radii r_i, r_j around an occupied anchor, expanded in Legendre polynomials up to degree
L = 32, with Bernstein-tested Boolean inequalities of degree K = 32 (Wong's block uses degree 3, the previous bundle 14),
positive semidefinite moment matrices, Bessel bridges to the pair correlation, explicit tail bounds for degrees > L, and
K. T. Wong's finite rows (arXiv:2612.19123), checked with his own routines. 21 shell radii. `python3 verify_v4.py cert.json`
checks everything in exact rational / ball arithmetic.

## 단계별 결과

| 상계 | 내용 | 검증 |
|---|---|---|
| 0.141722637 | 내 이전 저장소 (격자 창) | 이전 검증기 |
| 0.141822 | Wong, arXiv:2612.19123 Theorem 1.2 | Wong 검증기 |
| 0.141617055 | 두 인증서를 그대로 합침 (m1-r3-combined-certificate) | verify_combined.py |
| 0.138556779 | 창 커널 + 반지름 21개, 3차 블록 (m1-r3-combined-v2) | verify_combined.py |
| 0.135983115 | 창 없이, 반지름 21개, 14차 블록 (m1-r3-combined-v3) | verify_combined.py |
| 0.135761317 | 이 방식, 반지름 11개, 차수 32 | verify_v4.py |
| 0.134527528 | 이 방식, 반지름 21개, 차수 32, 반복 1회 | verify_v4.py |
| **0.134048857** | 이 방식, 반지름 21개, 차수 32, 반복 2회 (이 묶음) | verify_v4.py |

## 무엇이 달라졌나

v3까지는 Wong의 Proposition 5.5 형식(차수 ≤ 14만 허용)에 맞춘 블록을 썼다. 이번에는 같은 성질을 직접 쓰는
완화 문제를 새로 세우고, 그 쌍대 해(라그랑주 승수)를 정확한 산술로 검증하는 검증기 `verify_v4.py`를 따로 만들었다.
그래서 Bernstein 차수와 Legendre 차수를 자유롭게 올릴 수 있었고, 차수를 올리는 것이 가장 효과가 컸다
(반지름 11개, 부동소수: 차수 14 → 0.13717, 24 → 0.13638, 32 → 0.13577, 48 → 0.13501, 64 → 0.13452).

### 완화 문제 (build_exact.py)

정규화: δ = 밀도, F(d) = 두 점이 거리 d로 모두 집합에 있을 밀도, φ(d) = F(d)/δ = δ + ∫ sinc(td) dμ(t) (μ ≥ 0, 질량 ≤ 1).
집합에 들어간 점(앵커)을 하나 고르고, 반지름 r_i, r_j인 구면 위 두 점이 사이각 코사인 c로 모두 집합에 있을 조건부 확률을
m_ij(c) = Σ_ℓ (2ℓ+1) M_ℓ[ij] P_ℓ(c) 로 쓴다.

- 단위거리 회피: F(1) = 0, F′(1) = 0.
- Boolean 부등식: 0 ≤ m ≤ φ(r_i), φ(r_j), m ≤ φ(d), m ≥ φ(r_i) + φ(r_j) − 1. 다항식 부분은 차수 K Bernstein 계수로 검사.
- 양의 준정부호: 각 ℓ에서 M_ℓ ⪰ 0 (ℓ = 0은 테두리 포함), 그리고 μ에서 오는 Bessel 행렬 B_ℓ(μ) − M_ℓ ⪰ 0 (반지름 1 포함).
- 점 값: 같은 삼각형을 다른 꼭짓점에서 본 값이 같다는 등식 등. ℓ > L 부분은 띠별 오차 변수 |e_b| ≤ ρ_b(c)(s_bi + s_bj)/2로 엄밀히 처리.
- Wong의 유한 행 (sharp.json, 원본 그대로; 각 행의 타당성은 Wong 루틴으로 다시 검사).

검증기는 승수 y_eq, y_le ≥ 0, Z ⪰ 0(정확한 유리수로 확인)에 대해 항등식
C0 + Σ G_v x_v + ∫ g dμ ≤ 0 을 공 산술로 확인하고, 모든 t > 0에서 g(t) ≥ −η 임을 구간 덮기로 확인한 뒤
δ ≤ (−C0 + Σ|G_v| B_v + η) / G_δ 를 낸다 (|φ|, |M|, s ≤ 1, |e_b| ≤ ρ_b).

## 검증

필요: Python 3, numpy, python-flint. 약 12분.

```
python3 verify_v4.py cert.json
```

마지막 줄: `RESULT: ... upper density <= 0.134048857`. 실행 결과는 `verify_output.txt`.

## 파일

| 파일 | 내용 |
|---|---|
| `verify_v4.py` | 검증기 |
| `build_exact.py` | 완화 문제의 제약을 정확한 산술로 만드는 코드 (검증기와 탐색이 같이 씀) |
| `kernelcheck.py` | 구간 덮기와 Bessel 함수 상계 루틴 (m1-r3-combined의 `verify_combined.py`와 같은 파일) |
| `anchored_rows.py`, `sharp.json` | Wong의 루틴과 인증서 (원본 그대로, CC BY 4.0) |
| `cert.json` | 승수 (정수/10¹⁵), K = 32, L = 32, η = 2×10⁻⁵ |
| `search/` | 승수를 찾은 코드 (증명에는 쓰이지 않음): `search_v4.py` (원문제 SDP), `mkcert.py` (반올림), `loopKL.sh` |

재현: `bash search/loopKL.sh r21k32 32 32 <반지름 21개>` 다음 `python3 search/mkcert.py r21k32.pkl cert.json 2e-5` (반복 2회째 해).
반지름: 1/8 147/1000 1/5 67/250 321/1000 19/50 413/1000 47/100 27/50 3/5 333/500 731/1000 4/5 417/500 9/10 49/50 521/500 117/100 6/5 13/10 7/5.

## 한계와 주의

- 수학자 검토 없음. 검증기는 하나다. 완화 문제의 각 제약이 타당하다는 논증은 위 요약과 코드 주석에만 있다.
- 부동소수 계산으로는 차수 64에서 더 내려가지만(반지름 11개 0.1345), 1/8 = 0.125에는 이 방식만으로 닿기 어려워 보인다.
- 시도했지만 효과가 없던 것: 유한 단위거리 그래프(최대 27점)의 독립집합 조건, 조건부 창, 두 점 고정 블록.

## 인용

- K. T. Wong, arXiv:2612.19123; Zenodo doi:10.5281/zenodo.24761764 (CC BY 4.0).
- RO-BURa, m1-r3-below-one-seventh, m1-r3-combined-certificate.
- F. M. de Oliveira Filho, F. Vallentin, JEMS 12 (2010); C. Bachoc, F. Vallentin, JAMS 21 (2008); G. Ambrus et al., arXiv:2207.14179.
