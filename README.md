# m₁(ℝ³) ≤ 0.129719262 — 고차 르장드르 앵커 구면 완화

주장: 단위거리를 피하는 ℝ³의 가측집합의 상밀도는 **0.129719262 이하**. 따라서 χ_m(ℝ³) ≥ 8.
상태: 기계 검증된 인증서 (검증기 1개). 수학자 검토는 받지 않음.
작성일 2026-12-24 (KST). 계산과 문서 작성에 AI Assistant를 사용함.

*English summary.* A Lagrangian (dual) certificate for a single-anchored relaxation: the conditional triple density
m_ij(c) of points on shells of radii r_i, r_j around an occupied anchor, expanded in Legendre polynomials up to degree
L = 112 with positive semidefinite mode matrices; degrees above 112 are bounded by explicit band bounds. The Boolean
inequalities m ≤ φ(d), m ≥ 0 and (for eight pairs) m ≤ φ(r_j) are tested against every nonnegative polynomial of
degree ≤ 64 on [−1, 1] through moment (Lukács) matrices on the pairs that carry weight, and by degree-14 Bernstein
coefficients elsewhere. Bessel bridges to the pair correlation (degree ≤ 28), a selected set of 313 re-rooting
triangles, and K. T. Wong's finite rows (arXiv:2612.19123) are included. 22 shell radii.
`python3 verify_v4.py cert.json` checks everything in exact rational / ball arithmetic.

## 단계별 결과

| 상계 | 내용 | 검증 |
|---|---|---|
| 0.141822 | Wong, arXiv:2612.19123 Theorem 1.2 | Wong 검증기 |
| 0.135983115 | 창 없이, 반지름 21개, 14차 블록 (m1-r3-combined-v3) | verify_combined.py |
| 0.134048857 | 반지름 21개, Bernstein 32차, Legendre 32차 (m1-r3-v4) | verify_v4.py |
| 0.131258624 | 위·아래 한계 48차 모멘트 행렬, 쓰이는 쌍만 | verify_v4.py |
| 0.130512838 | Legendre 64차, m ≤ φ(r_j) 8쌍, 꼬리 띠 세분화 (m1-r3-v7) | verify_v4.py |
| 0.130200053 | 모멘트 행렬 64차 그대로, Legendre 전개만 80차 | verify_v4.py |
| 0.129998899 | 같은 방식, Legendre 96차 | verify_v4.py |
| 0.129794822 | Legendre 112차, 재기준 삼각형 411개만 사용 | verify_v4.py |
| **0.129719262** | 반지름 1.5 추가 (22개), Legendre 112차 (이 묶음) | verify_v4.py |

## 무엇이 달라졌나 (v7 대비)

1. **Legendre 차수와 모멘트 행렬 차수를 분리.** 메모리를 많이 쓰는 것은 모멘트 행렬(41×41 이상의 준정부호 블록)이었다.
   모멘트 행렬은 64차로 두고, m_ij(c)의 Legendre 전개만 112차까지 늘렸다. 64차 너머 성분을 거친 띠 상계 대신
   각 ℓ의 양의 준정부호 조건 M_ℓ ⪰ 0으로 직접 묶게 되어 꼬리 오차가 크게 줄었다 (64 → 80 → 96 → 112차:
   부동소수 0.130664 → 0.130418 → 0.130278 → 0.130182; 128차는 0.13017로 거의 같아 112차에서 멈춤).
2. **재기준 삼각형 고르기.** 세 반지름이 삼각형을 이루면 같은 삼각형을 세 꼭짓점에서 본 m 값이 같다는 등식을 넣는데,
   v7에서는 996개 삼각형을 모두 넣었다. 이 등식의 점 값이 모든 ℓ을 서로 묶어 메모리를 키웠다. 쌍대 해에서
   승수가 실리는 삼각형만 남기면(이 묶음 313개: 기존 반지름은 승수 > 10⁻⁷인 것, 새 반지름 1.5가 들어간 것은 전부)
   점 값이 3141개에서 1106개로 줄어 고차가 메모리에 들어간다. 등식을 빼는 것은 완화를 약하게 할 뿐이므로 타당성에는 문제가 없다.
3. **반지름 1.5 추가.** 반지름 21개에 3/2를 더했다 (부동소수 0.130182 → 0.130112).

### 완화 문제 (build_exact.py)

정규화: δ = 밀도, F(d) = 두 점이 거리 d로 모두 집합에 있을 밀도, φ(d) = F(d)/δ = δ + ∫ sinc(td) dμ(t) (μ ≥ 0, 질량 ≤ 1).
집합에 들어간 점(앵커)을 하나 고르고, 반지름 r_i, r_j인 구면 위 두 점이 사이각 코사인 c로 모두 집합에 있을 조건부 확률을
m_ij(c) = Σ_ℓ (2ℓ+1) M_ℓ[ij] P_ℓ(c) 로 쓴다.

- 단위거리 회피: F(1) = 0, F′(1) = 0.
- Boolean 부등식: 0 ≤ m ≤ φ(r_i), φ(r_j), m ≤ φ(d(c)), m ≥ φ(r_i) + φ(r_j) − 1. 승수가 실리는 쌍은 모멘트 행렬(64차), 나머지는 Bernstein 14차로 검사.
  위 한계 검사에는 J[ℓ,i,j] = ∫ j_ℓ(r_i t) j_ℓ(r_j t) dμ(t) 변수(|J| ≤ 1)를 쓴다.
- 양의 준정부호: ℓ ≤ 112 각각에서 M_ℓ ⪰ 0 (ℓ = 0은 테두리 포함), Bessel 다리 B_ℓ(μ) − M_ℓ ⪰ 0 (반지름 1 포함, ℓ ≤ 28).
- 점 값: 지름 반대편(chord) 등식과, 고른 재기준 삼각형의 등식. ℓ > 112 부분은 띠별 오차 변수 |e_b| ≤ ρ_b(c)(s_bi + s_bj)/2로 엄밀히 처리
  (띠 113–120, 121–128, 129–160, 161–192, 193–256, 257–384, 385–512, 513–768, 769–1024, 1025–∞).
- Wong의 유한 행 (sharp.json, 원본 그대로; 각 행의 타당성은 Wong 루틴으로 다시 검사).

검증기는 승수 y_eq, y_le ≥ 0, Z ⪰ 0(정확한 유리수로 확인)에 대해 항등식
C0 + Σ G_v x_v + ∫ g dμ ≤ 0 을 공 산술로 확인하고, 모든 t > 0에서 g(t) ≥ −η 임을 구간 덮기로 확인한 뒤
δ ≤ (−C0 + Σ|G_v| B_v + η) / G_δ 를 낸다 (|φ|, |M|, |J|, s ≤ 1, |e_b| ≤ ρ_b).

## 검증

필요: Python 3, numpy, python-flint. 코어 4개에서 약 45분, 메모리 약 8GB.

```
python3 verify_v4.py cert.json
```

마지막 줄: `RESULT: ... upper density <= 0.129719262`. 실행 결과는 `verify_output.txt`.

## 파일

| 파일 | 내용 |
|---|---|
| `verify_v4.py` | 검증기 |
| `build_exact.py` | 완화 문제의 제약을 정확한 산술로 만드는 코드 (검증기와 탐색이 같이 씀) |
| `kernelcheck.py` | 구간 덮기와 Bessel 함수 상계 루틴 |
| `anchored_rows.py`, `sharp.json` | Wong의 루틴과 인증서 (원본 그대로) |
| `cert.json` | 승수 (정수/10¹⁵), K = 14, L = 112, 모멘트 행렬 64차, η = 10⁻⁵, 쌍 목록·꼬리 띠·재기준 삼각형 목록 포함 |
| `search/` | 승수를 찾은 코드 (증명에는 쓰이지 않음) |

`search/` 안: `search_v4.py` (원문제 SDP 생성, 풀이 후 승수 추출과 촘촘한 점검), `solve_cl.py` / `solve_cl2.py` (Clarabel 풀이, 2는 μ 열 압축판),
`mkcert.py` (반올림), `run22.sh` (생성 → 풀이 → 점검), `prune.py` (검사점 정리), `mksel.py` / `bstat.py` / `pstat.py` / `rrstat.py` (승수 분석),
`sel22kr7.json` (쌍 목록, 꼬리 띠, 재기준 삼각형 목록).

반지름 (22개): 1/8 147/1000 1/5 67/250 321/1000 19/50 413/1000 47/100 27/50 3/5 333/500 731/1000 4/5 417/500 9/10 49/50 521/500 117/100 6/5 13/10 7/5 3/2.
재현에는 메모리 약 14GB가 필요하고, 앞선 반복에서 쌓인 추가 검사점 파일이 있어야 같은 값이 나온다.

## 한계와 주의

- 수학자 검토 없음. 검증기는 하나다. 완화 문제의 각 제약이 타당하다는 논증은 위 요약과 코드 주석에만 있다.
- Legendre 차수 효과는 112차 근처에서 다했다 (128차 부동소수 0.13017). 반지름 추가는 하나당 약 0.00007로 작고, 메모리 16GB에 거의 꽉 찬다.
- 이 완화로 1/8 = 0.125에 닿기는 어려워 보인다.
- 시도했지만 효과가 없던 것: 유한 단위거리 그래프(최대 43점)의 독립집합 조건, 조건부 창, 두 점 고정 블록, V·Si 조건의 모멘트 행렬화.
