# m₁(ℝ³) ≤ 0.130512838 — 모멘트 행렬 앵커 구면 완화

주장: 단위거리를 피하는 ℝ³의 가측집합의 상밀도는 **0.130512838 이하**. 따라서 χ_m(ℝ³) ≥ 8.
상태: 기계 검증된 인증서 (검증기 1개). 수학자 검토는 받지 않음.
작성일 2026-12-23 (KST). 계산과 문서 작성에 AI Assistant를 사용함.

*English summary.* A Lagrangian (dual) certificate for a single-anchored relaxation: the conditional triple density
m_ij(c) of points on shells of radii r_i, r_j around an occupied anchor, expanded in Legendre polynomials up to degree
L = 64. The Boolean inequalities m ≤ φ(d), m ≥ 0 and (for eight pairs with r_j = 49/50) m ≤ φ(r_j) are tested against
every nonnegative polynomial of degree ≤ 64 on [−1, 1] through moment (Lukács) matrices on the pairs that carry weight,
and by degree-14 Bernstein coefficients on the others. Degrees above L are bounded by explicit band bounds on 14 bands.
Bessel bridges to the pair correlation, and K. T. Wong's finite rows (arXiv:2612.19123) are included. 21 shell radii.
`python3 verify_v4.py cert.json` checks everything in exact rational / ball arithmetic.

## 단계별 결과

| 상계 | 내용 | 검증 |
|---|---|---|
| 0.141822 | Wong, arXiv:2612.19123 Theorem 1.2 | Wong 검증기 |
| 0.141617055 | 두 인증서를 그대로 합침 (m1-r3-combined-certificate) | verify_combined.py |
| 0.135983115 | 창 없이, 반지름 21개, 14차 블록 (m1-r3-combined-v3) | verify_combined.py |
| 0.134048857 | 반지름 21개, Bernstein 차수 32, Legendre 차수 32 (m1-r3-v4) | verify_v4.py |
| 0.133034655 | 위 한계 m ≤ φ(d)를 모멘트 행렬로 검사, 차수 32 | verify_v4.py |
| 0.131628852 | 아래 한계 m ≥ 0도 모멘트 행렬, 차수 48 | verify_v4.py |
| 0.131258624 | 위·아래 한계 차수 48, 승수가 실리는 쌍만 모멘트 행렬 | verify_v4.py |
| 0.130989372 | Legendre 차수 64, 위·아래 한계 차수 64 | verify_v4.py |
| 0.130559192 | 같은 설정, 위반점 보강 후 다시 풀어 여유값 축소 | verify_v4.py |
| **0.130512838** | m ≤ φ(r_j) 8쌍 모멘트 행렬, 꼬리 띠 세분화, 다리 조건 28차까지 (이 묶음) | verify_v4.py |

## 무엇이 달라졌나 (v4 대비)

1. **모멘트 행렬 검사.** v4는 m_ij(c)에 대한 부등식을 차수 K의 Bernstein 계수로만 검사했다. 이번에는
   "∫ f(c) w(c) dc ≥ 0, 모든 w ≥ 0 (차수 ≤ D)"를 Lukács 정리에 따라 두 개의 양의 준정부호 행렬
   (가중치 P_aP_b와 (1−c²)P_aP_b의 적분)로 바꿔 넣었다. 같은 차수에서 Bernstein보다 훨씬 강하다.
2. **J 변수.** 위 한계 검사에 필요한 ∫ j_ℓ(r_i t) j_ℓ(r_j t) dμ(t)를 변수 J[ℓ,i,j]로 두고 등식으로 묶었다
   (|J| ≤ 1). Bessel 다리 행렬도 같은 J를 쓴다.
3. **쌍 고르기.** 쌍대 해에서 승수가 실리는 쌍(위 한계 64쌍, 아래 한계 107쌍, m ≤ φ(r_j) 8쌍)만 모멘트 행렬로 검사하고,
   나머지 쌍은 Bernstein 14차로 둔다. 나머지 쌍의 Bernstein 승수는 사실상 0이었다.
4. **차수 64.** Legendre 차수와 모멘트 행렬 차수를 64로 올렸다. 메모리를 맞추려고 탐색 단계에서 측도 μ가 들어가는
   조밀한 행을 저차원으로 압축하고(`search/solve_cl2.py`), 질량이 실리지 않는 검사점을 정리했다(`search/prune.py`).
   증명(검증)에는 영향이 없다.
5. **꼬리 띠 세분화.** ℓ > 64 부분의 띠를 65–72, 73–80, 81–88, 89–96, 97–112, … , 1025–∞ 14개로 나눠 띠별 상계 ρ_b(c)를 조였다.
6. **다리 조건 28차까지.** Bessel 다리 B_ℓ(μ) − M_ℓ ⪰ 0의 승수가 ℓ ≥ 27에서 0이어서 ℓ ≤ 28만 둔다.

### 완화 문제 (build_exact.py)

정규화: δ = 밀도, F(d) = 두 점이 거리 d로 모두 집합에 있을 밀도, φ(d) = F(d)/δ = δ + ∫ sinc(td) dμ(t) (μ ≥ 0, 질량 ≤ 1).
집합에 들어간 점(앵커)을 하나 고르고, 반지름 r_i, r_j인 구면 위 두 점이 사이각 코사인 c로 모두 집합에 있을 조건부 확률을
m_ij(c) = Σ_ℓ (2ℓ+1) M_ℓ[ij] P_ℓ(c) 로 쓴다.

- 단위거리 회피: F(1) = 0, F′(1) = 0.
- Boolean 부등식: 0 ≤ m ≤ φ(r_i), φ(r_j), m ≤ φ(d(c)), m ≥ φ(r_i) + φ(r_j) − 1. 모멘트 행렬(위 1–3) 또는 Bernstein 계수로 검사.
- 양의 준정부호: 각 ℓ에서 M_ℓ ⪰ 0 (ℓ = 0은 테두리 포함), Bessel 다리 B_ℓ(μ) − M_ℓ ⪰ 0 (반지름 1 포함, ℓ ≤ 28).
- 점 값: 같은 삼각형을 다른 꼭짓점에서 본 값이 같다는 등식 등. ℓ > L 부분은 띠별 오차 변수 |e_b| ≤ ρ_b(c)(s_bi + s_bj)/2로 엄밀히 처리.
- Wong의 유한 행 (sharp.json, 원본 그대로; 각 행의 타당성은 Wong 루틴으로 다시 검사).

검증기는 승수 y_eq, y_le ≥ 0, Z ⪰ 0(정확한 유리수로 확인)에 대해 항등식
C0 + Σ G_v x_v + ∫ g dμ ≤ 0 을 공 산술로 확인하고, 모든 t > 0에서 g(t) ≥ −η 임을 구간 덮기로 확인한 뒤
δ ≤ (−C0 + Σ|G_v| B_v + η) / G_δ 를 낸다 (|φ|, |M|, |J|, s ≤ 1, |e_b| ≤ ρ_b).

## 검증

필요: Python 3, numpy, python-flint. 코어 4개에서 약 40분, 메모리 약 8GB.

```
python3 verify_v4.py cert.json
```

마지막 줄: `RESULT: ... upper density <= 0.130512838`. 실행 결과는 `verify_output.txt`.

## 파일

| 파일 | 내용 |
|---|---|
| `verify_v4.py` | 검증기 (커널 구간 덮기를 작은 구간으로 나눠 4개 프로세스에 고르게 분배) |
| `build_exact.py` | 완화 문제의 제약을 정확한 산술로 만드는 코드 (검증기와 탐색이 같이 씀) |
| `kernelcheck.py` | 구간 덮기와 Bessel 함수 상계 루틴 |
| `anchored_rows.py`, `sharp.json` | Wong의 루틴과 인증서 (원본 그대로) |
| `cert.json` | 승수 (정수/10¹⁵), K = 14, L = 64, 모멘트 행렬 차수 64, η = 10⁻⁵, 쌍 목록과 꼬리 띠 포함 |
| `search/` | 승수를 찾은 코드 (증명에는 쓰이지 않음) |

`search/` 안: `search_v4.py` (원문제 SDP 생성, 풀이 후 승수 추출과 촘촘한 점검), `solve_cl.py` / `solve_cl2.py` (Clarabel 풀이, 2는 압축판),
`mkcert.py` (반올림), `loop3.sh` (생성 → 풀이 → 점검 반복), `prune.py` (검사점 정리), `mksel.py` / `bstat.py` / `pstat.py` (승수 분석),
`sel21d.json` (쌍 목록과 꼬리 띠).

재현 (메모리 약 14GB):

```
R21="1/8 147/1000 1/5 67/250 321/1000 19/50 413/1000 47/100 27/50 3/5 333/500 731/1000 4/5 417/500 9/10 49/50 521/500 117/100 6/5 13/10 7/5"
LL=64 LBB=28 SS=64 SLO=64 ST=U,Lo,Sj SEL=sel21d.json KB=14 TS=0.08 NF=300 ITS="1" SOLVER=solve_cl2.py CTOL=1e-7 STOL=1e-7 bash loop3.sh r64f $R21
python3 mkcert.py r64f.pkl cert.json 1e-5
```

추가 검사점 파일(`r64f.pkl.extra.npy`)은 앞선 반복에서 쌓인 것이라 처음부터 돌리면 반복을 몇 번 더 해야 같은 값이 나온다.

## 한계와 주의

- 수학자 검토 없음. 검증기는 하나다. 완화 문제의 각 제약이 타당하다는 논증은 위 요약과 코드 주석에만 있다.
- 이 설정의 수치 최적값은 약 0.1305로 보인다 (탐색 단계의 작은 완화를 거의 없앤 풀이도 0.130497).
- 반지름 11개 시험에서 차수 64 → 80은 0.00025 낮췄지만, 반지름 21개에서는 큰 모멘트 행렬의 내부 계산 때문에 메모리 16GB로 풀리지 않았다.
- 반지름을 더 늘리는 효과는 빠르게 줄어든다 (반지름 11개에 1.4 추가 0.00026, 1.5 추가 0.00013).
- 시도했지만 효과가 없던 것: 유한 단위거리 그래프(최대 43점, FCC·정이십면체 포함)의 독립집합 조건, 조건부 창, 두 점 고정 블록,
  V·Si 조건의 모멘트 행렬화.
