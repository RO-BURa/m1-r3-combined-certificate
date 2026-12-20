# m₁(ℝ³) ≤ 0.138556779 — 격자 창 인증서 + 다시 최적화한 앵커 구면 블록

주장: 단위거리를 피하는 ℝ³의 가측집합의 상밀도는 **0.138556779 이하**. 따라서 χ_m(ℝ³) ≥ 8.
상태: 기계 검증된 인증서 (검증기 1개 + 일부는 Wong의 원래 검증기로도 확인, 아래 참조). 수학자 검토는 받지 않음.
작성일 2026-12-19/20 (KST). 계산과 문서 작성에 AI Assistant를 사용함.

*English summary.* Same framework as m1-r3-combined-certificate (my lattice-window certificate plus K. T. Wong's
finite rows and anchored-shell block, arXiv:2612.19123), but the anchored-shell block is no longer Wong's: it is
re-optimised by a semidefinite program on top of the fixed window kernel, with 21 shell radii instead of 11, together with
the identity F′(1) = 0. Every hypothesis of Wong's Proposition 5.5 for the new block is checked in exact arithmetic by
Wong's own routines (`anchored_rows.py`). `python3 verify_combined.py combined.json` checks everything.

## 단계별 결과

| 상계 | 내용 | 검증 |
|---|---|---|
| 0.141722637 | 내 이전 저장소 (격자 창) | 이전 검증기 |
| 0.141822 | Wong, arXiv:2612.19123 Theorem 1.2 | Wong 검증기 |
| 0.141617055 | 두 인증서를 그대로 합침 (m1-r3-combined-certificate) | verify_combined.py |
| 0.139624 (= 17453/125000) | Wong 형식 그대로, 구면 블록만 SDP로 다시 풂 (반지름 11개, F′(1)=0 없이, 창 없이) | **Wong의 원래 검증기 `verify_chi8_rational.py`** |
| 0.139546567 | 위 + F′(1)=0 | verify_combined.py |
| 0.139243269 | 창 커널 + 반지름 11개 새 블록 | verify_combined.py |
| 0.138940658 | 반지름 16개 블록, 창 없이 | verify_combined.py |
| 0.138692339 | 창 커널 + 반지름 16개 블록 | verify_combined.py |
| **0.138556779** | 창 커널 + 반지름 21개 블록 | verify_combined.py (이 묶음) |

이득의 대부분은 창이 아니라 **구면 블록을 다시 최적화한 데서** 나왔다. 같은 반지름 11개, F′(1)=0 없이도
Wong 자신의 검증기가 0.139624를 통과시킨다. 반지름을 늘리면 더 내려간다(11 → 16 → 21개: 0.1392 → 0.1387 → 0.13856).
ℓ ≤ 12까지 베셀 다리를 늘리는 것과 후보 유한 행 445개 추가는 거의 효과가 없었다.

## 검증

필요: Python 3, numpy, python-flint. 약 2–3분.

```
python3 verify_combined.py combined.json
```

마지막 줄: `RESULT: ... upper density <= 0.138556779`.

## 파일

| 파일 | 내용 |
|---|---|
| `verify_combined.py` | 검증기 (m1-r3-combined-certificate와 같음) |
| `anchored_rows.py` | Wong의 행·블록 검사 루틴 (원본 그대로, CC BY 4.0) |
| `combined.json` | 가중치, β, κ, γ, 두 인증서의 SHA-256 |
| `cert_m3_twoscale.json` | 격자 창 인증서 (내 이전 저장소 m1-r3-below-one-seventh, 커밋 f5f47e2) |
| `anchored_shells.json` | Wong의 유한 행 18개(가중치 변경)와 새 구면 블록(반지름 21개). Wong 인증서와 같은 형식 |
| `search/` | 블록을 찾은 코드 (증명에는 쓰이지 않음): `shell_sdp.py` (cvxpy + Clarabel SDP), `round_block.py` (유리수 반올림 + 정확 검사), `mk_combined.py`, `mk_kernel.py`, `comps.py`, `wprof.py` |

## 새 블록을 만드는 방법

Wong의 Proposition 5.5의 자료 전부(단위 현 행렬 T, 역할과 공급, τ, Bernstein 행렬 H, V, F, X, Y, 접선 자료 b₀·z, 다리 W_ℓ)를
변수로 두고, (C1)·(C2)를 ℓ ≤ 24에서 양의 준정부호 조건으로, 24 < ℓ ≤ 1024는 대각 우세, 그 너머는 Wong과 같은 꼬리 조건으로,
(C3)를 선형 조건으로 넣는다. 고정된 창 커널 K_W(t)에 Wong의 유한 행(가중치 변수)과 블록의 반경 함수, −β sinc t − κ cos t 를 더한
커널이 주파수 격자 위에서 g 이상이 되도록 하고(절단 평면으로 격자 추가), 목표 밀도 δ*에서 Q(δ*)를 최대화한다.
결과를 10¹⁴ 분모로 반올림하고 τ, b₀, W_ℓ 에 10⁻⁶ 여유를 준 뒤 Wong의 정확 검사로 확인한다.

## 한계와 주의

- 수학자 검토 없음. 검증기는 하나다. 창 없이 F′(1)=0도 없는 0.139624 인증서만 Wong의 원래 검증기로 따로 확인했다.
- 블록의 타당성은 Wong의 Proposition 5.5와 그 검사 루틴에 기댄다. Wong의 Lean 형식화는 그의 인증서에 대한 것이고, 이 새 블록은 형식화되지 않았다.
- Wong 자신의 탐색이 0.1418에 머문 이유는 확인하지 못했다. 같은 조건(반지름 11개)에서 더 낮은 값이 정확 검사를 통과한다는 것만 확인했다.
- 몬테카를로 점검: 새 블록 부등식이 실제 단위거리 회피 집합(FCC 격자 위 반지름 0.49 공, 이웃 거리 2)에서 성립함 (여유 0.0033 ± 0.0005).

## 인용

- K. T. Wong, arXiv:2612.19123; Zenodo doi:10.5281/zenodo.24761764 (CC BY 4.0).
- RO-BURa, m1-r3-below-one-seventh, m1-r3-combined-certificate.
- F. M. de Oliveira Filho, F. Vallentin, JEMS 12 (2010); G. Ambrus et al., arXiv:2207.14179.
