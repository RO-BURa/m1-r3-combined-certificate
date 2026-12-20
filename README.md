# m₁(ℝ³) ≤ 0.135983115 — 14차 Bernstein 앵커 구면 블록

주장: 단위거리를 피하는 ℝ³의 가측집합의 상밀도는 **0.135983115 이하**. 따라서 χ_m(ℝ³) ≥ 8.
상태: 기계 검증된 인증서 (검증기 1개). 수학자 검토는 받지 않음.
작성일 2026-12-20 (KST). 계산과 문서 작성에 AI Assistant를 사용함.

*English summary.* Same verifier and certificate format as m1-r3-combined-certificate. The proof uses K. T. Wong's
finite rows (arXiv:2612.19123) with new weights, one anchored-shell block in the format of Wong's Proposition 5.5, and the
identity F′(1) = 0. The block has 21 shell radii and Bernstein degree 14 (Wong: 11 radii, degree 3); bridges W_ℓ are used for
1 ≤ ℓ ≤ 24. Every hypothesis of Proposition 5.5 for the new block is checked in exact arithmetic by Wong's own routines
(`anchored_rows.py`, unchanged; it accepts degree ≤ 14 and bridges ℓ ≤ 64). The lattice windows are not used here
(the windows certificate is empty). `python3 verify_combined.py combined.json` checks everything.

## 단계별 결과

| 상계 | 내용 | 검증 |
|---|---|---|
| 0.141722637 | 내 이전 저장소 (격자 창) | 이전 검증기 |
| 0.141822 | Wong, arXiv:2612.19123 Theorem 1.2 | Wong 검증기 |
| 0.141617055 | 두 인증서를 그대로 합침 (m1-r3-combined-certificate) | verify_combined.py |
| 0.138556779 | 창 커널 + 반지름 21개, 3차 블록 (m1-r3-combined-v2) | verify_combined.py |
| 0.137272715 | 창 없이, 반지름 11개, **14차** 블록 | verify_combined.py |
| 0.136415592 | 창 없이, 반지름 16개, 14차 블록 | verify_combined.py |
| **0.135983115** | 창 없이, 반지름 21개, 14차 블록 (이 묶음) | verify_combined.py |

## 무엇이 달라졌나

Wong의 블록에는 "중심점과 두 구면 점이 모두 집합에 들어갈 확률 ≤ 두 구면 점이 들어갈 확률 F(d)" 조건
(인증서의 `upper` 행렬 H)이 Bernstein 다항식으로 들어간다. 이 조건을 각도마다 정확히 거는 원문제(primal)를 따로 풀어 보니,
블록의 이득은 거의 전부 이 조건에서 나오고, 다항식 차수를 3에서 올리면 값이 크게 내려갔다
(반지름 11개, 부동소수: 차수 3 → 0.1374, 8 → 0.1356, 14 → 0.1351). 그래서 차수를 Wong 검사 루틴이 허용하는 최대치 14로 올렸다.
다른 Boolean 행렬(F, X, Y)은 원문제에서 효과가 없어 0으로 두었다.

원문제에서 시도했지만 효과가 거의 없었던 것: 두 점을 고정하는 4점 블록(두 점 거리 0.54/0.98/1.04, 이득 0.0001 남짓),
반지름 1.5~2.3의 큰 껍질, 점 11개 이하의 무작위 단위거리 배치. 창 커널은 14차에서 탐색이 불안정했고 이득도 0.0003 정도라 뺐다.

## 검증

필요: Python 3, numpy, python-flint. 약 5분.

```
python3 verify_combined.py combined.json
```

마지막 줄: `RESULT: ... upper density <= 0.135983115`. 실행 결과는 `verify_output.txt`.

## 파일

| 파일 | 내용 |
|---|---|
| `verify_combined.py` | 검증기 (m1-r3-combined-certificate와 같음) |
| `anchored_rows.py` | Wong의 행·블록 검사 루틴 (원본 그대로, CC BY 4.0) |
| `combined.json` | 가중치, β, κ, γ, 두 인증서의 SHA-256 |
| `empty_windows.json` | 빈 격자 창 인증서 (창을 쓰지 않음) |
| `anchored_shells.json` | Wong의 유한 행 18개(가중치 변경)와 새 구면 블록(반지름 21개, 14차). Wong 인증서와 같은 형식 |
| `search/` | 블록을 찾은 코드 (증명에는 쓰이지 않음). `shell_sdp2.py` (쌍대 SDP, `BDEG=14 NOFXY=1`), `round_block.py`, `mk_combined.py`, 원문제 실험 `primal3.py`(각도 격자), `primal4.py`(두 점 블록), `primal5.py`(Bernstein 차수별) |

재현: `BDEG=14 NOFXY=1 G1=0.1 G2=1 G3=5 python3 shell_sdp2.py none comps_sharp.json 0.135 out.pkl 24 <반지름 21개>`,
그다음 `round_block.py out.pkl sharp.json anchored.json 1e-6`, `mk_combined.py empty_windows.json anchored.json β κ combined.json`.
반지름: 1/8 147/1000 1/5 67/250 321/1000 19/50 413/1000 47/100 27/50 3/5 333/500 731/1000 4/5 417/500 9/10 49/50 521/500 117/100 6/5 13/10 7/5. 절단 평면 반복 3회째 해를 썼다.

## 한계와 주의

- 수학자 검토 없음. 검증기는 하나다.
- 블록의 타당성은 Wong의 Proposition 5.5와 그 검사 루틴에 기댄다. 차수 14는 루틴이 허용하는 범위지만, Wong 자신의 인증서는 차수 3이고 Lean 형식화도 그 인증서에 대한 것이다.
- 원문제 계산(부동소수, 각도마다 정확한 조건)으로 보면 반지름 21개에서 0.132 근처이고, 이 방식의 끝은 0.13 언저리로 보인다. 1/8 = 0.125에는 다른 생각이 필요하다.

## 인용

- K. T. Wong, arXiv:2612.19123; Zenodo doi:10.5281/zenodo.24761764 (CC BY 4.0).
- RO-BURa, m1-r3-below-one-seventh, m1-r3-combined-certificate.
- F. M. de Oliveira Filho, F. Vallentin, JEMS 12 (2010); G. Ambrus et al., arXiv:2207.14179.
