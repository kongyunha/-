# MDM2 결합 자료 재분석
출처
https://pmc.ncbi.nlm.nih.gov/articles/PMC3359147/table/T1/
https://doi.org/10.1002/anie.201000329

- 대상: 합성 MDM2(25–109). parent = DPMI-α, double = DPMI-β(N2A/L7F).
- 평균 KD 및 표준편차(sd), 각 n=3. 기준, 두 단일 치환, 이중 치환, 결합 약화 비교군 4개를 선택
- rank.csv: 평균 KD 오름차순과 기준 KD/후보 KD. comparison.csv: 자유에너지 가산 모형의 예상 KD, 관측 KD, 예상 대비 차이(%), 기준 대비 배수.
- 검산: W3A 197 µM = 197000 nM. 예상값 = 134 × 59.8 / 219. 

## 모의 MST 전역 피팅
Python 3.11 권장. 이 폴더에서 순서대로 실행:
```
python -m pip install -r requirements.txt
python analyze.py
python mst_fit.py
```

simulated.csv: 표적 10 nM, 리간드 0.5–5000 nM 16점, 3반복, 신호 잡음 표준편차 1, 시드 2026.
각 후보마다 KD만 공유하고 바탕 신호와 진폭은 반복별로 추정한다. recovery.csv: 입력 KD, 추정 KD, 상대오차(%), 신호 RMSE.
선정 근거: https://pubmed.ncbi.nlm.nih.gov/1614537/
