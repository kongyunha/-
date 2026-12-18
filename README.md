# MDM2 결합 자료 재분석
첫 단계는 표준 라이브러리만 사용한다. 폴더 안에서 `python analyze.py` 실행.
입력 binding.csv는 Liu et al., Angew Chem Int Ed (2010), Table 1의 8행을 수기로 옮긴 자료다.
https://pmc.ncbi.nlm.nih.gov/articles/PMC3359147/table/T1/
https://doi.org/10.1002/anie.201000329

- 대상: 합성 MDM2(25–109). parent = DPMI-α, double = DPMI-β(N2A/L7F). 번호는 펩타이드 내 위치이며 p53 잔기 번호가 아니다.
- 평균 KD 및 표준편차(sd), 각 n=3. uM은 마이크로몰 농도(µM), nM은 나노몰 농도. 기준, 두 단일 치환, 이중 치환, 결합 약화 비교군 4개를 선택했다. 전체 변이 전수조사가 아니다.
- rank.csv: 평균 KD 오름차순과 기준 KD/후보 KD. comparison.csv: 자유에너지 가산 모형의 예상 KD, 관측 KD, 예상 대비 차이(%), 기준 대비 배수. SD는 단위만 변환하며 가설 검정에는 쓰지 않는다.
- 검산: W3A 197 µM = 197000 nM. 예상값 = 134 × 59.8 / 219. 원자료와 출력은 분리되며 재실행 시 출력 두 파일만 덮어쓴다.
- 세포 내 전달, p53 신호 회복, 임상 효과는 계산 대상이 아니다.

## 모의 MST 전역 피팅
Python 3.11 권장. 이 폴더에서 순서대로 실행:
```
python -m pip install -r requirements.txt
python analyze.py
python mst_fit.py
```
Han B. (2026) MST Global Binding Analysis Script v1.2.0
https://github.com/bghan2024/Python-fitting-script
README의 1:1 모형과 반복 통합 개념을 참고해 독립 구현. 원본 스크립트나 실제 MST 측정 자료가 아니다.
simulated.csv: 표적 10 nM, 리간드 0.5–5000 nM 16점, 3반복, 신호 잡음 표준편차 1, 시드 2026.
각 후보마다 KD만 공유하고 바탕 신호와 진폭은 반복별로 추정한다. recovery.csv: 입력 KD, 추정 KD, 상대오차(%), 신호 RMSE.
같은 식으로 생성하고 적합하므로 모형의 생물학적 타당성이나 후보 효능을 검증하지 않는다.
선정 근거: https://pubmed.ncbi.nlm.nih.gov/1614537/
