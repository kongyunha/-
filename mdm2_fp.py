"""MDM2–p53 경쟁 결합 모의 분석. 농도 단위: nM. 실측 데이터가 아님."""
import csv
from pathlib import Path

root = Path(__file__).resolve().parent
# Liu et al. (2010), Table 1. 마지막 네 값은 µM에서 nM로 환산한다.
kd = {
    "DPMI-alpha": 219, "N2A": 134, "L7F": 59.8, "DPMI-beta": 34.5,
    "W3A": 197 * 1000, "Y4A": 9.4 * 1000,
    "L7A": 108 * 1000, "L11A": 10.7 * 1000,
}
# 표지 전후의 탐침 KD와 유리·결합 상태의 형광 밝기가 각각 같다고 가정
tracer, kt = 10., 452.
low, high = 0.04, 0.24

def signal(m, dose, ki):
    # 총 MDM2 = 유리 MDM2 + 탐침 복합체 + 억제제 복합체. dose는 활성 농도이다.
    a, b = 0., m
    for _ in range(70):
        free = (a + b) / 2
        total = free + tracer*free/(kt+free) + dose*free/(ki+free)
        if total > m:
            b = free
        else:
            a = free
    assert abs(total-m) < 1e-7
    return low + (high-low)*free/(kt+free)

def block(m, dose, ki):
    # A = low, B = base. A와 B 사이의 신호 차이를 기준으로 정규화한다.
    base = signal(m, 0, ki)
    return 100*(base-signal(m, dose, ki))/(base-low)

def half(m, ki, active):
    # 신호 감소율이 50%가 되는 총 펩타이드 농도를 이분법으로 구한다.
    a, b = 0., 1e7
    for _ in range(70):
        mid = (a+b)/2
        if block(m, mid*active, ki) < 50:
            a = mid
        else:
            b = mid
    assert abs(block(m, mid*active, ki)-50) < 1e-6
    return mid



def main():
    columns = ["variant", "MDM2_nM", "active_fraction", "dose_nM",
               "anisotropy", "drop_pct", "IC50_nM", "retained_pct"]
    summary = []
    with (root / "sensor.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        for name, ki in kd.items():
            for m in (100, 450, 900):
                fresh = half(m, ki, 1.)
                for active in (1., .75, .5, .25):
                    ic = half(m, ki, active)
                    retained = 100 * fresh / ic
                    for d in (0, 100, 250, 500, 1000, 2000, 5000):
                        r = signal(m, d * active, ki)
                        pct = block(m, d * active, ki)
                        row = [name, m, active, d, round(r, 6), round(pct, 3),
                               round(ic, 3), round(retained, 3)]
                        writer.writerow(row)
                        # 본론 3에 사용한 두 조건만 별도 저장한다.
                        if (name == "DPMI-beta" and m == 450 and d == 500
                                and active in (1., .5)):
                            summary.append(row[:4] + [f"{r:.4f}", f"{pct:.2f}",
                                                      f"{ic:.2f}", f"{retained:.2f}"])
    with (root / "report_results.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        writer.writerows(summary)
    for row in summary:
        print(f"DPMI-beta {row[3]} nM | active {row[2]:.0%} | r={row[4]} | "
              f"IC50={row[6]} nM | retained={row[7]}%")


if __name__ == "__main__":
    main()
