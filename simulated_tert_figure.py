"""가상(simulated) 실험 결과 막대그래프 생성 스크립트.
실제 실험 데이터가 아니라, 설정한 평균/표준편차로 난수를 생성한 예시입니다."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

rng = np.random.default_rng(42)   # 재현성을 위한 시드
N = 6                             # 조건당 독립 반복 수 (가정)
groups = ["Control", "Active TERT", "Catalytic-dead\nTERT"]
colors = ["#8c8c8c", "#2b6cb0", "#dd8452"]

# (panel title, y label, [mean, SD] per group) -- 모두 가정값
panels = [
    ("Telomerase activity", "Relative TRAP activity\n(Control = 1)", [(1.0, 0.12), (4.5, 0.45), (1.1, 0.14)]),
    ("Telomere length", "Relative T/S ratio\n(Control = 1)",         [(1.0, 0.05), (1.35, 0.08), (1.02, 0.05)]),
    ("Synaptic function", "PSD95/synaptophysin puncta\n(% of Control)", [(100, 8), (138, 10), (146, 11)]),
    ("Cell survival", "Viable neurons (%)",                          [(62, 4), (77, 4), (76, 5)]),
    ("Amyloid-β accumulation", "Aβ42 (% of Control)",                [(100, 9), (71, 7), (68, 8)]),
]

def stars(p):
    return "ns" if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 0.001 else "***"

def bracket(ax, x1, x2, y, h, text):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], c="k", lw=0.8)
    ax.text((x1 + x2) / 2, y + h, text, ha="center", va="bottom", fontsize=8)

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False,
                     "axes.spines.right": False, "font.size": 9})
fig, axes = plt.subplots(1, 5, figsize=(17, 3.9))

for ax, (title, ylab, params), letter in zip(axes, panels, "abcde"):
    data = [rng.normal(m, s, N) for m, s in params]
    means = [d.mean() for d in data]
    sds = [d.std(ddof=1) for d in data]
    x = np.arange(3)
    ax.bar(x, means, yerr=sds, color=colors, width=0.62, capsize=3,
           edgecolor="k", linewidth=0.8, error_kw={"lw": 0.9})
    for i, d in enumerate(data):   # 개별 데이터 점
        ax.scatter(i + rng.uniform(-0.12, 0.12, N), d, s=12, c="white",
                   edgecolors="k", linewidths=0.6, zorder=3)
    top = max(m + s for m, s in zip(means, sds))
    h = top * 0.04
    pairs = [(0, 1), (0, 2), (1, 2)]
    for k, (i, j) in enumerate(pairs):
        p = stats.ttest_ind(data[i], data[j], equal_var=False).pvalue
        bracket(ax, i, j, top * (1.06 + 0.13 * k), h, stars(p))
    ax.set_ylim(0, top * 1.58)
    ax.set_xticks(x); ax.set_xticklabels(groups, fontsize=8)
    ax.set_ylabel(ylab); ax.set_title(title, fontsize=10, fontweight="bold")
    ax.text(-0.28, 1.08, letter, transform=ax.transAxes, fontsize=13, fontweight="bold")

fig.suptitle("Simulated data (hypothetical): not experimental results", fontsize=9,
             color="firebrick", y=1.02)
fig.text(0.5, -0.06,
         "Bars: mean ± SD (n = 6 per group, open circles = individual values). "
         "Welch's t-test; ns, not significant; * P<0.05, ** P<0.01, *** P<0.001.\n"
         "All values are artificially generated to illustrate the hypothesis that catalytic-dead TERT "
         "does not raise telomerase activity or telomere length yet increases synaptic function.",
         ha="center", fontsize=8)
fig.tight_layout()
fig.savefig("/home/user/output/simulated_tert_figure.png", dpi=300, bbox_inches="tight")
