# -*- coding: utf-8 -*-
# 66 脚本：图形摘要（graphical abstract）——两轴解耦 → SM 锚 → 安全窗 → 预测矩阵
# 纯示意（schematic），不承载数据点；数据图见 main_fig*.png / fig_prediction_matrix.png
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
import numpy as np

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})

fig, axes = plt.subplots(1, 4, figsize=(13.5, 3.4))
BLUE, RED, GREY, GREEN, ORANGE = '#3B6FB6', '#C0504D', '#9AA0A6', '#4E9A51', '#E0A03C'

def box(ax, x, y, w, h, text, fc, fontsize=9, tc='white'):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.02',
                                fc=fc, ec='none'))
    ax.text(x + w/2, y + h/2, text, ha='center', va='center',
            fontsize=fontsize, color=tc, wrap=True)

def arrow(ax, x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1),
                                 arrowstyle='-|>', mutation_scale=12,
                                 color=GREY, lw=1.5))

# ---- Panel A: 两轴解耦 ----
ax = axes[0]; ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
t = np.linspace(0, 1, 100)
ax.plot(t, 0.78 - 0.55*np.sqrt(t), color=BLUE, lw=2.2)                 # M 轴
ax.plot(t, 0.10 + 0.55*t, color=RED, lw=2.2)                           # A 轴
ax.text(0.13, 0.83, 'M axis (maturation)', color=BLUE, fontsize=9.5, weight='bold')
ax.text(0.62, 0.70, 'A axis (aging drift)', color=RED, fontsize=9.5, weight='bold')
ax.text(0.70, 0.13, 'orthogonal by construction\ndistinct GO programs;\nidentity elements frozen',
        ha='center', va='bottom', fontsize=7, color=GREY)
ax.set_title('1 · Decompose', fontsize=11, weight='bold', loc='left')

# ---- Panel B: SM 锚 ----
ax = axes[1]; ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
ax.plot(t, 0.85 - 0.55*np.sqrt(t), color=BLUE, lw=2.2)
ax.plot(t[t > 0.49], 0.30 + 0.55*(t[t > 0.49] - 0.49), color=RED, lw=2.2)
ax.plot([0.495, 0.495], [0.02, 0.95], ls=':', color=GREY, lw=1)
ax.add_patch(Circle((0.495, 0.30), 0.045, fc=GREEN, ec='none', zorder=5))
ax.text(0.50, 0.16, 'SM anchor\n(sexual-maturity\nsteady state)', ha='center',
        fontsize=7.5, color=GREEN, weight='bold')
ax.text(0.06, 0.18, 'development', fontsize=7.5, color=BLUE)
ax.text(0.66, 0.88, 'aging drift', fontsize=7.5, color=RED)
ax.set_title('2 · Anchor', fontsize=11, weight='bold', loc='left')

# ---- Panel C: 安全窗（示意地图） ----
ax = axes[2]; ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
box(ax, 0.03, 0.04, 0.94, 0.62, '', '#F4F6F8')
ax.add_patch(FancyBboxPatch((0.08, 0.10), 0.36, 0.48, boxstyle='round,pad=0.02',
                            fc='#DFF0DF', ec=GREEN, lw=1.2))
ax.text(0.26, 0.51, 'SAFE WINDOW', ha='center', fontsize=8, weight='bold', color=GREEN)
ax.text(0.26, 0.38, 'OSKM pulses\n(SVZ, 7/11 types)', ha='center', fontsize=7.5, color='#2F6B32')
ax.text(0.26, 0.20, 'criterion:\nA reset ✓ + identity\ncost < 0.5 SD', ha='center', fontsize=6.5, color='#2F6B32')
ax.add_patch(Circle((0.76, 0.80), 0.055, fc=RED, ec='none'))
ax.text(0.76, 0.88, 'sustained 4F\n(identity-breaking)', ha='center', fontsize=7.5, color=RED)
ax.add_patch(Circle((0.76, 0.40), 0.055, fc=GREY, ec='none'))
ax.text(0.76, 0.26, 'OSK / mild\ninterventions\n(no reset)', ha='center', fontsize=7.5, color='#555')
ax.text(0.5, 0.005, 'A-axis shift →   /   identity cost ↑', ha='center', fontsize=7, color=GREY)
ax.set_title('3 · Judge', fontsize=11, weight='bold', loc='left')

# ---- Panel D: 预测矩阵 ----
ax = axes[3]; ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
box(ax, 0.03, 0.58, 0.94, 0.36, '', '#F4F6F8')
for i, (n, lab, c) in enumerate([(11, 'supported', GREEN), (5, 'partial', ORANGE), (5, 'falsified', RED)]):
    ax.add_patch(FancyBboxPatch((0.07 + i*0.31, 0.66), 0.24, 0.20, boxstyle='round,pad=0.02', fc=c, ec='none'))
    ax.text(0.19 + i*0.31, 0.80, str(n), ha='center', fontsize=13, weight='bold', color='white')
    ax.text(0.19 + i*0.31, 0.70, lab, ha='center', fontsize=7.5, color='white')
ax.text(0.5, 0.60, '21 pre-registered predictions, criteria frozen', ha='center', fontsize=7, color=GREY)
box(ax, 0.03, 0.08, 0.94, 0.42, '', '#F4F6F8')
ax.text(0.5, 0.42, 'Prospective cards (P18–P21, frozen in advance)', ha='center', fontsize=8, weight='bold')
for i, (lab, c) in enumerate([('GTEx human\nSUPPORTED', GREEN), ('macaque\nPARTIAL', ORANGE),
                              ('DR\nfalsified', RED), ('human MPTR\nfalsified', RED)]):
    x = 0.065 + i*0.23
    ax.add_patch(FancyBboxPatch((x, 0.16), 0.20, 0.18, boxstyle='round,pad=0.02', fc=c, ec='none'))
    ax.text(x + 0.10, 0.25, lab, ha='center', va='center', fontsize=6.5, color='white')
ax.set_title('4 · Predict — then verify', fontsize=11, weight='bold', loc='left')

# 面板间箭头（fig 坐标）
for x in (0.253, 0.502, 0.751):
    fig.add_artist(FancyArrowPatch((x - 0.012, 0.55), (x + 0.012, 0.55),
                                   arrowstyle='-|>', mutation_scale=16,
                                   color='#555', lw=2, transform=fig.transFigure))

fig.text(0.5, 0.965, 'Maturation and aging are separable axes — a two-axis framework with a quantitative safety window for partial reprogramming',
         ha='center', fontsize=10.5, weight='bold')

plt.tight_layout(rect=(0, 0, 1, 0.92))
fig.savefig('figures/graphical_abstract.png', dpi=300, bbox_inches='tight')
print('saved figures/graphical_abstract.png')
