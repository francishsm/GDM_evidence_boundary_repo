# -*- coding: utf-8 -*-
"""评分权重敏感性与 Shapley 分解——纯本地复算，验证 KCNJ11 排序陷阱稳健性。"""
import itertools
import json

# E/D/S 来自稿件 Table 26/27（PMID 数、临床候选数、安全性分层，均可查表复算）
genes = {
    'KCNJ11': dict(E=0.625, D=1.000, S=1.000, external_h4=0.032),
    'MTNR1B': dict(E=0.500, D=5/15,  S=0.500, external_h4=None),
    'PAX4':   dict(E=1.000, D=0.000, S=0.000, external_h4=None),
    'NUDT5':  dict(E=2/8,   D=0.000, S=0.500, external_h4=0.931),
    'MYO5C':  dict(E=2/8,   D=0.000, S=0.500, external_h4=0.900),
}
DIMS = ('E', 'D', 'S')

def score(g, w):
    return sum(w[i] * g[DIMS[i]] for i in range(3))

# 1) 基线权重
w0 = (0.4, 0.3, 0.3)
print('=== 基线 Score (w=0.4/0.3/0.3) ===')
for name, g in genes.items():
    print(f'  {name:7s}: {score(g, w0):.4f}')

# 2) 网格扰动：wE,wD,wS ∈ {0.2,0.3,0.4,0.5}, 和为1
grid = []
for we, wd, ws in itertools.product([0.2, 0.3, 0.4, 0.5], repeat=3):
    if abs(we + wd + ws - 1.0) < 1e-9:
        grid.append((we, wd, ws))
print(f'\n=== 权重网格：{len(grid)} 组（各维 0.2–0.5，和为1）===')

# 在每组权重下 KCNJ11 是否仍排第一？NUDT5/MYO5C 相对 PAX4 是否上升？
kcnj_first = 0
kcnj_above_pax4 = 0
nudt5_beats_pax4 = 0
for w in grid:
    ranks = sorted(genes, key=lambda n: score(genes[n], w), reverse=True)
    if ranks[0] == 'KCNJ11':
        kcnj_first += 1
    if score(genes['KCNJ11'], w) > score(genes['PAX4'], w):
        kcnj_above_pax4 += 1
    if score(genes['NUDT5'], w) > score(genes['PAX4'], w):
        nudt5_beats_pax4 += 1
print(f'  KCNJ11 仍排第一: {kcnj_first}/{len(grid)}')
print(f'  KCNJ11 > PAX4: {kcnj_above_pax4}/{len(grid)}')
print(f'  NUDT5 > PAX4: {nudt5_beats_pax4}/{len(grid)} (正交证据强的靶点相对上升)')

# 3) Shapley 分解（三维度公平贡献，枚举所有排列）
def shapley(g):
    n = 3
    phi = {d: 0.0 for d in DIMS}
    perms = list(itertools.permutations(range(n)))
    for perm in perms:
        for k in perm:  # 该维度加入的顺序位置
            # 前置集合 S 与加入后 S∪{k}，用基线权重按维度占比归一化（联盟值=加权贡献）
            before = sum(w0[j] * g[DIMS[j]] for j in perm[:perm.index(k)])
            after = sum(w0[j] * g[DIMS[j]] for j in perm[:perm.index(k) + 1])
            phi[DIMS[k]] += (after - before) / len(perms)
    return phi

print('\n=== Shapley 分解（各维度对总分的公平贡献）===')
for name, g in genes.items():
    ph = shapley(g)
    print(f'  {name:7s}: E={ph["E"]:.4f} D={ph["D"]:.4f} S={ph["S"]:.4f} '
          f'(sum={sum(ph.values()):.4f}, score={score(g,w0):.4f})')

# 4) 正交证据加权变体：给有外部共定位支持的靶点一个正交加成
# 定义 orth = external_h4 (无则0)。敏感性检验：Score' = Score + 0.3*(orth - mean available orth 归一化)
# 用 simplistic: orth_gain = 0.3 * external_h4 (上限0.3)
print('\n=== 加入正交证据权重后的排序变体（Score' + "'" + ' = Score + 0.3*外部H4）===')
for name, g in genes.items():
    orth = g['external_h4'] or 0.0
    new = score(g, w0) + 0.3 * orth
    print(f'  {name:7s}: 基线 {score(g,w0):.4f} + 正交 {0.3*orth:.4f} = {new:.4f}')

out = {
    'baseline': {n: round(score(g, w0), 4) for n, g in genes.items()},
    'grid_size': len(grid),
    'kcnj11_first': kcnj_first,
    'kcnj11_above_pax4': kcnj_above_pax4,
    'nudt5_beats_pax4': nudt5_beats_pax4,
    'shapley': {n: {k: round(v, 4) for k, v in shapley(g).items()} for n, g in genes.items()},
}
with open('weight_sensitivity_results.json', 'w', encoding='utf-8') as f:
    json.dump(out, f, indent=1)
print('\nsaved weight_sensitivity_results.json')
