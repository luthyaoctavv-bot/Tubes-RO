import math
from collections import deque

activities = {
    'A': {'pred': (),              'Tn': 4,  'a': 3.0,  'm': 4.0,  'b': 5.0,  'Cn': 18450000,  'Tc': 4,  'Cc': 18450000},
    'B': {'pred': ('A',),          'Tn': 2,  'a': 1.5,  'm': 2.0,  'b': 3.0,  'Cn': 42120000,  'Tc': 2,  'Cc': 42120000},
    'C': {'pred': ('B',),          'Tn': 10, 'a': 8.0,  'm': 10.0, 'b': 13.0, 'Cn': 51630120,  'Tc': 8,  'Cc': 78390150},
    'D': {'pred': ('B',),          'Tn': 4,  'a': 3.0,  'm': 4.0,  'b': 5.0,  'Cn': 24800000,  'Tc': 4,  'Cc': 24800000},
    'E': {'pred': ('B',),          'Tn': 5,  'a': 4.0,  'm': 5.0,  'b': 6.5,  'Cn': 29500000,  'Tc': 5,  'Cc': 29500000},
    'F': {'pred': ('C', 'D', 'E'), 'Tn': 35, 'a': 28.0, 'm': 35.0, 'b': 44.0, 'Cn': 14631624,  'Tc': 28, 'Cc': 39065341},
    'G': {'pred': ('F',),          'Tn': 10, 'a': 8.0,  'm': 10.0, 'b': 13.0, 'Cn': 148531118, 'Tc': 8,  'Cc': 206450324},
    'H': {'pred': ('F',),          'Tn': 4,  'a': 3.0,  'm': 4.0,  'b': 5.0,  'Cn': 65400000,  'Tc': 4,  'Cc': 65400000},
    'I': {'pred': ('G',),          'Tn': 11, 'a': 9.0,  'm': 11.0, 'b': 14.0, 'Cn': 33829789,  'Tc': 9,  'Cc': 61153405},
    'J': {'pred': ('H', 'I'),      'Tn': 16, 'a': 13.0, 'm': 16.0, 'b': 20.0, 'Cn': 97868125,  'Tc': 13, 'Cc': 115032102},
}

def build_graph(data):
    succ = {k: [] for k in data}
    in_deg = {k: len(v['pred']) for k, v in data.items()}
    for k, v in data.items():
        for p in v['pred']:
            succ[p].append(k)
    q = deque(k for k, d in in_deg.items() if d == 0)
    topo = []
    while q:
        u = q.popleft()
        topo.append(u)
        for v in succ[u]:
            in_deg[v] -= 1
            if in_deg[v] == 0:
                q.append(v)
    return topo, {k: tuple(v) for k, v in succ.items()}

def solve_network(data, topo, succ, durations, variances=None):
    es, ef = {}, {}
    for k in topo:
        es[k] = max((ef[p] for p in data[k]['pred']), default=0.0)
        ef[k] = es[k] + durations[k]

    t_total = max(ef.values())
    ls, lf = {}, {}
    for k in reversed(topo):
        lf[k] = min((ls[s] for s in succ[k]), default=t_total)
        ls[k] = lf[k] - durations[k]

    res, cp = {}, []
    for k in topo:
        tf = ls[k] - es[k]
        ff = min((es[s] for s in succ[k]), default=t_total) - ef[k]
        crit = abs(tf) < 1e-6
        if crit:
            cp.append(k)
        res[k] = {
            'te': durations[k],
            'var': variances[k] if variances else 0.0,
            'ES': es[k], 'EF': ef[k],
            'LS': ls[k], 'LF': lf[k],
            'TF': tf, 'FF': ff,
            'critical': crit
        }
    return res, cp, t_total

def norm_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))

topo, succ = build_graph(activities)

dur_cpm = {k: float(v['Tn']) for k, v in activities.items()}
_, cpm_cp, t_cpm = solve_network(activities, topo, succ, dur_cpm)

print("=== HASIL CPM DETERMINISTIK ===")
print(f"Lintasan Kritis : {' -> '.join(cpm_cp)}")
print(f"Durasi Normal   : {t_cpm:.0f} hari\n")

dur_pert = {k: (v['a'] + 4 * v['m'] + v['b']) / 6.0 for k, v in activities.items()}
var_pert = {k: ((v['b'] - v['a']) / 6.0) ** 2 for k, v in activities.items()}
pert_res, pert_cp, _ = solve_network(activities, topo, succ, dur_pert, var_pert)

print("=== HASIL PERT PROBABILISTIK ===")
print(f"{'Kode':<5} {'te':>6} {'Var':>6} {'ES':>6} {'EF':>6} {'LS':>6} {'LF':>6} {'TF':>6} {'Status'}")
for k in topo:
    r = pert_res[k]
    print(f"{k:<5} {r['te']:>6.2f} {r['var']:>6.2f} {r['ES']:>6.2f} {r['EF']:>6.2f} {r['LS']:>6.2f} {r['LF']:>6.2f} {r['TF']:>6.2f} {'Kritis' if r['critical'] else 'Non-Kritis'}")

mu_cp = sum(pert_res[k]['te'] for k in pert_cp)
var_cp = sum(pert_res[k]['var'] for k in pert_cp)
sd_cp = math.sqrt(var_cp)

print(f"\nEkspektasi Durasi Kritis (mu) : {mu_cp:.2f} hari")
print(f"Varians Lintasan Kritis (v)   : {var_cp:.2f}")
print(f"Simpangan Baku (sigma)        : {sd_cp:.2f} hari\n")

for td in (75, 88, 92):
    z = (td - mu_cp) / sd_cp
    print(f"Target Td = {td} hari -> Z = {z:>6.2f}, Probabilitas = {norm_cdf(z) * 100:>6.3f}%")

print("\n=== HASIL OPTIMASI CRASHING (TARGET = 75 HARI) ===")
target = 75.0
cur_dur = dur_cpm.copy()
rem_crash = {k: v['Tn'] - v['Tc'] for k, v in activities.items()}
slope = {
    k: (v['Cc'] - v['Cn']) / (v['Tn'] - v['Tc']) if v['Tn'] > v['Tc'] else float('inf')
    for k, v in activities.items()
}

added_cost = 0.0
step = 1
while True:
    res, cp, cur_t = solve_network(activities, topo, succ, cur_dur)
    if cur_t <= target:
        break
    best = min((k for k in cp if rem_crash[k] > 0), key=slope.__getitem__)
    non_cp_min = min((res[k]['TF'] for k in topo if not res[k]['critical'] and res[k]['TF'] > 0), default=float('inf'))
    cut = min(cur_t - target, rem_crash[best], non_cp_min)
    cur_dur[best] -= cut
    rem_crash[best] -= cut
    cost = slope[best] * cut
    added_cost += cost
    print(f"Iterasi {step}: Pangkas {best} (-{cut:.0f} hr) | Durasi = {cur_t - cut:.0f} hr | +Biaya = Rp {cost:,.2f}")
    step += 1

print(f"\nDurasi Akhir Proyek   : {cur_t:.0f} hari")
print(f"Tambahan Biaya Minimum: Rp {added_cost:,.2f}")