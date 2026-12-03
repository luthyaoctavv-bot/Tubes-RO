import math
from scipy.optimize import linprog
from scipy.stats import norm

# 1. DATA STUDI KASUS (Tabel 3.1, Tabel 3.3, & Tabel 3.3.2)
activities = {
    'A': {'desc': 'Bekisting Plat Lantai Lt. 1',   'pred': [],              'Tn': 4,  'a': 3.0,  'm': 4.0,  'b': 5.0,  'Cn': 18450000,  'Tc': 4,  'Cc': 18450000},
    'B': {'desc': 'Pengecoran Plat Lantai Lt. 1',  'pred': ['A'],           'Tn': 2,  'a': 1.5,  'm': 2.0,  'b': 3.0,  'Cn': 42120000,  'Tc': 2,  'Cc': 42120000},
    'C': {'desc': 'Bekisting Kolom Lt. 1',         'pred': ['B'],           'Tn': 10, 'a': 8.0,  'm': 10.0, 'b': 13.0, 'Cn': 51630120,  'Tc': 8,  'Cc': 78390150},
    'D': {'desc': 'Pembesian Kolom Lt. 1',         'pred': ['B'],           'Tn': 4,  'a': 3.0,  'm': 4.0,  'b': 5.0,  'Cn': 24800000,  'Tc': 4,  'Cc': 24800000},
    'E': {'desc': 'Bekisting Shear Wall SW1 Lt.1', 'pred': ['B'],           'Tn': 5,  'a': 4.0,  'm': 5.0,  'b': 6.5,  'Cn': 29500000,  'Tc': 5,  'Cc': 29500000},
    'F': {'desc': 'Bekisting Balok Lt. 2',         'pred': ['C', 'D', 'E'], 'Tn': 35, 'a': 28.0, 'm': 35.0, 'b': 44.0, 'Cn': 14631624,  'Tc': 28, 'Cc': 39065341},
    'G': {'desc': 'Bekisting Plat Lantai Lt. 2',   'pred': ['F'],           'Tn': 10, 'a': 8.0,  'm': 10.0, 'b': 13.0, 'Cn': 148531118, 'Tc': 8,  'Cc': 206450324},
    'H': {'desc': 'Pembesian Plat Lantai Lt. 2',   'pred': ['F'],           'Tn': 4,  'a': 3.0,  'm': 4.0,  'b': 5.0,  'Cn': 65400000,  'Tc': 4,  'Cc': 65400000},
    'I': {'desc': 'Bekisting Kolom Lt. 2',         'pred': ['G'],           'Tn': 11, 'a': 9.0,  'm': 11.0, 'b': 14.0, 'Cn': 33829789,  'Tc': 9,  'Cc': 61153405},
    'J': {'desc': 'Pembesian Balok Lt. 3',         'pred': ['H', 'I'],      'Tn': 16, 'a': 13.0, 'm': 16.0, 'b': 20.0, 'Cn': 97868125,  'Tc': 13, 'Cc': 115032102},
}

def run_cpm_pert(data, mode='PERT'):
    # Bangun daftar penerus (successors)
    succ = {k: [] for k in data}
    for k, v in data.items():
        for p in v['pred']:
            succ[p].append(k)

    # Hitung te dan varians
    te, var = {}, {}
    for k, v in data.items():
        if mode == 'PERT':
            te[k] = (v['a'] + 4 * v['m'] + v['b']) / 6.0
            var[k] = ((v['b'] - v['a']) / 6.0) ** 2
        else:
            te[k] = float(v['Tn'])
            var[k] = 0.0

    # Forward Pass (asumsi urutan kunci sudah topologis A -> J)
    ES, EF = {}, {}
    for k in data:
        ES[k] = max([EF[p] for p in data[k]['pred']], default=0.0)
        EF[k] = ES[k] + te[k]

    total_duration = max(EF.values())

    # Backward Pass
    LS, LF = {}, {}
    for k in reversed(list(data.keys())):
        LF[k] = min([LS[s] for s in succ[k]], default=total_duration)
        LS[k] = LF[k] - te[k]

    # Float & Lintasan Kritis
    results = {}
    critical_path = []
    for k in data:
        tf = LS[k] - ES[k]
        ff = min([ES[s] for s in succ[k]], default=total_duration) - EF[k]
        is_critical = abs(tf) < 1e-6
        if is_critical:
            critical_path.append(k)
        results[k] = {
            'te': te[k], 'var': var[k],
            'ES': ES[k], 'EF': EF[k],
            'LS': LS[k], 'LF': LF[k],
            'TF': tf,    'FF': ff,
            'critical': is_critical
        }

    return results, critical_path, total_duration

# --- EKSEKUSI CPM DETERMINISTIK ---
cpm_res, cpm_cp, t_cpm = run_cpm_pert(activities, mode='CPM')
print("=== HASIL CPM DETERMINISTIK ===")
print(f"Lintasan Kritis : {' -> '.join(cpm_cp)}")
print(f"Durasi Normal   : {t_cpm:.0f} hari\n")

# --- EKSEKUSI PERT PROBABILISTIK ---
pert_res, pert_cp, t_pert = run_cpm_pert(activities, mode='PERT')
print("=== HASIL PERT PROBABILISTIK ===")
print(f"{'Kode':<5} {'te':>6} {'Var':>6} {'ES':>6} {'EF':>6} {'LS':>6} {'LF':>6} {'TF':>6} {'Status'}")
for k, r in pert_res.items():
    status = "Kritis" if r['critical'] else "Non-Kritis"
    print(f"{k:<5} {r['te']:>6.2f} {r['var']:>6.2f} {r['ES']:>6.2f} {r['EF']:>6.2f} {r['LS']:>6.2f} {r['LF']:>6.2f} {r['TF']:>6.2f} {status}")

mu_cp = sum(pert_res[k]['te'] for k in pert_cp)
var_cp = sum(pert_res[k]['var'] for k in pert_cp)
sd_cp = math.sqrt(var_cp)

print(f"\nEkspektasi Durasi Kritis (mu) : {mu_cp:.2f} hari")
print(f"Varians Lintasan Kritis (v)   : {var_cp:.2f}")
print(f"Simpangan Baku (sigma)        : {sd_cp:.2f} hari\n")

# Evaluasi Probabilitas Target (Td)
for td in [75, 88, 92]:
    z = (td - mu_cp) / sd_cp
    prob = norm.cdf(z) * 100
    print(f"Target Td = {td} hari -> Z = {z:>6.2f}, Probabilitas = {prob:>6.3f}%")

# --- OPTIMASI CRASHING (LINEAR PROGRAMMING, TARGET = 75 HARI) ---
# Variabel keputusan:
# 0..9  : x1..x10 (waktu kejadian simpul AOA 1..10)
# 10..14: yC, yF, yG, yI, yJ (reduksi durasi aktivitas kandidat percepatan)
c_obj = [0]*10 + [
    (78390150 - 51630120) / (10 - 8),    # CS_C = 13,380,015
    (39065341 - 14631624) / (35 - 28),   # CS_F = 3,490,531
    (206450324 - 148531118) / (10 - 8),  # CS_G = 28,959,603
    (61153405 - 33829789) / (11 - 9),    # CS_I = 13,661,808
    (115032102 - 97868125) / (16 - 13)   # CS_J = 5,721,325.67
]

# Kendala pertidaksamaan A_ub * x <= b_ub (dikalikan -1 untuk >=)
A_ub, b_ub = [], []
def add_ge(coeffs, rhs):
    row = [0.0]*15
    for idx, val in coeffs.items():
        row[idx] = -val
    A_ub.append(row)
    b_ub.append(-rhs)

# Kendala jaringan AOA (Persamaan 3.8 - 3.11)
add_ge({1: 1, 0: -1}, 4)          # x2 - x1 >= 4 (A)
add_ge({2: 1, 1: -1}, 2)          # x3 - x2 >= 2 (B)
add_ge({3: 1, 2: -1, 10: 1}, 10)  # x4 - x3 + yC >= 10 (C)
add_ge({4: 1, 2: -1}, 4)          # x5 - x3 >= 4 (D)
add_ge({5: 1, 2: -1}, 5)          # x6 - x3 >= 5 (E)
add_ge({4: 1, 5: -1}, 0)          # x5 - x6 >= 0 (Dummy 2)
add_ge({3: 1, 4: -1}, 0)          # x4 - x5 >= 0 (Dummy 1)
add_ge({6: 1, 3: -1, 11: 1}, 35)  # x7 - x4 + yF >= 35 (F)
add_ge({7: 1, 6: -1, 12: 1}, 10)  # x8 - x7 + yG >= 10 (G)
add_ge({8: 1, 6: -1}, 4)          # x9 - x7 >= 4 (H)
add_ge({8: 1, 7: -1, 13: 1}, 11)  # x9 - x8 + yI >= 11 (I)
add_ge({9: 1, 8: -1, 14: 1}, 16)  # x10 - x9 + yJ >= 16 (J)

# Batas waktu target x10 <= 75
row_deadline = [0.0]*15
row_deadline[9] = 1.0
A_ub.append(row_deadline)
b_ub.append(75.0)

bounds = [(0, 0)] + [(0, None)]*9 + [(0, 2), (0, 7), (0, 2), (0, 2), (0, 3)]
lp_res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method='highs')

print("\n=== HASIL OPTIMASI CRASHING (LP) ===")
print(f"Status Optimasi       : {lp_res.message}")
print(f"Tambahan Biaya Minimum: Rp {lp_res.fun:,.2f}")
for name, val in zip(['yC', 'yF', 'yG', 'yI', 'yJ'], lp_res.x[10:]):
    print(f"Reduksi {name}            : {val:.2f} hari")