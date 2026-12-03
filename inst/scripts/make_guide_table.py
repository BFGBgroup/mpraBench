# 从 bench_summary_v11.tsv 生成 inst/extdata/guide_table.tsv（Fig. 6f 各分支的中位数）
# 零：barcode 级 null1、oligo 级 null2 的 frac_p05；检出：barcode 级 spike1、oligo 级 spike 的 tpr_fdr10 / obs_fdr10
# 用法：python make_guide_table.py <bench_summary_v11.tsv> <输出 tsv>
import sys, io, csv, statistics as st
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
src, out = sys.argv[1], sys.argv[2]
BC20 = ["igvf240k_k562", "mohlke_igvfds0160vpyp", "mohlke_igvfds2968fyrr", "mohlke_igvfds3985egia", "mohlke_igvfds9052wizu"]
BCLOW = ["ulirsch_k562", "won_igvfds0543fnxo"]
OL = ["abell_gm12878", "tewhey_hepg2", "tewhey_na12878", "tewhey_na19239"]
rows = list(csv.DictReader(open(src, encoding='utf-8'), delimiter='\t'))
def val(ds, tool, test, col):
    for r in rows:
        if r['data'] == ds and r['tool'] == tool and r['test'] == test and r[col] not in ('', 'NA'):
            return float(r[col])
    return None
def med(dss, tool, test, col):
    v = [x for x in (val(d, tool, test, col) for d in dss) if x is not None]
    return (round(st.median(v), 3), len(v)) if v else (None, 0)
# 分支 → (方法, 角色)；角色 primary / alternative / avoid
PLAN = [
    ("oligo", OL, "null2", "spike", [("mpralm", "primary"), ("limma_unw", "alternative"), ("MPRAmodel", "avoid"), ("atMPRA_MW", "avoid")]),
    ("barcode_ge20", BC20, "null1", "spike1", [("lmm", "primary"), ("lm_empirical", "alternative")]),
    ("barcode_lt20", BCLOW, "null1", "spike1", [("atMPRAall_MW", "primary"), ("atMPRAall_Adaptive", "alternative")]),
]
tools = sorted({r['tool'] for r in rows})
print("tools with MW:", [t for t in tools if 'MW' in t])
with open(out, 'w', encoding='utf-8', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(["branch", "method", "role", "null_p05", "tpr", "obs_fdr", "n_sets", "datasets"])
    for br, dss, t0, t1, ms in PLAN:
        for m, role in ms:
            n0, k0 = med(dss, m, t0, 'frac_p05'); tp, k1 = med(dss, m, t1, 'tpr_fdr10'); fd, k2 = med(dss, m, t1, 'obs_fdr10')
            w.writerow([br, m, role, n0, tp, fd, k0, ",".join(dss)])
            print(br, m, role, n0, tp, fd, k0, k1, k2)
    # oligo 级只有 2 个重复：mpralm / limma 跑不了；数字取补充图 S9 的重复梯度（Tewhey HepG2、NA12878 各 5 次抽样的中位）
    if len(sys.argv) > 3:
        g = [r for r in csv.DictReader(open(sys.argv[3], encoding='utf-8'), delimiter='\t') if r['grad'] == 'reps' and r['level'] == '2']
        for m, role in [("MPRAnalyze_full", "primary")]:
            r = next(x for x in g if x['tool'] == m)
            row = ["oligo_2rep", m, role, round(float(r['p05']), 3), round(float(r['tpr']), 3), round(float(r['ofdr']), 3), 2, "tewhey_hepg2,tewhey_na12878"]
            w.writerow(row); print(*row)
