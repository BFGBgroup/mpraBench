# 从 bench_summary_v11.tsv 生成 inst/extdata/method_map.tsv：每个分支里所有跑过的方法的 benchmark 中位数（mb_plot "map" 用）
# 零：barcode 级 null1、oligo 级 null2 的 frac_p05；检出：barcode 级 spike1、oligo 级 spike 的 tpr_fdr10 / obs_fdr10
# 分支和数据集同 make_guide_table.py
# 用法：python make_method_map.py <bench_summary_v11.tsv> <输出 tsv>
import sys, io, csv, statistics as st
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
src, out = sys.argv[1], sys.argv[2]
BC20 = ["igvf240k_k562", "mohlke_igvfds0160vpyp", "mohlke_igvfds2968fyrr", "mohlke_igvfds3985egia", "mohlke_igvfds9052wizu"]
BCLOW = ["ulirsch_k562", "won_igvfds0543fnxo"]
OL = ["abell_gm12878", "tewhey_hepg2", "tewhey_na12878", "tewhey_na19239"]
PLAN = [("oligo", OL, "null2", "spike"), ("barcode_ge20", BC20, "null1", "spike1"), ("barcode_lt20", BCLOW, "null1", "spike1")]
rows = list(csv.DictReader(open(src, encoding='utf-8'), delimiter='\t'))
idx = {}
for r in rows:
    idx[(r['data'], r['tool'], r['test'])] = r
def med(dss, tool, test, col):
    v = []
    for d in dss:
        r = idx.get((d, tool, test))
        if r is not None and r.get(col) not in (None, '', 'NA'):
            v.append(float(r[col]))
    return (round(st.median(v), 4), len(v)) if v else (None, 0)
tools = sorted({r['tool'] for r in rows})
n = 0
with open(out, 'w', encoding='utf-8', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(["branch", "method", "null_p05", "tpr", "obs_fdr", "n_sets"])
    for br, dss, t0, t1 in PLAN:
        for m in tools:
            n0, k0 = med(dss, m, t0, 'frac_p05'); tp, k1 = med(dss, m, t1, 'tpr_fdr10'); fd, k2 = med(dss, m, t1, 'obs_fdr10')
            if n0 is None or tp is None:
                continue
            w.writerow([br, m, n0, tp, '' if fd is None else fd, min(k0, k1)]); n += 1
            print(br, m, n0, tp, fd, k0, k1)
print('rows', n)
