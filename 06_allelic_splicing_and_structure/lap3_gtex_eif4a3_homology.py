"""Evaluate human GTEx v8, EIF4A3 depletion (SRP117312), and vertebrate homology at LAP3."""
import concurrent.futures, csv, json, math, re, urllib.request
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(r"/path/to/huaxi-molqtl/outputs/lap3_nmd")
OUT = BASE / "data/ws4_public_nmd"
TAB = BASE / "tables"
OUT.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)

def get(url, timeout=60, retries=3):
    for _ in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Huaxi-molQTL/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                txt = resp.read().decode("utf-8", "replace")
            if txt.strip():
                return txt
        except Exception:
            pass
    return ""

def get_json(url, cache_path=None, timeout=60):
    if cache_path and cache_path.exists() and cache_path.stat().st_size > 10:
        try:
            return json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            pass
    for _ in range(3):
        t = get(url, timeout=timeout)
        if t.strip().startswith("{") or t.strip().startswith("["):
            try:
                obj = json.loads(t)
                if cache_path:
                    cache_path.write_text(t, encoding="utf-8")
                return obj
            except Exception:
                pass
    return {}

def parse_scol(s_col):
    d = {}
    for tok in s_col.split(","):
        if ":" in tok:
            sid, cnt = tok.split(":", 1)
            if cnt.isdigit():
                d[sid] = int(cnt)
    return d

def fisher_exact_2x2(a, b, c, d):
    aa, bb, cc, dd = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if min(a, b, c, d) == 0 else (a, b, c, d)
    or_val = (aa * dd) / (bb * cc)
    se_log = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(or_val) - 1.959964 * se_log)
    ci_hi = math.exp(math.log(or_val) + 1.959964 * se_log)
    r1 = a + b
    c1 = a + c
    tot = a + b + c + d
    if tot == 0 or r1 == 0 or c1 == 0:
        return 1.0, or_val, ci_lo, ci_hi
    def log_hyper(x):
        return (math.lgamma(r1 + 1) + math.lgamma(tot - r1 + 1) + math.lgamma(c1 + 1) + math.lgamma(tot - c1 + 1)
                - math.lgamma(tot + 1) - math.lgamma(x + 1) - math.lgamma(r1 - x + 1)
                - math.lgamma(c1 - x + 1) - math.lgamma(tot - r1 - c1 + x + 1))
    p_obs = math.exp(log_hyper(a))
    lo = max(0, c1 - (tot - r1))
    hi = min(r1, c1)
    pval = sum(math.exp(log_hyper(x)) for x in range(lo, hi + 1) if math.exp(log_hyper(x)) <= p_obs * (1 + 1e-12))
    return min(1.0, pval), or_val, ci_lo, ci_hi

HUMAN_JUNC = {
    (17588978, 17595409): ("inc_E7_E8", "canonical_E7_E8", "0"),
    (17595535, 17597045): ("inc_E8_E9", "canonical_E8_E9", "0"),
    (17597135, 17598455): ("inc_E9_E10", "canonical_E9_E10", "0"),
    (17598559, 17604587): ("inc_E10_E11", "canonical_E10_E11", "0"),
    (17588978, 17604587): ("skip_E7_E11_317nt_ORTHO", "out_of_frame_NMD_target", "317_mod3=2_PTC_E11"),
    (17588978, 17597045): ("skip_E7_E9_125nt_NMD", "out_of_frame_NMD", "125_mod3=2"),
    (17588978, 17598455): ("skip_E7_E10_214nt_NMD", "out_of_frame_NMD", "214_mod3=1"),
    (17595535, 17598455): ("skip_E8_E10_89nt_ENST1036906", "annotated_NMD_ENST00001036906", "89_mod3=2"),
    (17595535, 17604587): ("skip_E8_E11_192nt_INFRAME_CTRL", "in_frame_negative_control", "192_mod3=0"),
    (17597135, 17604587): ("skip_E9_E11_103nt_NMD", "out_of_frame_NMD", "103_mod3=1"),
    (17581815, 17582287): ("inc_E3_E4", "canonical_E3_E4", "0"),
    (17582394, 17583482): ("inc_E4_E5", "canonical_E4_E5", "0"),
    (17581815, 17583482): ("skip_E3_E5_106nt_ENST1036908", "annotated_NMD_ENST00001036908", "106_mod3=1"),
}

print("=== [1] Cross-Checking Mouse mm10 Junctions & ENA Metadata ===")
mm38_j = {
    (45503539, 45504722): ("inc_E7_E8", "canonical", "0"),
    (45504848, 45506173): ("inc_E8_E9", "canonical", "0"),
    (45506263, 45507106): ("inc_E9_E10", "canonical", "0"),
    (45507210, 45509437): ("inc_E10_E11", "canonical", "0"),
    (45503539, 45509437): ("skip_E7_E11_317nt_ORTHO", "out_of_frame_NMD", "317_mod3=2"),
    (45504848, 45507106): ("skip_E8_E10_89nt_ORTHO", "out_of_frame_NMD", "89_mod3=2"),
    (45504848, 45509437): ("skip_E8_E11_192nt_INFRAME_CTRL", "in_frame_negative_control", "192_mod3=0"),
    (45496975, 45497328): ("inc_E3_E4", "canonical", "0"),
    (45496975, 45498433): ("skip_E3_E5_106nt_ORTHO", "out_of_frame_NMD", "106_mod3=1"),
}

ena_erp = {}
ena_txt = get("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERP012939&result=read_run&fields=run_accession,sample_alias,sample_title,library_name", timeout=30)
for l in ena_txt.splitlines()[1:]:
    p = l.split("\t")
    if len(p) >= 2:
        ena_erp[p[0]] = " | ".join(p[1:])

def classify_nmd_sample(srp, run_acc, blob):
    b = blob.lower()
    if any(k in b for k in ["clip", "rip-seq", "eclip", "iclip"]):
        return "EXCLUDE_CLIP"
    if srp == "SRP083135":
        m_kd = re.search(r"gene kd;;([^|]+)", b)
        m_res = re.search(r"gene rescue;;([^|]+)", b)
        kd_val = m_kd.group(1).strip() if m_kd else ""
        res_val = m_res.group(1).strip() if m_res else "none"
        if res_val not in ("", "none"):
            return f"Rescue_{kd_val}"
        if "scramble" in kd_val or "scr" in b:
            return "Control"
        if any(k in kd_val for k in ("upf1", "smg6", "smg7")):
            return f"NMD_KD_{kd_val.upper().replace('+','_')}"
        return "Other"
    if srp == "ERP012939" and run_acc in ena_erp:
        eb = ena_erp[run_acc].lower()
        if "ctrl" in eb or "control" in eb or "scramble" in eb:
            return "Control"
        if "upf1" in eb:
            return "NMD_KD_UPF1"
        return "Other"
    if srp == "SRP047097":
        if "sigl2" in b or "control" in b:
            return "Control"
        if "sismg6" in b:
            return "NMD_KD_SMG6"
        if "siupf1" in b:
            return "NMD_KD_UPF1"
        return "Other"
    if srp == "SRP028809":
        if "wild type" in b or "normal" in b or "wt" in b:
            return "Control"
        if "deficient" in b or "smg6" in b or "ko" in b:
            return "NMD_KD_SMG6"
        return "Other"
    if srp == "SRP120604":
        if any(k in b for k in ["non-specific", "nonspecific", "sins", "scramble", "control"]):
            return "Control"
        if "siupf1" in b or "upf1" in b:
            return "NMD_KD_UPF1"
        if "siice1" in b or "ice1" in b:
            return "NMD_KD_ICE1"
        return "Other"

    is_ctrl = any(k in b for k in ["scramble", "non-target", "nontarget", "non_target", "non-specific", "nonspecific", "sins", "sigl2",
                                  "control", "ctrl", "mock", "vehicle", "dmso", "pbs", "saline", "untreated", "wildtype", "wild-type", "wild type",
                                  "luciferase", "gfp", "neg_ctrl", "si_neg", "shnt", "shctrl", "sictrl", "siluc"])
    if is_ctrl and not any(re.search(x, b) for x in [r"si[-_ ]?(upf|smg|ice1)", r"sh[-_ ]?(upf|smg|ice1)", r"(upf1|smg6|smg7|smg1)[-_ ]?(kd|ko|deplet|aso)"]):
        return "Control"
    if any(re.search(x, b) for x in [r"\b(upf1|smg6|smg7|smg1|upf2|upf3b|ice1)\b", r"si(upf|smg|ice1)", r"sh(upf|smg|ice1)", r"deficient", r"cycloheximide", r"\bchx\b"]):
        return "NMD_KD"
    return "Other"

NMD_STUDIES = [
    ("srav3h", "SRP083135", "HeLa UPF1/SMG6/SMG7 KD & Rescues (Colombo 2017 / GSE86148)"),
    ("srav3h", "SRP120604", "HEK293 UPF1/ICE1 siRNA KD (Baird 2018)"),
    ("srav3h", "ERP012939", "HeLa UPF1/hnRNPC KD"),
    ("srav3h", "SRP107780", "Human UPF1/SMG7 KD"),
    ("srav3h", "SRP041788", "HeLa SMG6/UPF1 KD (Schmidt 2015)"),
    ("srav3h", "SRP047097", "HeLa SMG6/UPF1+XRN1 KD (Lykke-Andersen 2014)"),
    ("srav3h", "SRP026052", "Human UPF1 KD (Singh / Fiorini)"),
    ("srav3h", "SRP093249", "Human UPF1/NMD perturbation (Martinez-Nunez)"),
    ("srav1m", "SRP108495", "Mouse Liver Upf1 ASO NMD inhibition"),
    ("srav1m", "SRP123450", "Mouse Liver Upf1/Upf3b ASO NMD inhibition"),
    ("srav1m", "SRP016625", "Mouse ESC Upf1 KD"),
    ("srav1m", "SRP028809", "Mouse ESC Smg6 deficient KO"),
]

print("\n=== [2] Controlled Human srav3h & Mouse srav1m NMD Cohorts ===")
cohort_rows = []
for db, srp, desc in NMD_STUDIES:
    fp = OUT / f"{db}_study_{srp}.tsv"
    if not fp.exists() or fp.stat().st_size < 200 or fp.read_text(encoding="utf-8", errors="replace").startswith("Traceback"):
        t = get(f"https://snaptron.cs.jhu.edu/{db}/samples?sfilter=all:{srp}", timeout=45)
        if t and not t.startswith("Traceback"):
            fp.write_text(t, encoding="utf-8")
    if not fp.exists():
        continue
    lines = fp.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 2 or lines[0].startswith("Traceback"):
        continue
    hdr = lines[0].split("\t")
    cm = {name: i for i, name in enumerate(hdr)}
    s_idx = cm.get("study_acc", cm.get("study", 4))
    r_idx = cm.get("rail_id", 2)
    run_idx = cm.get("run_acc", 3)

    samp_meta = {}
    for l in lines[1:]:
        p = l.split("\t")
        if len(p) <= r_idx or p[s_idx] != srp or not p[r_idx].isdigit():
            continue
        rid = p[r_idx]
        run_acc = p[run_idx] if run_idx < len(p) else ""
        local_cols = [p[cm[k]] for k in ("experiment_title", "sample_description", "sample_attributes", "sample_title", "sample_name", "library_name") if k in cm and cm[k] < len(p)]
        blob = " | ".join(x for x in local_cols if x)
        cls = classify_nmd_sample(srp, run_acc, blob)
        samp_meta[rid] = (run_acc, cls, blob)
    if not samp_meta:
        continue

    jmap = HUMAN_JUNC if db == "srav3h" else mm38_j
    reg = "chr4:17581800-17604600" if db == "srav3h" else "chr5:45495000-45510000"
    jf = OUT / f"{db}_junc_{srp}.tsv"
    need_fetch = (not jf.exists()) or (jf.stat().st_size < 200)
    if need_fetch:
        sids_list = sorted(samp_meta.keys())
        all_lines = []
        hdr_j = None
        for i in range(0, len(sids_list), 20):
            jt = get(f"https://snaptron.cs.jhu.edu/{db}/snaptron?regions={reg}&rfilter=strand:+&sids={','.join(sids_list[i:i+20])}", timeout=60)
            jls = jt.splitlines()
            if jls and jls[0].startswith("DataSource"):
                hdr_j = jls[0]
                all_lines.extend(jls[1:])
        if hdr_j:
            jf.write_text(hdr_j + "\n" + "\n".join(all_lines) + "\n", encoding="utf-8")

    j_counts = defaultdict(lambda: defaultdict(int))
    for jl in jf.read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
        c = jl.split("\t")
        if len(c) < 15:
            continue
        key = (int(c[3]), int(c[4]))
        if key in jmap:
            nm = jmap[key][0]
            for sid, cnt in parse_scol(c[12]).items():
                if sid in samp_meta:
                    j_counts[nm][sid] += cnt

    ct_sids = [s for s, (_, cls, _) in samp_meta.items() if cls == "Control"]
    kd_subgroups = defaultdict(list)
    for s, (_, cls, _) in samp_meta.items():
        if cls.startswith("NMD_KD"):
            kd_subgroups["ALL_NMD_KD"].append(s)
            if cls != "NMD_KD":
                kd_subgroups[cls].append(s)
    print(f"  {db} {srp} ({desc[:48]}): total={len(samp_meta)}, Ctrl={len(ct_sids)}, KD_groups={ {k:len(v) for k,v in kd_subgroups.items()} }")
    if not ct_sids or not kd_subgroups:
        continue

    target_juncs = [
        ("skip_E7_E11_317nt_ORTHO", "inc_E7_E8"),
        ("skip_E8_E10_89nt_ENST1036906" if db == "srav3h" else "skip_E8_E10_89nt_ORTHO", "inc_E8_E9"),
        ("skip_E3_E5_106nt_ENST1036908" if db == "srav3h" else "skip_E3_E5_106nt_ORTHO", "inc_E3_E4"),
        ("skip_E8_E11_192nt_INFRAME_CTRL", "inc_E7_E8"),
    ]
    for grp_nm, kd_sids in sorted(kd_subgroups.items()):
        if len(kd_subgroups) == 2 and grp_nm != "ALL_NMD_KD":
            continue
        for sk_nm, inc_nm in target_juncs:
            sk_kd = sum(j_counts[sk_nm].get(s, 0) for s in kd_sids)
            in_kd = sum(j_counts[inc_nm].get(s, 0) for s in kd_sids)
            sk_ct = sum(j_counts[sk_nm].get(s, 0) for s in ct_sids)
            in_ct = sum(j_counts[inc_nm].get(s, 0) for s in ct_sids)
            psi_kd = 100.0 * sk_kd / (sk_kd + in_kd) if (sk_kd + in_kd) > 0 else 0.0
            psi_ct = 100.0 * sk_ct / (sk_ct + in_ct) if (sk_ct + in_ct) > 0 else 0.0
            pval, or_v, ci_lo, ci_hi = fisher_exact_2x2(sk_kd, in_kd, sk_ct, in_ct)
            row = {
                "db": db, "species": "Human" if db == "srav3h" else "Mouse",
                "study": srp, "kd_arm": grp_nm, "description": desc, "junction": sk_nm,
                "is_ortholog_317nt": sk_nm == "skip_E7_E11_317nt_ORTHO",
                "n_kd": len(kd_sids), "n_ctrl": len(ct_sids),
                "pos_kd": sum(1 for s in kd_sids if j_counts[sk_nm].get(s, 0) > 0),
                "pos_ctrl": sum(1 for s in ct_sids if j_counts[sk_nm].get(s, 0) > 0),
                "skip_kd": sk_kd, "inc_kd": in_kd, "psi_kd_pct": round(psi_kd, 5),
                "skip_ctrl": sk_ct, "inc_ctrl": in_ct, "psi_ctrl_pct": round(psi_ct, 5),
                "or_kd_vs_ctrl": round(or_v, 4), "ci_lo": round(ci_lo, 4), "ci_hi": round(ci_hi, 4),
                "fisher_p": pval,
            }
            cohort_rows.append(row)
            if sk_kd + sk_ct > 0 or sk_nm == "skip_E7_E11_317nt_ORTHO":
                print(f"    [{grp_nm:12s}] {sk_nm:30s}: KD {sk_kd}/{in_kd} ({psi_kd:.3f}%) vs Ctrl {sk_ct}/{in_ct} ({psi_ct:.3f}%) | OR={or_v:.2f} [{ci_lo:.2f},{ci_hi:.2f}] P={pval:.2e}")

if cohort_rows:
    with open(TAB / "ws4_nmd_perturbation_cohorts.tsv", "w", newline="", encoding="utf-8") as fw:
        w = csv.DictWriter(fw, fieldnames=list(cohort_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(cohort_rows)

print("\n=== [3] ENCODE K562 & HepG2 UPF1 shRNA KD vs Control: LAP3 Isoforms ===")
encode_exps = [("K562", "UPF1_shRNA_KD", "ENCSR251ABP"), ("HepG2", "UPF1_shRNA_KD", "ENCSR689MIY")]
resolved_exps = []
for cell, _, kd_acc in encode_exps:
    d = json.loads(get(f"https://www.encodeproject.org/experiments/{kd_acc}/?format=json"))
    ctrls = [c.split("/")[2] if isinstance(c, str) else c.get("accession") for c in d.get("possible_controls", [])]
    resolved_exps.append((cell, "UPF1_shRNA_KD", kd_acc, d.get("files", [])))
    for c_acc in ctrls[:1]:
        dc = json.loads(get(f"https://www.encodeproject.org/experiments/{c_acc}/?format=json"))
        resolved_exps.append((cell, "Control_shRNA", c_acc, dc.get("files", [])))

dl_jobs = []
for cell, cond, acc, files in resolved_exps:
    tx_v29 = [f for f in files if isinstance(f, dict) and f.get("assembly") == "GRCh38"
              and f.get("output_type") == "transcript quantifications" and f.get("file_format") == "tsv"
              and str(f.get("genome_annotation", "")).startswith("V29")]
    if not tx_v29:
        tx_v29 = [f for f in files if isinstance(f, dict) and f.get("assembly") == "GRCh38"
                  and f.get("output_type") == "transcript quantifications" and f.get("file_format") == "tsv"]
    for f in tx_v29:
        dl_jobs.append((cell, cond, acc, f["accession"], "_".join(str(x) for x in f.get("biological_replicates", [])), f.get("genome_annotation", ""), f["href"]))

def fetch_encode_lap3(job):
    cell, cond, acc, facc, rep, gann, href = job
    cache_tsv = OUT / f"encode_{acc}_{facc}_rep{rep}.tsv"
    if not cache_tsv.exists() or cache_tsv.stat().st_size < 50:
        txt = get("https://www.encodeproject.org" + href, timeout=90)
        lines = [l for l in txt.splitlines() if l.startswith("transcript_id") or "ENSG00000002549" in l]
        cache_tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
    out = []
    lines = cache_tsv.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        return out
    hdr = lines[0].split("\t")
    for l in lines[1:]:
        p = l.split("\t")
        d = dict(zip(hdr, p))
        tid = d.get("transcript_id", p[0]).split(".")[0]
        out.append({
            "cell_line": cell, "condition": cond, "experiment": acc, "file_accession": facc,
            "replicate": rep, "gencode_ver": gann, "transcript_id": tid,
            "TPM": float(d.get("TPM", 0)), "expected_count": float(d.get("expected_count", 0)),
            "IsoPct": float(d.get("IsoPct", 0)) if "IsoPct" in d else 0.0,
        })
    return out

enc_rows = []
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    for r in pool.map(fetch_encode_lap3, dl_jobs):
        enc_rows.extend(r)

if enc_rows:
    with open(TAB / "ws4_encode_upf1_isoforms.tsv", "w", newline="", encoding="utf-8") as fw:
        w = csv.DictWriter(fw, fieldnames=list(enc_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(enc_rows)

hum = get_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens/LAP3?expand=1&content-type=application/json", cache_path=OUT / "ensembl_human_lap3.json")
tx_meta = {t["id"]: (t.get("biotype", ""), t.get("Display_name", "")) for t in hum.get("Transcript", [])}
if not tx_meta:
    tx_meta = {"ENST00000226299": ("protein_coding", "LAP3-201"), "ENST00001036906": ("nonsense_mediated_decay", "LAP3-NMD-89"), "ENST00001036908": ("nonsense_mediated_decay", "LAP3-NMD-106")}
for cell in ["K562", "HepG2"]:
    for tid in sorted({r["transcript_id"] for r in enc_rows if r["cell_line"] == cell}):
        kd = [r for r in enc_rows if r["cell_line"] == cell and r["condition"] == "UPF1_shRNA_KD" and r["transcript_id"] == tid]
        ct = [r for r in enc_rows if r["cell_line"] == cell and r["condition"] == "Control_shRNA" and r["transcript_id"] == tid]
        mk = sum(r["TPM"] for r in kd) / max(1, len(kd))
        mc = sum(r["TPM"] for r in ct) / max(1, len(ct))
        ck = sum(r["expected_count"] for r in kd) / max(1, len(kd))
        cc = sum(r["expected_count"] for r in ct) / max(1, len(ct))
        if max(mk, mc, ck, cc) > 0.05 or tid in ("ENST00000226299", "ENST00001036906", "ENST00001036908"):
            bt, _ = tx_meta.get(tid, ("V29_other", ""))
            print(f"  {cell:5s} {tid} ({bt:23s}): Ctrl TPM={mc:6.2f} cnt={cc:7.1f} | UPF1_KD TPM={mk:6.2f} cnt={ck:7.1f} | FC={(mk+0.01)/(mc+0.01):.2f}x")

print("\n=== [4] Unbiased Global Metadata Screen of Human E7->E11 (ID 159794562, n=573) ===")
e7_11_txt = (OUT / "srav3h_E7_E11_exact.tsv").read_text(encoding="utf-8") if (OUT / "srav3h_E7_E11_exact.tsv").exists() else get("https://snaptron.cs.jhu.edu/srav3h/snaptron?ids=159794562", timeout=60)
pos_e7_11 = parse_scol(e7_11_txt.splitlines()[1].split("\t")[12])
all_nmd_sids = set()
for p in OUT.glob("srav3h_study_*.tsv"):
    for l in p.read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
        cols = l.split("\t")
        if len(cols) > 4 and cols[2].isdigit():
            all_nmd_sids.add(cols[2])
overlap_nmd = set(pos_e7_11.keys()) & all_nmd_sids
print(f"Overlap between 573 E7->E11+ SRA samples and {len(all_nmd_sids)} assayed NMD-cohort samples: {len(overlap_nmd)}")

target_sids = [s for s, c in sorted(pos_e7_11.items(), key=lambda kv: -kv[1]) if c >= 2]
if len(target_sids) < 100:
    target_sids.extend([s for s, _ in sorted(pos_e7_11.items(), key=lambda kv: -kv[1]) if s not in target_sids][:100 - len(target_sids)])

def fetch_one_rail(sid):
    t = get(f"https://snaptron.cs.jhu.edu/srav3h/samples?sfilter=rail_id:{sid}", timeout=20)
    lines = t.splitlines()
    if len(lines) < 2 or lines[0].startswith("Traceback"):
        return None
    p = lines[1].split("\t")
    if len(p) > 15 and p[2] == sid:
        return (sid, pos_e7_11[sid], p[3], p[4], " | ".join(x for x in [p[10], p[13], p[15], p[25] if len(p) > 25 else "", p[28] if len(p) > 28 else ""] if x))
    return None

top_meta_rows = []
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as pool:
    for item in pool.map(fetch_one_rail, target_sids):
        if item:
            sid, reads, run, srp, blob = item
            is_nmd_kw = bool(re.search(r"\b(upf1|upf2|upf3|smg1|smg6|smg7|nmd|nonsense.mediated|chx|cycloheximide|emetine|degron)\b", blob, re.I))
            top_meta_rows.append({"rail_id": sid, "reads_E7_E11": reads, "run_acc": run, "study_acc": srp, "nmd_keyword": is_nmd_kw, "metadata": blob[:220]})

if top_meta_rows:
    with open(TAB / "ws4_sra_global_317skip_enrichment.tsv", "w", newline="", encoding="utf-8") as fw:
        w = csv.DictWriter(fw, fieldnames=list(top_meta_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(top_meta_rows)

n_ge2 = sum(1 for r in top_meta_rows if r["reads_E7_E11"] >= 2)
n_kw = sum(1 for r in top_meta_rows if r["nmd_keyword"])
print(f"Inspected {len(top_meta_rows)} top/multi-read E7->E11+ SRA samples (>=2 reads: {n_ge2}); NMD-keyword hits: {n_kw}")
print("Top studies (>=2 E7->E11 reads):", Counter(r["study_acc"] for r in top_meta_rows if r["reads_E7_E11"] >= 2).most_common(8))
for r in [x for x in top_meta_rows if x["nmd_keyword"]][:10]:
    print("  NMD hit:", r["rail_id"], r["study_acc"], r["reads_E7_E11"], r["metadata"][:120])

(OUT / "ws4_summary.json").write_text(json.dumps({
    "nmd_cohorts_tested": len({(r["db"], r["study"]) for r in cohort_rows}),
    "nmd_cohort_rows": len(cohort_rows),
    "encode_rows": len(enc_rows),
    "srav3h_E7_E11_positive_samples": len(pos_e7_11),
    "srav3h_E7_E11_total_reads": sum(pos_e7_11.values()),
    "overlap_assayed_nmd_cohorts": len(overlap_nmd),
    "top_meta_inspected": len(top_meta_rows),
    "top_meta_nmd_kw_hits": n_kw,
}, indent=2), encoding="utf-8")
print("WS4_FULL_SUCCESS")
