# Build the supplement figure and statistics review page (claude.ai artifact) for #75 / PR #76.
# Reads the current figures and the supplement drafts, writes ~/ir_cube_checks/figure_review/{data.json,img/}.
#   python3 analysis/hut_model/figure_review/build.py <docs dir> (default: the greta worktree's doc/)
import hashlib, json, os, re, shutil, sys
HOME = os.path.expanduser("~")
DOC = sys.argv[1] if len(sys.argv) > 1 else f"{HOME}/Dropbox/github/ir_cube_nashcomp/doc"   # greta branch docs + the Nash figure caption
G = f"{HOME}/ir_cube_checks/hut_model_greta"     # greta fits: hut-model figures
S = f"{HOME}/ir_cube_checks/hut_model_final"     # Stan fit, 60% use: Fig. 5 and simulation figures (rerun pending)
OUT = f"{HOME}/ir_cube_checks/figure_review"
docs = {n: open(f"{DOC}/{n}").read() for n in ["supp_hut_model_figures.md", "supp_k_form_comparison.md",
        "supp_epi_impact_methods_captions.md", "supp_net_simulation_draft.md", "supp_hut_trial_model.md"]}
GRETA = "greta final fit"
STAN = "Stan final fit; simulations at 60% use, rnm 0.619 (final rerun pending)"
pp = ["bioassay_model", "mortality_baseline_and_error", "exposure_and_products", "pyrethroid_curve_and_decay",
      "net_types", "resistance_scaling", "feeding", "entering"]
cp = ["arm", "against_control", "between_nets", "aged_vs_new", "counts_left_out"]
figs = ([("hut", f"{G}/figures/{n}_final.png", f"{n}_final.png", n, GRETA) for n in ["fit", "popdev", "resistance", "age"]] +
        [("hut", f"{G}/figures/{n}.png", n.replace("_final", "") , "net_composition_final" if n.startswith("net_composition_final") else "net_composition_age_final", GRETA)
         for n in ["net_composition_final", "net_composition_age_final"]] +
        [("hut", f"{G}/figures/net_composition_vs_nash_final.png", "net_composition_vs_nash_final.png", "net_composition_vs_nash", GRETA)] +
        [("hut", f"{G}/figures/prior_post_{g}_final.png", "prior_post_\\<group\\>_final.png", f"prior_post_{g}", GRETA) for g in pp] +
        [("hut", f"{G}/figures/check_panel_{n}_final.png", f"check_panel_{n}_final.png", f"check_panel_{n}", GRETA) for n in ["primary", "grid", "all"]] +
        [("hut", f"{G}/figures/check_panel_{f}_final.png", "check_panel_\\<family\\>_final.png", f"check_panel_{f}", GRETA) for f in cp] +
        [("hut", f"{G}/figures/kform_panels.png", "kform_panels.png", "kform_panels", "greta k-form fits")] +
        [("epi", f"{S}/fig5/figures/epi_impact.png", "figures/epi_impact.png", "epi_impact", STAN),
         ("epi", f"{S}/fig5/figures/epi_impact_pinned.png", "figures/epi_impact_pinned.png", "epi_impact_pinned", STAN),
         ("epi", f"{S}/fig5/tornado.png", "tornado.png", "tornado", STAN),
         ("epi", f"{S}/fig5/curves_east.png", "curves_east.png", "curves_east", STAN),
         ("epi", f"{S}/fig5/curves_west.png", "curves_west.png", "curves_west", STAN),
         ("epi", f"{S}/sim/emulator_validation.png", "emulator_validation.png", "emulator_validation", "simulations at 60% use, rnm 0.619 (final rerun pending)")])

def caption(key):
    # a bold caption paragraph naming the file, or the section under a heading naming it
    for name, text in docs.items():
        for para in re.split(r"\n\s*\n", text):
            head = para.strip().split("\n")[0]
            if head.startswith("**") and key in head[:160]:
                return name, para.strip()
        m = re.search(r"^(#+) [^\n]*" + re.escape(key) + r"[^\n]*\n(.*?)(?=^#{1,%d} |\Z)" % 3, text, re.S | re.M)
        if m:
            return name, m.group(2).strip()
    return None, "No caption in the drafts."

shutil.rmtree(OUT, ignore_errors=True); os.makedirs(f"{OUT}/img")
shutil.copy(os.path.join(os.path.dirname(os.path.abspath(__file__)), "index.html"), OUT)   # the page
items = []
for sup, path, key, fid, source in figs:
    if not os.path.exists(path):
        print("missing", path); continue
    data = open(path, "rb").read()
    shutil.copy(path, f"{OUT}/img/{fid}.png")
    doc, cap = caption(key)
    items.append(dict(id="fig-" + fid, kind="figure", supp=sup, title=os.path.basename(path), img=f"img/{fid}.png",
                      caption=cap, doc=doc, source=source, rev=hashlib.sha256(data).hexdigest()[:10]))

# statistics: each numeric block of the sections that report results
sections = [("epi", "supp_epi_impact_methods_captions.md", "Numbers for the text", STAN),
            ("hut", "supp_hut_trial_model.md", "Fitting", GRETA),
            ("hut", "supp_hut_trial_model.md", "Model checks", "Stan final fit (greta: 0/51 familywise, 1/51 at calibrated 0.05, 8/355)"),
            ("hut", "supp_k_form_comparison.md", "Comparison", "greta k-form fits"),
            ("epi", "supp_net_simulation_draft.md", "Net distribution and use", "PMI durability-monitoring cohorts"),
            ("epi", "supp_net_simulation_draft.md", "Net retention", "PMI durability-monitoring cohorts"),
            ("epi", "supp_net_simulation_draft.md", "Emulator", "simulations at 60% use, rnm 0.619 (final rerun pending)"),
            ("epi", "supp_net_simulation_draft.md", "Effectiveness curves", STAN)]
for sup, name, sec, source in sections:
    m = re.search(r"^(#+) " + re.escape(sec) + r"\s*\n(.*?)(?=^#{1,%d} |\Z)", docs[name], re.S | re.M)
    if not m:
        print("no section", name, sec); continue
    level = len(m.group(1))
    body = re.split(r"^#{1,%d} " % level, m.group(2), flags=re.M)[0]
    for i, block in enumerate(b.strip() for b in re.split(r"\n\s*\n", body)):
        if not re.search(r"\d", block) or block.startswith("$$") or block.startswith("From `"):
            continue
        if block.startswith("- ") and items and items[-1]["kind"] == "stat" and items[-1]["text"].startswith("|") \
                and items[-1]["title"] == sec:   # a table's legend joins its table
            items[-1]["text"] += "\n\n" + block
            items[-1]["rev"] = hashlib.sha256(items[-1]["text"].encode()).hexdigest()[:10]
            continue
        items.append(dict(id=f"stat-{name.split('.')[0]}-{re.sub('[^a-z]+', '-', sec.lower()).strip('-')}-{i}", kind="stat", supp=sup,
                          title=sec, doc=name, text=block, source=source, rev=hashlib.sha256(block.encode()).hexdigest()[:10]))
json.dump(items, open(f"{OUT}/data.json", "w"), indent=0, ensure_ascii=False)
print(len([i for i in items if i["kind"] == "figure"]), "figures;", len([i for i in items if i["kind"] == "stat"]), "statistics blocks")
