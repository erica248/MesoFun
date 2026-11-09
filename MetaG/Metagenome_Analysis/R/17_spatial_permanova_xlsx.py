import sys
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.formatting.rule import CellIsRule, FormulaRule
from openpyxl.utils import get_column_letter

"""Package the 17_spatial_permanova.R results into a multi-sheet Excel workbook with explanations.
Run from MetaG/Metagenome_Analysis after 17_spatial_permanova.R (run_all.R does this):
    python3 R/17_spatial_permanova_xlsx.py
Writes figures/SupplementalTableX_CazymeSpatialStats/PERMANOVA_results.xlsx. Needs pandas and openpyxl."""
fig_dir = sys.argv[1] if len(sys.argv) > 1 else "figures/SupplementalTableX_CazymeSpatialStats"
stands_csv = f"{fig_dir}/PERMANOVA_stands.csv"
out_path = f"{fig_dir}/PERMANOVA_results.xlsx"
perm = pd.read_csv(f"{fig_dir}/PERMANOVA_results.csv")
moran = pd.read_csv(f"{fig_dir}/PERMANOVA_residual_morans.csv")
stands = pd.read_csv(stands_csv, dtype={"stake": str})

RESPONSES = ["Total CAZy", "Plant Biomass", "Fungal Biomass", "Bacterial Biomass", "Cellulose",
             "Hemicellulose", "Lignin", "Chitin", "Glucans", "Peptidoglycan", "CAZyme composition"]
UNIVARIATE = RESPONSES[:-1]
PREDICTORS = ["pH", "CN_ratio", "its_copies", "its_richness", "sap_pct", "am_ba"]
PRED_LABELS = {"pH": "pH", "CN_ratio": "C:N", "its_copies": "ITS copies", "its_richness": "ITS richness",
               "sap_pct": "Saprotroph rel. abund.", "am_ba": "AM basal area", "stand": "Stand"}
MODELS = ["Unrestricted", "Stand stratum", "Stand first"]

FONT = "Arial"
HEAD_FILL = PatternFill("solid", fgColor="1F3864")
SUB_FILL = PatternFill("solid", fgColor="D9E1F2")
SIG_FILL = PatternFill("solid", fgColor="E2EFDA")
THIN = Side(style="thin", color="BFBFBF")
BOX = Border(bottom=THIN)


def val(resp, model, term, col):
    r = perm[(perm.response == resp) & (perm.model == model) & (perm.term == term)]
    return float(r[col].iloc[0]) if len(r) == 1 else None


def rng(values, fmt="{:.3f}"):
    v = [x for x in values if x is not None]
    return f"{fmt.format(min(v))}–{fmt.format(max(v))}"


# ── Numbers quoted in the text, computed from the results ─────────────────────
am = {m: [val(r, m, "am_ba", "p") for r in UNIVARIATE] for m in MODELS}
am_comp = {m: val("CAZyme composition", m, "am_ba", "p") for m in MODELS}
stand_r2 = [val(r, "Stand only", "stand", "R2") for r in UNIVARIATE]
stand_p = [val(r, "Stand only", "stand", "p") for r in UNIVARIATE]
n_sig = {m: sum(p < 0.05 for p in am[m]) for m in MODELS}
cn_unres = [val(r, "Unrestricted", "CN_ratio", "p") for r in UNIVARIATE]
cn_strat = [val(r, "Stand stratum", "CN_ratio", "p") for r in UNIVARIATE]
cn_first = [val(r, "Stand first", "CN_ratio", "p") for r in UNIVARIATE]
uni_moran = moran[(moran.residual == "model residuals")]
mi_unres = uni_moran[uni_moran.model == "Unrestricted"]
mi_first = uni_moran[uni_moran.model == "Stand first"]
comp_axes = moran[(moran.response == "CAZyme composition") & moran.residual.str.startswith("residual axis")]
mantel = moran[moran.residual.str.startswith("Mantel")].set_index("model")
glucans_first = val("Glucans", "Stand first", "am_ba", "p")
stand_sizes = stands.groupby("stand").size()
ba = stands.AM_basal_area_cm2_per_m2
ba_between = 1 - ((ba - stands.groupby("stand").AM_basal_area_cm2_per_m2.transform("mean")) ** 2).sum() / ((ba - ba.mean()) ** 2).sum()
power = pd.read_csv(f"{fig_dir}/Fig3aModels_MoransI_power.csv")
power = power[power.weights == "inverse_distance"].set_index("assumed_range_m").moran_power
strat_ns = [r for r, p in zip(UNIVARIATE, am['Stand stratum']) if p >= 0.05]
cn_sig_unres = sum(p < 0.05 for p in cn_unres)

wb = Workbook()


def style_header(ws, row, ncol, fill=HEAD_FILL, color="FFFFFF"):
    for c in range(1, ncol + 1):
        cell = ws.cell(row=row, column=c)
        cell.font = Font(name=FONT, bold=True, color=color, size=10)
        cell.fill = fill
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)


def body_font(ws):
    for row in ws.iter_rows():
        for cell in row:
            if cell.font is None or cell.font.name != FONT:
                f = cell.font
                cell.font = Font(name=FONT, size=f.size or 10, bold=f.bold, italic=f.italic, color=f.color)


def write_table(ws, start_row, headers, rows, formats, widths=None, p_cols=()):
    for j, h in enumerate(headers, 1):
        ws.cell(row=start_row, column=j, value=h)
    style_header(ws, start_row, len(headers))
    for i, r in enumerate(rows, start_row + 1):
        for j, v in enumerate(r, 1):
            c = ws.cell(row=i, column=j, value=v)
            c.font = Font(name=FONT, size=10)
            c.border = BOX
            if formats[j - 1]:
                c.number_format = formats[j - 1]
                c.alignment = Alignment(horizontal="center")
    last = start_row + len(rows)
    for j in p_cols:
        col = get_column_letter(j)
        ref = f"{col}{start_row + 1}:{col}{last}"
        ws.conditional_formatting.add(
            ref, CellIsRule(operator="lessThan", formula=["0.05"], fill=SIG_FILL, font=Font(name=FONT, bold=True)))
    if widths:
        for j, w in enumerate(widths, 1):
            ws.column_dimensions[get_column_letter(j)].width = w
    ws.freeze_panes = ws.cell(row=start_row + 1, column=2)
    return last


def note(ws, row, text, ncol=8, italic=True):
    ws.cell(row=row, column=1, value=text).font = Font(name=FONT, size=9, italic=italic, color="595959")
    ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=ncol)
    ws.cell(row=row, column=1).alignment = Alignment(wrap_text=True, vertical="top")
    ws.row_dimensions[row].height = 15 * max(1, len(text) // 150 + 1)


# ── README ────────────────────────────────────────────────────────────────────
ws = wb.active
ws.title = "README"
ws.column_dimensions["A"].width = 26
ws.column_dimensions["B"].width = 120

sections = [
    ("title", "Spatial controls for the Table 17 CAZyme models: PERMANOVA approach"),
    ("text", "Purpose", "Tests whether the associations in Table 17 (CAZyme genes per genome vs. soil, fungal and tree predictors) hold once the spatial non-independence of stakes is accounted for. The approach follows Kennedy & Thompson (03_soils_analyses.R, section 8.5): PERMANOVA with site as a stratum, PERMANOVA with site entered first, and Moran's I on model residuals."),
    ("text", "Samples", f"{len(stands)} metagenome stakes, one sample per stake."),
    ("text", "Site (= stand)", f"Stake cannot be the site, because each stake is a single sample. Site is the stand: the {len(stand_sizes)} spatial clusters of stakes (stakes within 30 m, single linkage), which match the stand numbering in data/stakes.csv exactly. Stand sizes: {', '.join(str(n) for n in stand_sizes)} stakes (one stand, stake 12-08, has a single stake). See the 'Stands' sheet."),
    ("text", "Responses", "Univariate: the 10 Table 17 CAZy categories (genes per genome from fungal reads), each analyzed with Euclidean distance, which gives the same F-test as the Table 17 linear model. Peptidoglycan is the only Bacterial Biomass substrate, so those two rows are identical. Multivariate: CAZyme family composition (genes per genome, families with ≥ 20 hits, 215 families; Bray-Curtis), as in Figure 12."),
    ("text", "Predictors", "The Table 17 M3 set: pH, C:N, ITS copies, ITS OTU richness, saprotroph relative abundance, AM basal area (cm² m⁻²)."),
    ("text", "Permutations", "9,999 per test. Predictor tests are marginal (each predictor after all others), so the order predictors are listed in does not matter."),
    ("head", "The tests"),
    ("text", "1. Stand only", "What it did: PERMANOVA of each response on stand alone (free permutations).\nHow to read it: R² is the share of variance among stands; p tests whether stands differ.\nWhat it found: " + f"stands explain {rng(stand_r2, '{:.0%}')} of variance in the CAZy categories and {val('CAZyme composition', 'Stand only', 'stand', 'R2'):.0%} of composition, but stand differences are not significant (p = {rng(stand_p, '{:.2f}')}; composition p = {val('CAZyme composition', 'Stand only', 'stand', 'p'):.2f}).\nWhat it means: there is moderate but not significant clustering of CAZyme values by stand; stand differences are not, by themselves, a strong signal."),
    ("text", "2. Unrestricted", "What it did: PERMANOVA of each response on the six predictors, free permutations, no spatial term. This is the baseline equal to Table 17.\nHow to read it: p for each predictor, after all the others.\nWhat it found: " + f"AM basal area p = {rng(am['Unrestricted'])} for the CAZy categories ({n_sig['Unrestricted']} of {len(UNIVARIATE)} below 0.05) and p = {am_comp['Unrestricted']:.3f} for composition; these match Table 17's linear-model p-values.\nWhat it means: confirms the setup reproduces Table 17."),
    ("text", "3. Stand stratum", "What it did: same model as Unrestricted, but permutations are restricted to within stands (stand as a stratum, the reference's 'full PERMANOVA').\nHow to read it: because values are only shuffled within stands, a predictor is credited only for its association with CAZymes among stakes of the same stand; differences between stands cannot produce significance.\nWhat it found: " + f"AM basal area p = {rng(am['Stand stratum'])} ({n_sig['Stand stratum']} of {len(UNIVARIATE)} below 0.05; not: {' and '.join(strat_ns)}, p = {max(am['Stand stratum']):.3f}) and p = {am_comp['Stand stratum']:.3f} for composition. C:N, below 0.05 for {cn_sig_unres} of {len(UNIVARIATE)} categories without spatial control (p = {rng(cn_unres)}), is not significant for any here (p = {rng(cn_strat)}).\nWhat it means: the AM basal area association holds among stakes within stands, so it is not produced by stand-level spatial non-independence. The C:N association comes mostly from differences between stands."),
    ("text", "4. Stand first", "What it did: stand entered as a factor before the predictors (the reference's 'partial PERMANOVA'), free permutations. Stand is tested first; each predictor is tested after stand and all other predictors.\nHow to read it: predictors are credited only with variance left after removing all differences among stands. This is the strictest test: stand uses 6 degrees of freedom, leaving 11 residual degrees of freedom.\nWhat it found: " + f"AM basal area p = {rng(am['Stand first'])} ({n_sig['Stand first']} of {len(UNIVARIATE)} below 0.05: Glucans, p = {glucans_first:.3f}) and p = {am_comp['Stand first']:.3f} for composition. C:N p = {rng(cn_first)}.\nWhat it means: once all between-stand differences are removed, the AM basal area effect weakens to marginal. AM basal area varies mostly between stands ({ba_between:.0%} of its variance), so much of its signal is removed with them. The effect is in the same direction but not independently significant."),
    ("text", "5. Residual Moran's I", f"What it did: tested residuals of the Unrestricted and Stand-first models for spatial autocorrelation (inverse-distance weights). Univariate: Moran's I on model residuals, with p from a Monte Carlo null (independent errors passed through the same model design, because fitted residuals are not independent). Composition: Moran's I on the first three axes of the model residuals (PCoA of Bray-Curtis with Cailliez correction, regressed on the predictors), and a Mantel test of residual vs. geographic distance. The reference instead used distances to site centroids (betadisper), which ignore the predictors and are undefined for a one-stake stand.\nHow to read it: a significant positive I (or Mantel r) would mean nearby stakes have more similar unexplained variation, i.e. spatial structure the model misses.\n" + f"What it found: Unrestricted, CAZy categories I = {mi_unres.moran_I.min():.2f} to {mi_unres.moran_I.max():.2f}, p ≥ {mi_unres.p.min():.2f}; Stand first, p ≥ {mi_first.p.min():.2f}. Composition residual axes p ≥ {comp_axes.p.min():.2f}; Mantel r = {mantel.loc['Unrestricted', 'mantel_r']:.2f} (p = {mantel.loc['Unrestricted', 'p']:.2f}) and {mantel.loc['Stand first', 'mantel_r']:.2f} (p = {mantel.loc['Stand first', 'p']:.2f}).\nWhat it means: no detectable residual spatial autocorrelation in any model. Caveat: with 24 stakes, power to detect weak autocorrelation is limited ({power.loc[20]:.0%}–{power.loc[60]:.0%} for ranges of 20–60 m; see Fig3aModels_MoransI_power.csv)."),
    ("head", "Overall"),
    ("text", "Conclusion", "AM basal area remains associated with CAZyme abundance and composition among stakes within stands (Stand stratum), and no residual spatial autocorrelation remains. The effect weakens to marginal significance once all between-stand differences are removed (Stand first), because AM basal area varies mostly between stands. AM basal area is robust to stand-level spatial non-independence, but not separable from stand identity."),
    ("text", "Suggested wording", "To account for spatial non-independence, we grouped stakes into seven stands (spatial clusters) and repeated each analysis as PERMANOVA (9,999 permutations; Euclidean distance for each CAZyme category, Bray-Curtis for family composition) with permutations restricted within stands, and with stand entered before the predictors. Residuals were tested for spatial autocorrelation with Moran's I (inverse-distance weights). The association between AM basal area and CAZyme abundance remained significant with permutations restricted within stands for " + f"{n_sig['Stand stratum']} of {len(UNIVARIATE)} categories (p = {rng([q for q in am['Stand stratum'] if q < 0.05], '{:.2f}')}) and for family composition (p = {am_comp['Stand stratum']:.2f}), but was weaker when stand was entered first (p = {rng(am['Stand first'] + [am_comp['Stand first']], '{:.2f}')}; below 0.05 only for {', '.join(r.lower() for r, q in zip(UNIVARIATE, am['Stand first']) if q < 0.05)})" + ", consistent with AM basal area varying largely among stands. No model showed residual spatial autocorrelation."),
    ("head", "Sheets"),
    ("text", "Key results (AM BA)", "AM basal area under every model, plus stand-only R² and residual Moran's I, one row per response."),
    ("text", "All predictors (p)", "p-value for every predictor under each model (Unrestricted / Stand stratum / Stand first)."),
    ("text", "1–4 model sheets", "Df, R², pseudo-F and p for every term in each model."),
    ("text", "5 Residual Moran", "Moran's I and Mantel results for every residual set."),
    ("text", "Stands", "Stand membership of every stake, with coordinates, stand type and AM basal area."),
    ("text", "Shading", "Green fill and bold: p < 0.05."),
    ("text", "Source", "Scripts: MetaG/Metagenome_Analysis/R/17_spatial_permanova.R and 17_spatial_permanova_xlsx.py (run from MetaG/Metagenome_Analysis). Outputs in figures/SupplementalTableX_CazymeSpatialStats/."),
]
r = 1
for s in sections:
    if s[0] == "title":
        ws.cell(row=r, column=1, value=s[1]).font = Font(name=FONT, bold=True, size=14, color="1F3864")
        r += 2
    elif s[0] == "head":
        r += 1
        ws.cell(row=r, column=1, value=s[1]).font = Font(name=FONT, bold=True, size=12, color="1F3864")
        r += 1
    else:
        a = ws.cell(row=r, column=1, value=s[1])
        a.font = Font(name=FONT, bold=True, size=10)
        a.alignment = Alignment(vertical="top", wrap_text=True)
        b = ws.cell(row=r, column=2, value=s[2])
        b.font = Font(name=FONT, size=10)
        b.alignment = Alignment(vertical="top", wrap_text=True)
        lines = sum(max(1, len(part) // 115 + 1) for part in s[2].split("\n"))
        ws.row_dimensions[r].height = 14 * lines + 4
        r += 1

# ── Key results (AM BA) ───────────────────────────────────────────────────────
ws = wb.create_sheet("Key results (AM BA)")
headers = ["Response", "Stand only R²", "Stand only p",
           "AM BA R² (marginal)", "AM BA p: Unrestricted", "AM BA p: Stand stratum",
           "AM BA R² (Stand first)", "AM BA p: Stand first",
           "Residual Moran's I: Unrestricted", "p", "Residual Moran's I: Stand first", "p"]


def first_moran(resp, model):
    m = moran[(moran.response == resp) & (moran.model == model) & moran.moran_I.notna()].iloc[0]
    return float(m.moran_I), float(m.p)


rows = []
for resp in RESPONSES:
    mu, pu = first_moran(resp, "Unrestricted")
    mf, pf = first_moran(resp, "Stand first")
    rows.append([resp, val(resp, "Stand only", "stand", "R2"), val(resp, "Stand only", "stand", "p"),
                 val(resp, "Unrestricted", "am_ba", "R2"), val(resp, "Unrestricted", "am_ba", "p"),
                 val(resp, "Stand stratum", "am_ba", "p"), val(resp, "Stand first", "am_ba", "R2"),
                 val(resp, "Stand first", "am_ba", "p"), mu, pu, mf, pf])
fmts = [None, "0.00", "0.000", "0.00", "0.000", "0.000", "0.00", "0.000", "+0.00;-0.00", "0.00", "+0.00;-0.00", "0.00"]
last = write_table(ws, 1, headers, rows, fmts, widths=[22, 11, 11, 12, 13, 13, 12, 12, 15, 8, 15, 8],
                   p_cols=(3, 5, 6, 8, 10, 12))
ws.row_dimensions[1].height = 45
note(ws, last + 2, "R² for AM basal area is its marginal share of variance (after all other predictors); in the Stand stratum model R² equals the Unrestricted value (only the permutations differ). Composition Moran's I is for the first residual axis; all axes and Mantel tests are on sheet '5 Residual Moran'. Peptidoglycan is identical to Bacterial Biomass.", ncol=12)

# ── All predictors (p) ────────────────────────────────────────────────────────
ws = wb.create_sheet("All predictors (p)")
ws.cell(row=1, column=1, value="Response")
col = 2
for pr in PREDICTORS:
    ws.cell(row=1, column=col, value=PRED_LABELS[pr])
    ws.merge_cells(start_row=1, start_column=col, end_row=1, end_column=col + 2)
    for k, m in enumerate(MODELS):
        ws.cell(row=2, column=col + k, value=m)
    col += 3
style_header(ws, 1, col - 1)
style_header(ws, 2, col - 1, fill=SUB_FILL, color="1F3864")
ws.merge_cells(start_row=1, start_column=1, end_row=2, end_column=1)
for i, resp in enumerate(RESPONSES, 3):
    ws.cell(row=i, column=1, value=resp).font = Font(name=FONT, size=10, bold=True)
    c = 2
    for pr in PREDICTORS:
        for m in MODELS:
            cell = ws.cell(row=i, column=c, value=val(resp, m, pr, "p"))
            cell.number_format = "0.000"
            cell.font = Font(name=FONT, size=10)
            cell.alignment = Alignment(horizontal="center")
            cell.border = BOX
            c += 1
last = 2 + len(RESPONSES)
ref = f"B3:{get_column_letter(col - 1)}{last}"
ws.conditional_formatting.add(ref, CellIsRule(operator="lessThan", formula=["0.05"], fill=SIG_FILL,
                                              font=Font(name=FONT, bold=True)))
ws.column_dimensions["A"].width = 22
for j in range(2, col):
    ws.column_dimensions[get_column_letter(j)].width = 11
ws.row_dimensions[2].height = 30
ws.freeze_panes = "B3"
note(ws, last + 2, "PERMANOVA p-values (9,999 permutations), each predictor marginal (after all others). Unrestricted: free permutations. Stand stratum: permutations within stands. Stand first: stand in the model before the predictors.", ncol=13)

# ── Model sheets ──────────────────────────────────────────────────────────────
model_sheets = [
    ("1 Stand only", "Stand only", "response ~ stand; free permutations. R² = share of variance among the seven stands."),
    ("2 Unrestricted", "Unrestricted", "response ~ predictors; free permutations; each predictor after all others. Equivalent to Table 17."),
    ("3 Stand stratum", "Stand stratum", "response ~ predictors; permutations restricted within stands; each predictor after all others. R² equals Unrestricted; p differs."),
    ("4 Stand first", "Stand first", "response ~ stand + predictors; free permutations. Stand row: sequential (stand first). Predictor rows: marginal (after stand and all other predictors)."),
]
for name, model, desc in model_sheets:
    ws = wb.create_sheet(name)
    sub = perm[perm.model == model].copy()
    sub["order"] = sub.response.map({r: i for i, r in enumerate(RESPONSES)})
    sub["term_order"] = sub.term.map({t: i for i, t in enumerate(["stand"] + PREDICTORS)})
    sub = sub.sort_values(["order", "term_order"])
    rows = [[r.response, PRED_LABELS.get(r.term, r.term), int(r.Df), r.R2, r.F, r.p] for r in sub.itertuples()]
    last = write_table(ws, 1, ["Response", "Term", "Df", "R²", "Pseudo-F", "p"], rows,
                       [None, None, "0", "0.000", "0.00", "0.000"], widths=[22, 22, 6, 9, 10, 9], p_cols=(6,))
    note(ws, last + 2, desc, ncol=6)

# ── Residual Moran ────────────────────────────────────────────────────────────
ws = wb.create_sheet("5 Residual Moran")
sub = moran.copy()
sub["order"] = sub.response.map({r: i for i, r in enumerate(RESPONSES)})
sub["model_order"] = sub.model.map({"Unrestricted": 0, "Stand first": 1})
sub = sub.sort_values(["model_order", "order"], kind="stable")
rows = [[r.model, r.response, r.residual,
         None if pd.isna(r.moran_I) else r.moran_I,
         None if pd.isna(r.expected) else r.expected,
         None if pd.isna(r.mantel_r) else r.mantel_r, r.p] for r in sub.itertuples()]
last = write_table(ws, 1, ["Model", "Response", "Residuals tested", "Moran's I", "Expected I (null mean)",
                           "Mantel r", "p"], rows,
                   [None, None, None, "+0.000;-0.000", "+0.000;-0.000", "+0.000;-0.000", "0.000"],
                   widths=[14, 22, 38, 11, 14, 10, 9], p_cols=(7,))
note(ws, last + 2, "Inverse-distance weights (row-standardized). Moran's I p: two-sided Monte Carlo (9,999 sets of independent errors passed through the model design). Expected I is negative because fitted residuals are constrained; it is lower for Stand first, which has more parameters. Composition residual axes: principal axes of the residuals from regressing a Euclidean embedding of Bray-Curtis (Cailliez-corrected PCoA) on the model terms. Mantel: residual distance vs. geographic distance, 9,999 permutations.", ncol=7)

# ── Stands ────────────────────────────────────────────────────────────────────
ws = wb.create_sheet("Stands")
stand_labels = {"pine": "Pine", "oak": "Oak", "maple_oak": "Maple-oak"}
rows = [[r.stake, int(r.stand), int(r.stakes_csv_stand), stand_labels.get(r.stand_type, r.stand_type),
         r.x, r.y, r.AM_basal_area_cm2_per_m2] for r in stands.itertuples()]
last = write_table(ws, 1, ["Stake", "Stand (analysis)", "Stand (data/stakes.csv)", "Stand type", "x (m)",
                           "y (m)", "AM basal area (cm² m⁻²)"], rows,
                   [None, "0", "0", None, "0", "0", "0.00"], widths=[9, 12, 14, 12, 8, 8, 14])
ws.row_dimensions[1].height = 30
note(ws, last + 2, "Analysis stands are spatial clusters (stakes within 30 m, single linkage); they match the stand numbering in data/stakes.csv one-to-one.", ncol=7)

for sheet in wb.worksheets:
    sheet.sheet_view.showGridLines = sheet.title != "README"
wb.save(out_path)
print("saved", out_path)
