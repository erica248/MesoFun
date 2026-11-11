"""Turn the SupplementalTableX_spatial_stats.R results (CSVs) into the supplemental Excel workbook.
Run from MetaG/Metagenome_Analysis after the R script (run_all.R does this):
    python3 R/SupplementalTableX_CazymeSpatialStats/SupplementalTableX_spatial_stats_xlsx.py
Writes figures/SupplementalTableX_CazymeSpatialStats/SupplementalTableX_spatial_stats.xlsx. Needs pandas and openpyxl."""
import sys
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, Border, Side
from openpyxl.formatting.rule import CellIsRule
from openpyxl.utils import get_column_letter

# read the CSVs the R script wrote
fig_dir = sys.argv[1] if len(sys.argv) > 1 else "figures/SupplementalTableX_CazymeSpatialStats"
auto   = pd.read_csv(f"{fig_dir}/spatial_autocorrelation.csv")
dbrda  = pd.read_csv(f"{fig_dir}/spatial_dbRDA.csv")
stands = pd.read_csv(f"{fig_dir}/stands.csv", dtype={"stake": str})

LABELS = {"pH": "pH", "CN_ratio": "C:N", "its_copies": "ITS copies", "its_richness": "ITS richness",
          "sap_pct": "Saprotroph rel. abundance", "am_ba": "AM basal area", "am_stems": "AM stem density"}
RESPONSES = list(dict.fromkeys(dbrda.response))  # in the order the R script ran them
FREE, STAND = "No spatial control", "Stand held constant"
FONT = "Arial"


# write a table starting at A1: bold header, number formats per column (None = text), column widths,
# and any p-value columns get bolded automatically when < 0.05
def write_table(ws, headers, rows, formats, widths, p_cols=()):
    for j, h in enumerate(headers, 1):
        c = ws.cell(row=1, column=j, value=h)
        c.font = Font(name=FONT, size=10, bold=True)
        c.border = Border(bottom=Side(style="thin", color="000000"))
        c.alignment = Alignment(horizontal="left" if formats[j - 1] is None else "center", wrap_text=True)
    for i, r in enumerate(rows, 2):
        for j, v in enumerate(r, 1):
            c = ws.cell(row=i, column=j, value=None if pd.isna(v) else v)  # blank instead of NaN
            c.font = Font(name=FONT, size=10)
            if formats[j - 1]:
                c.number_format = formats[j - 1]
                c.alignment = Alignment(horizontal="center")
    last = len(rows) + 1
    for j in p_cols:
        col = get_column_letter(j)
        ws.conditional_formatting.add(f"{col}2:{col}{last}", CellIsRule(
            operator="lessThan", formula=["0.05"], font=Font(name=FONT, bold=True)))
    for j, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(j)].width = w
    ws.row_dimensions[1].height = 30
    ws.freeze_panes = "A2"  # keep the header visible when scrolling
    return last             # last row used, so notes can go underneath


# small italic note spanning the table width
def note(ws, row, text, ncol):
    c = ws.cell(row=row, column=1, value=text)
    c.font = Font(name=FONT, size=9, italic=True)
    c.alignment = Alignment(wrap_text=True, vertical="top")
    ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=ncol)
    ws.row_dimensions[row].height = 13 * (len(text) // 110 + 1)


# look up one dbRDA number. AM stem density lives in its own model; everything else comes from the
# AM basal area (Figure 3a) model.
def db(resp, model, term, col):
    model_set = "AM stem density" if term == "am_stems" else "AM basal area"
    r = dbrda[(dbrda.predictor_set == model_set) & (dbrda.response == resp) &
              (dbrda.model == model) & (dbrda.term == term)]
    return None if len(r) != 1 or pd.isna(r[col].iloc[0]) else float(r[col].iloc[0])


# look up one autocorrelation result: (value, p)
def ac(var, stat):
    r = auto[(auto.variable == var) & (auto.statistic == stat)]
    return (float(r.value.iloc[0]), float(r.p.iloc[0])) if len(r) == 1 else (None, None)


wb = Workbook()

# ── Summary: the main numbers for each response, plus a few key-result sentences ──
ws = wb.active
ws.title = "Summary"
rows = []
for resp in RESPONSES:
    # Moran's I of the response (for composition, of PCoA axis 1), and the Mantel test (composition only)
    mi, mp = ac(resp, "Moran's I, PCoA axis 1" if "composition" in resp else "Moran's I")
    mr, mrp = ac(resp, "Mantel r (vs. geographic distance)")
    row = [resp, mi, mp, mr, mrp]
    # AM basal area and AM stem density: p and beta, without and with stand
    for term in ["am_ba", "am_stems"]:
        row += [db(resp, FREE, term, "p"), db(resp, STAND, term, "p"),
                db(resp, FREE, term, "beta_std"), db(resp, STAND, term, "beta_std")]
    # C:N: just the p-values
    row += [db(resp, FREE, "CN_ratio", "p"), db(resp, STAND, "CN_ratio", "p")]
    rows.append(row)

headers = ["Response", "Moran's I", "p", "Mantel r", "p",
           "AM basal area p (no spatial control)", "AM basal area p (stand held constant)",
           "AM basal area β (no spatial control)", "AM basal area β (stand held constant)",
           "AM stem density p (no spatial control)", "AM stem density p (stand held constant)",
           "AM stem density β (no spatial control)", "AM stem density β (stand held constant)",
           "C:N p (no spatial control)", "C:N p (stand held constant)"]
fmts = [None, "0.00", "0.000", "0.00", "0.000"] + ["0.000", "0.000", "0.00", "0.00"] * 2 + ["0.000", "0.000"]
last = write_table(ws, headers, rows, fmts, [28, 9, 8, 9, 8] + [12] * 10, p_cols=(3, 5, 6, 7, 10, 11, 14, 15))
ws.row_dimensions[1].height = 58


# one sentence per predictor: how many responses it's significant for, without and with stand
def tally(term):
    pf = [db(r, FREE, term, "p") for r in RESPONSES]
    ps = [db(r, STAND, term, "p") for r in RESPONSES]
    b = [x for x in (db(r, FREE, term, "beta_std") for r in RESPONSES) if x is not None]
    txt = (f"{LABELS[term]}: p < 0.05 for {sum(p < 0.05 for p in pf)} of {len(pf)} responses without spatial "
           f"control (p = {min(pf):.3f}–{max(pf):.3f}) and {sum(p < 0.05 for p in ps)} of {len(ps)} with stand "
           f"held constant (p = {min(ps):.3f}–{max(ps):.3f})")
    return txt + (f"; standardized β {min(b):+.2f} to {max(b):+.2f} for the CAZyme categories." if b else ".")


# the key-result sentences are built from the numbers, so they stay right if the analysis is re-run
tot    = auto[auto.type == "CAZyme total"]
mantel = auto[(auto.type == "Composition") & auto.statistic.str.startswith("Mantel")]
pred   = auto[auto.type == "Predictor"]
clumped = [f"{LABELS[v]} (I = {i:.2f}, p = {p:.3f})" for v, i, p in zip(pred.variable, pred.value, pred.p) if p < 0.05]
others_sig = dbrda[dbrda.term.isin(["pH", "its_copies", "its_richness", "sap_pct"])].p.min() < 0.05
findings = [
    "Key results",
    f"Spatial autocorrelation: {sum(tot.p < 0.05)} of {len(tot)} CAZyme categories are spatially autocorrelated "
    f"(Moran's I p = {tot.p.min():.2f}–{tot.p.max():.2f}), and composition is not either "
    f"(Mantel p = {mantel.p.min():.2f}–{mantel.p.max():.2f}). "
    f"Spatially autocorrelated predictors: {', '.join(clumped) if clumped else 'none'}.",
    tally("am_ba"),
    tally("am_stems"),
    tally("CN_ratio"),
    "Some other predictors were significant; see the dbRDA sheet." if others_sig else
    "Other predictors (pH, ITS copies, ITS richness, saprotroph relative abundance) were not significant for any "
    "response in either model.",
]
for k, text in enumerate(findings):
    c = ws.cell(row=last + 2 + k, column=1, value=text)
    c.font = Font(name=FONT, size=10, bold=(k == 0))
note(ws, last + 3 + len(findings),
     "Moran's I: for composition, PCoA axis 1. p and β for AM basal area and C:N come from the Figure 3a model; "
     "AM stem density from the parallel model with stem density in place of basal area.", 15)

# ── README: methods in plain words ────────────────────────────────────────────
ws = wb.create_sheet("README")
ws.column_dimensions["A"].width = 20
ws.column_dimensions["B"].width = 100
readme = [
    ("Questions", "1. Are CAZyme gene abundance and composition spatially autocorrelated?\n"
                  "2. Do the Figure 3a predictor effects hold after controlling for space?"),
    ("Samples", f"{len(stands)} soil metagenomes, one per stake, in {stands.stand.nunique()} stands "
                "(predefined spatial clusters of stakes)."),
    ("Responses", "Ten CAZyme categories (genes per fungal genome equivalent; Total CAZy includes every family), "
                  "and CAZyme family composition (families with ≥ 20 reads; Bray-Curtis distance) for all families "
                  "and for families annotated with a plant, fungal or bacterial origin."),
    ("Predictors", "pH, C:N, ITS copies, ITS OTU richness, saprotroph relative abundance and arbuscular "
                   "mycorrhizal (AM) tree basal area (cm² m⁻²), as in the Figure 3a models. A parallel model "
                   "uses AM stem density (stems m⁻²) in place of AM basal area (the two are correlated, r = 0.54)."),
    ("1. Autocorrelation", "Moran's I with inverse-distance weights between stakes (ape::Moran.I, two-sided): "
                           "positive values mean nearby stakes are more similar than expected; the expected value "
                           "with no spatial pattern is −1/(n−1). Computed for each CAZyme category, each predictor, "
                           "and the first two PCoA axes of composition. Composition was also tested with a Mantel "
                           "test of Bray-Curtis vs. geographic distance (9,999 permutations)."),
    ("2. Predictor effects", "Distance-based redundancy analysis (dbRDA; vegan::dbrda) of each response on the "
                             "predictors, each predictor tested after all others (9,999 permutations). Fitted "
                             "without spatial control, and with stand held constant (partial dbRDA, "
                             "Condition(stand)), so predictors are credited only with differences within stands. "
                             "For a single CAZyme category (Euclidean distance) dbRDA equals linear regression; "
                             "standardized coefficients (β) from that regression give the direction and size of "
                             "each effect."),
    ("Sheets", "Summary (main results), Autocorrelation, dbRDA, Stands."),
    ("Notes", "p < 0.05 in bold. Peptidoglycan is the only bacterial biomass substrate, so its results equal "
              "Bacterial Biomass."),
]
ws.cell(row=1, column=1, value="Supplemental Table X. Spatial autocorrelation and spatially controlled "
                               "effects on CAZyme abundance and composition").font = Font(name=FONT, size=12, bold=True)
for i, (label, text) in enumerate(readme, 3):
    a = ws.cell(row=i, column=1, value=label)
    a.font = Font(name=FONT, size=10, bold=True)
    a.alignment = Alignment(vertical="top")
    b = ws.cell(row=i, column=2, value=text)
    b.font = Font(name=FONT, size=10)
    b.alignment = Alignment(vertical="top", wrap_text=True)
    ws.row_dimensions[i].height = 14 * sum(len(part) // 95 + 1 for part in text.split("\n")) + 4  # rough fit to the text

# ── Autocorrelation: every Moran's I and Mantel result ────────────────────────
ws = wb.create_sheet("Autocorrelation")
rows = [[r.type, LABELS.get(r.variable, r.variable), r.statistic, r.value, r.expected, r.p] for r in auto.itertuples()]
last = write_table(ws, ["Type", "Variable", "Statistic", "Value", "Expected", "p"], rows,
                   [None, None, None, "0.000", "0.000", "0.000"], [14, 28, 34, 9, 9, 9], p_cols=(6,))
note(ws, last + 2, "Moran's I: inverse-distance weights, analytic two-sided p. Mantel r: Bray-Curtis vs. geographic "
                   "distance, 9,999 permutations; expected value 0.", 6)

# ── dbRDA: every predictor in every model ─────────────────────────────────────
ws = wb.create_sheet("dbRDA")
rows = [[r.predictor_set, r.response, r.model, LABELS.get(r.term, r.term), int(r.Df), r.F, r.p, r.beta_std]
        for r in dbrda.itertuples()]
last = write_table(ws, ["AM trees as", "Response", "Model", "Predictor", "Df", "F", "p", "Standardized β"], rows,
                   [None, None, None, None, "0", "0.00", "0.000", "0.00"], [16, 28, 20, 24, 6, 8, 8, 13], p_cols=(7,))
note(ws, last + 2, "Each predictor tested after all other predictors (and after stand in 'Stand held constant'), "
                   "9,999 permutations. F: strength of evidence (no direction). Standardized β: direction and size "
                   "of the effect, from the equivalent linear model, for CAZyme categories only.", 8)

# ── Stands: which stake is where ──────────────────────────────────────────────
ws = wb.create_sheet("Stands")
stand_labels = {"pine": "Pine", "oak": "Oak", "maple_oak": "Maple-oak"}
rows = [[r.stake, int(r.stand), stand_labels.get(r.stand_type, r.stand_type), r.x, r.y, r.am_ba, r.am_stems]
        for r in stands.itertuples()]
write_table(ws, ["Stake", "Stand", "Stand type", "x (m)", "y (m)", "AM basal area (cm² m⁻²)", "AM stems (m⁻²)"], rows,
            [None, "0", None, "0", "0", "0.00", "0.000"], [9, 8, 12, 8, 8, 14, 12])

out_path = f"{fig_dir}/SupplementalTableX_spatial_stats.xlsx"
wb.save(out_path)
print("saved", out_path)
