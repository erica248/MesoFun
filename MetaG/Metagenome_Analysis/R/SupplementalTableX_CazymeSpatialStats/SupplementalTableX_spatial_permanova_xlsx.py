import sys
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, Border, Side
from openpyxl.formatting.rule import CellIsRule
from openpyxl.utils import get_column_letter

"""Package the SupplementalTableX_spatial_permanova.R results into a supplemental Excel workbook.
Run from MetaG/Metagenome_Analysis after SupplementalTableX_spatial_permanova.R (run_all.R does this):
    python3 R/SupplementalTableX_CazymeSpatialStats/SupplementalTableX_spatial_permanova_xlsx.py
Writes figures/SupplementalTableX_CazymeSpatialStats/PERMANOVA_results.xlsx. Needs pandas and openpyxl."""
fig_dir = sys.argv[1] if len(sys.argv) > 1 else "figures/SupplementalTableX_CazymeSpatialStats"
out_path = f"{fig_dir}/PERMANOVA_results.xlsx"
perm = pd.read_csv(f"{fig_dir}/PERMANOVA_results.csv")
moran = pd.read_csv(f"{fig_dir}/PERMANOVA_residual_morans.csv")
stands = pd.read_csv(f"{fig_dir}/PERMANOVA_stands.csv", dtype={"stake": str})

RESPONSES = ["Total CAZy", "Plant Biomass", "Fungal Biomass", "Bacterial Biomass", "Cellulose",
             "Hemicellulose", "Lignin", "Chitin", "Glucans", "Peptidoglycan", "CAZyme composition"]
PREDICTORS = ["pH", "CN_ratio", "its_copies", "its_richness", "sap_pct", "am_ba"]
PRED_LABELS = {"pH": "pH", "CN_ratio": "C:N", "its_copies": "ITS copies", "its_richness": "ITS richness",
               "sap_pct": "Saprotroph rel. abundance", "am_ba": "AM basal area", "stand": "Stand"}
MODELS = ["Stand only", "Unrestricted", "Stand stratum", "Stand first"]

FONT = "Arial"
HEAD_BORDER = Border(bottom=Side(style="thin", color="000000"))

stand_sizes = stands.groupby("stand").size()

wb = Workbook()


def write_table(ws, headers, rows, formats, widths, p_cols=()):
    for j, h in enumerate(headers, 1):
        c = ws.cell(row=1, column=j, value=h)
        c.font = Font(name=FONT, size=10, bold=True)
        c.border = HEAD_BORDER
        c.alignment = Alignment(horizontal="left" if formats[j - 1] is None else "center",
                                vertical="bottom", wrap_text=True)
    for i, r in enumerate(rows, 2):
        for j, v in enumerate(r, 1):
            c = ws.cell(row=i, column=j, value=v)
            c.font = Font(name=FONT, size=10)
            if formats[j - 1]:
                c.number_format = formats[j - 1]
                c.alignment = Alignment(horizontal="center")
    last = len(rows) + 1
    for j in p_cols:
        col = get_column_letter(j)
        ws.conditional_formatting.add(f"{col}2:{col}{last}",
                                      CellIsRule(operator="lessThan", formula=["0.05"], font=Font(name=FONT, bold=True)))
    for j, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(j)].width = w
    ws.freeze_panes = "A2"
    return last


def note(ws, row, text, ncol):
    c = ws.cell(row=row, column=1, value=text)
    c.font = Font(name=FONT, size=9, italic=True)
    c.alignment = Alignment(wrap_text=True, vertical="top")
    ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=ncol)
    ws.row_dimensions[row].height = 13 * (len(text) // 110 + 1)


# ── README ────────────────────────────────────────────────────────────────────
ws = wb.active
ws.title = "README"
ws.column_dimensions["A"].width = 20
ws.column_dimensions["B"].width = 100

readme = [
    ("Overview", "PERMANOVA tests of whether the CAZyme associations in Figure 3a hold after accounting for "
                 "the spatial non-independence of sampling stakes."),
    ("Samples", f"{len(stands)} soil metagenomes, one per stake. Stakes were grouped into {len(stand_sizes)} stands "
                f"(spatial clusters of stakes within 30 m; {', '.join(str(n) for n in stand_sizes)} stakes per stand)."),
    ("Responses", "Ten CAZyme categories (genes per fungal genome equivalent), each analyzed with Euclidean "
                  "distance, and CAZyme family composition (families with ≥ 20 hits; Bray-Curtis distance)."),
    ("Predictors", "pH, C:N, ITS copies, ITS OTU richness, saprotroph relative abundance and arbuscular "
                   "mycorrhizal (AM) tree basal area (cm² m⁻²), as in the Figure 3a models."),
    ("Models", "Stand only: response ~ stand.\n"
               "Unrestricted: response ~ predictors, free permutations (no spatial control).\n"
               "Stand stratum: response ~ predictors, permutations restricted within stands.\n"
               "Stand first: response ~ stand + predictors; predictors tested after stand."),
    ("Tests", "PERMANOVA with 9,999 permutations. Predictors are tested marginally (each after all other terms). "
              "Residuals of the Unrestricted and Stand first models were tested for spatial autocorrelation "
              "with Moran's I (inverse-distance weights; Monte Carlo p, 9,999 simulations). For composition, "
              "Moran's I was computed on the first three axes of the residual ordination, and residual "
              "distance was compared with geographic distance by a Mantel test."),
    ("Sheets", "Summary: AM basal area results and residual Moran's I for each response.\n"
               "PERMANOVA: every term in every model.\n"
               "Residual autocorrelation: Moran's I and Mantel tests on model residuals.\n"
               "Stands: stand membership, coordinates and AM basal area of each stake."),
    ("Notes", "p < 0.05 in bold. Peptidoglycan is the only bacterial biomass substrate, so its results equal "
              "Bacterial Biomass. R², coefficient of determination; F, pseudo-F."),
]
ws.cell(row=1, column=1, value="Supplemental Table X. Stand-based PERMANOVA of CAZyme abundance and composition") \
    .font = Font(name=FONT, size=12, bold=True)
for i, (label, text) in enumerate(readme, 3):
    a = ws.cell(row=i, column=1, value=label)
    a.font = Font(name=FONT, size=10, bold=True)
    a.alignment = Alignment(vertical="top")
    b = ws.cell(row=i, column=2, value=text)
    b.font = Font(name=FONT, size=10)
    b.alignment = Alignment(vertical="top", wrap_text=True)
    ws.row_dimensions[i].height = 14 * sum(len(part) // 95 + 1 for part in text.split("\n")) + 4


# ── Summary ───────────────────────────────────────────────────────────────────
def val(resp, model, term, col):
    r = perm[(perm.response == resp) & (perm.model == model) & (perm.term == term)]
    return float(r[col].iloc[0]) if len(r) == 1 else None


def first_moran(resp, model):
    m = moran[(moran.response == resp) & (moran.model == model) & moran.moran_I.notna()].iloc[0]
    return float(m.moran_I), float(m.p)


ws = wb.create_sheet("Summary")
rows = []
for resp in RESPONSES:
    mu, pu = first_moran(resp, "Unrestricted")
    mf, pf = first_moran(resp, "Stand first")
    rows.append([resp, val(resp, "Stand only", "stand", "R2"), val(resp, "Stand only", "stand", "p"),
                 val(resp, "Unrestricted", "am_ba", "R2"), val(resp, "Unrestricted", "am_ba", "p"),
                 val(resp, "Stand stratum", "am_ba", "p"), val(resp, "Stand first", "am_ba", "R2"),
                 val(resp, "Stand first", "am_ba", "p"), mu, pu, mf, pf])
headers = ["Response", "Stand R²", "Stand p",
           "AM BA R²", "AM BA p (Unrestricted)", "AM BA p (Stand stratum)",
           "AM BA R² (Stand first)", "AM BA p (Stand first)",
           "Residual Moran's I (Unrestricted)", "p", "Residual Moran's I (Stand first)", "p"]
fmts = [None, "0.00", "0.000", "0.00", "0.000", "0.000", "0.00", "0.000", "0.00", "0.000", "0.00", "0.000"]
last = write_table(ws, headers, rows, fmts, [20, 9, 9, 9, 12, 12, 12, 12, 14, 8, 14, 8], p_cols=(3, 5, 6, 8, 10, 12))
ws.row_dimensions[1].height = 42
note(ws, last + 2, "AM BA, AM basal area. Stand R² and p from the Stand only model. AM BA R² is its marginal share "
                   "of variance; it is the same in the Unrestricted and Stand stratum models, which differ only in "
                   "permutations. Composition Moran's I is for the first residual axis.", 12)

# ── PERMANOVA ─────────────────────────────────────────────────────────────────
ws = wb.create_sheet("PERMANOVA")
sub = perm.copy()
sub["o_model"] = sub.model.map({m: i for i, m in enumerate(MODELS)})
sub["o_resp"] = sub.response.map({r: i for i, r in enumerate(RESPONSES)})
sub["o_term"] = sub.term.map({t: i for i, t in enumerate(["stand"] + PREDICTORS)})
sub = sub.sort_values(["o_model", "o_resp", "o_term"])
rows = [[r.model, r.response, PRED_LABELS.get(r.term, r.term), int(r.Df), r.R2, r.F, r.p] for r in sub.itertuples()]
last = write_table(ws, ["Model", "Response", "Term", "Df", "R²", "F", "p"], rows,
                   [None, None, None, "0", "0.000", "0.00", "0.000"], [14, 20, 24, 6, 8, 8, 8], p_cols=(7,))
note(ws, last + 2, "Predictors tested marginally (after all other terms). In Stand first, stand is tested first "
                   "(sequential) and each predictor after stand and the other predictors.", 7)

# ── Residual autocorrelation ──────────────────────────────────────────────────
ws = wb.create_sheet("Residual autocorrelation")
sub = moran.copy()
sub["o_resp"] = sub.response.map({r: i for i, r in enumerate(RESPONSES)})
sub["o_model"] = sub.model.map({"Unrestricted": 0, "Stand first": 1})
sub = sub.sort_values(["o_model", "o_resp"], kind="stable")
test = {"model residuals": "Moran's I", "residual": "Moran's I"}
rows = []
for r in sub.itertuples():
    if r.residual.startswith("Mantel"):
        kind, stat = "Mantel r", r.mantel_r
    else:
        kind = "Moran's I" if r.residual in test else f"Moran's I, {r.residual}"
        stat = r.moran_I
    rows.append([r.model, r.response, kind, stat, None if pd.isna(r.expected) else r.expected, r.p])
last = write_table(ws, ["Model", "Response", "Test", "Statistic", "Expected I", "p"], rows,
                   [None, None, None, "0.000", "0.000", "0.000"], [14, 20, 26, 10, 11, 8], p_cols=(6,))
note(ws, last + 2, "Moran's I with inverse-distance weights; p from a Monte Carlo null (9,999 sets of independent "
                   "errors passed through the model design). Expected I is the null mean, below zero because "
                   "model residuals are constrained. Mantel: residual vs. geographic distance, 9,999 permutations.", 6)

# ── Stands ────────────────────────────────────────────────────────────────────
ws = wb.create_sheet("Stands")
stand_labels = {"pine": "Pine", "oak": "Oak", "maple_oak": "Maple-oak"}
st = stands.sort_values(["stakes_csv_stand", "stake"])
rows = [[r.stake, int(r.stakes_csv_stand), stand_labels.get(r.stand_type, r.stand_type), r.x, r.y,
         r.AM_basal_area_cm2_per_m2] for r in st.itertuples()]
write_table(ws, ["Stake", "Stand", "Stand type", "x (m)", "y (m)", "AM basal area (cm² m⁻²)"], rows,
            [None, "0", None, "0", "0", "0.00"], [9, 8, 12, 8, 8, 14])
ws.row_dimensions[1].height = 28

wb.save(out_path)
print("saved", out_path)
