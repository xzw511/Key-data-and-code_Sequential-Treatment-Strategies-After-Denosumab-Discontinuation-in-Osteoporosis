# -*- coding: utf-8 -*-
"""SWiM minimal submission analysis.

Outputs only:
- Figure4_effect_direction.png
- Table3_direction_counts_with_WilsonCI.csv
- Table9_RoB_summary.csv
"""

from pathlib import Path
from math import sqrt

import pandas as pd
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
INPUT = HERE / "SWiM_data.xlsx"
OUT = HERE / "SWiM_reanalysis_output"
OUT.mkdir(exist_ok=True)


def wilson_ci(k, n, z=1.959963984540054):
    p = k / n
    den = 1 + z * z / n
    center = (p + z * z / (2 * n)) / den
    half = z * sqrt(
        p * (1 - p) / n + z * z / (4 * n * n)
    ) / den
    return (0.0 if k == 0 else center - half), (1.0 if k == n else center + half)


def time_code(s):
    s = str(s)
    for w in ("W1", "W2", "W3", "W4"):
        if s.startswith(w):
            return w
    return "TTE"


def strategy_abbrev(strategy):
    return {
        "Zoledronic acid": "ZOL",
        "Bisphosphonate, ibandronate": "IBN",
        "IV BP, mostly ZOL": "IV-BP",
        "Oral BP": "Oral BP",
        "Romosozumab": "ROMO",
        "Teriparatide": "TPTD",
        "SERM": "SERM",
        "No treatment / discontinuation": "No Tx",
        "Bridge combination": "Bridge",
        "Complex sequence": "Complex",
    }.get(strategy, strategy)


# ============================================================
# Read only the two retained sheets
# ============================================================

study = pd.read_excel(
    INPUT,
    sheet_name="StudyLevel_All_175"
)

rob = pd.read_excel(
    INPUT,
    sheet_name="Report_RoB_49"
)

bmd = study[
    study["Synthesis_Class"].eq("Primary BMD trajectory")
].copy()

DIRECTION_CODES = {
    "Favorable": 1,
    "Increase within LSC": 0.1,
    "Decrease within LSC": -0.1,
    "Unfavorable": -1,
    "Mixed/no clear": None,
}



# ============================================================
# 1) Table 3
# Family counts and Wilson 95% CI
# ============================================================

rows = []

for (strategy, outcome, tw), g in bmd.groupby(
    ["Strategy_Family", "Standard_Outcome", "Time_Window"],
    sort=False
):
    # Distinct arms remain in the figure. Each family contributes once here.
    directions = g.groupby("Study_Unit_ID", sort=False)["Study_Level_Direction"].agg(
        lambda labels: labels.iloc[0] if labels.nunique() == 1 else "Mixed/no clear"
    )
    counts = directions.value_counts()
    codes = directions.map(DIRECTION_CODES)
    binary = codes.isin([1, -1])
    n = int(binary.sum())
    fav = int((codes == 1).sum())
    unf = int((codes == -1).sum())

    # Report the Wilson interval when at least two families reach either threshold.
    lo = hi = None
    if n >= 2:
        lo, hi = wilson_ci(fav, n)

    rows.append([
        strategy,
        outcome,
        tw,
        len(directions),
        fav,
        int(counts.get("Increase within LSC", 0)),
        int(counts.get("Decrease within LSC", 0)),
        unf,
        int(counts.get("Mixed/no clear", 0)),
        n,
        lo,
        hi,
        "; ".join(directions.index[binary].astype(str)),
        "; ".join(directions.index.astype(str)),
    ])

t8 = pd.DataFrame(
    rows,
    columns=[
        "Strategy_Family",
        "Outcome",
        "Time_Window",
        "Total_families",
        "Favorable",
        "Increase_within_LSC",
        "Decrease_within_LSC",
        "Unfavorable",
        "Mixed_no_clear",
        "Binary_n",
        "Wilson95_low",
        "Wilson95_high",
        "Study_IDs",
        "Family_IDs",
    ]
)


# ============================================================
# 2) Table 9
# Report-level risk-of-bias summary
# ============================================================

def rs(name, sub):

    c = lambda tool, overall: int(
        (
            (sub["Tool"] == tool)
            & (sub["Overall"] == overall)
        ).sum()
    )

    return [
        name,
        sub["Census_ID"].nunique(),
        sub["Study_Unit_ID"].nunique(),
        c("RoB 2", "Low risk"),
        c("RoB 2", "Some concerns"),
        c("RoB 2", "High risk"),
        c("ROBINS-I", "Moderate"),
        c("ROBINS-I", "Serious"),
        c("ROBINS-I", "Critical"),
    ]


rr = [
    rs("SWiM all", rob)
]

for name, token in [
    ("BMD", "BMD"),
    ("Fracture", "Fracture"),
    ("BTM/TBS", "BTM/TBS"),
    ("Structural", "Structural"),
]:
    rr.append(
        rs(
            name,
            rob[
                rob["Included_outcomes"]
                .astype(str)
                .str.contains(
                    token,
                    regex=False,
                    na=False
                )
            ],
        )
    )


rdf = pd.DataFrame(
    rr,
    columns=[
        "Evidence",
        "Reports",
        "Studies",
        "RoB2_Low",
        "RoB2_SomeConcerns",
        "RoB2_High",
        "ROBINSI_Moderate",
        "ROBINSI_Serious",
        "ROBINSI_Critical",
    ]
)


# ============================================================
# 3) Figure 4
# Effect-direction plot
# ============================================================

site_x = {
    "LS-BMD": 0,
    "TH-BMD": 1,
    "FN-BMD": 2
}

groups = {}
order = []
reports_by_key = {}

plot_columns = [
    "SWiM_Main_Section", "Strategy_Family", "Study_Unit_ID", "Time_Window"
]
repeated_sites = bmd.duplicated(plot_columns + ["Standard_Outcome"], keep=False)
split_families = set(
    bmd.loc[repeated_sites, plot_columns].itertuples(index=False, name=None)
)

for _, r in bmd.iterrows():

    family_window = tuple(r[column] for column in plot_columns)
    key = (*family_window, r["Treatment_Arm"] if family_window in split_families else "")

    if key not in groups:
        groups[key] = {}
        order.append(key)
        reports_by_key[key] = []

    for report in str(r["Reports"]).split(";"):
        report = report.strip()
        if report and report not in reports_by_key[key]:
            reports_by_key[key].append(report)

    site = r["Standard_Outcome"]
    if site in groups[key]:
        raise ValueError(f"Duplicate BMD site for the same treatment arm: {key}, {site}")
    groups[key][site] = r["Study_Level_Direction"]


window_order = {"W1": 1, "W2": 2, "W3": 3, "W4": 4}
order.sort(key=lambda k: (window_order.get(time_code(k[3]), 5), k[0], k[1]))

labels = [
    f"{strategy_abbrev(k[1])} | {'; '.join(reports_by_key[k])} | {time_code(k[3])}"
    for k in order
]


fig, ax = plt.subplots(
    figsize=(10.23, 18.26),
    dpi=100
)


# The within-LSC circles use the same colors as their corresponding triangles.
for direction, marker, color in [
    ("Favorable", "^", "#1f77b4"),
    ("Increase within LSC", "o", "#1f77b4"),
    ("Unfavorable", "v", "#ff7f0e"),
    ("Decrease within LSC", "o", "#ff7f0e"),
    ("Mixed/no clear", "D", "#2ca02c"),
]:

    xs = []
    ys = []

    for yi, k in enumerate(order):

        for site, d in groups[k].items():

            if (
                d == direction
                and site in site_x
            ):
                xs.append(
                    site_x[site]
                )
                ys.append(
                    yi
                )

    ax.scatter(
        xs,
        ys,
        marker=marker,
        s=55,
        color=color,
        label=direction
    )


ax.set_xticks(
    [0, 1, 2],
    [
        "LS-BMD",
        "TH-BMD",
        "FN-BMD"
    ]
)

ax.set_yticks(
    range(len(labels)),
    labels,
    fontsize=8.5
)

ax.invert_yaxis()

ax.set_xlim(
    -0.45,
    2.45
)

ax.set_title(
    "Effect-direction plot of post-denosumab BMD trajectories",
    fontsize=15
)

ax.set_xlabel(
    "BMD site"
)

ax.set_ylabel(
    "Strategy | Reports | Post-DMAb time window"
)

# Leave room above the first study for the compact legend.
ax.set_ylim(top=-4.8)
ax.legend(
    loc="upper right",
    title="LSC = 3%",
    frameon=False
)


previous_window = previous_strategy = None

for yi, k in enumerate(order):
    window, strategy = time_code(k[3]), k[1]
    if yi and window != previous_window:
        ax.axhline(yi - 0.5, color="#6b7280", linewidth=1.1)
    elif yi and strategy != previous_strategy:
        ax.axhline(yi - 0.5, color="#d1d5db", linewidth=0.6)
    previous_window, previous_strategy = window, strategy


# ============================================================
# 4) Hard checks
# Check the current input and output without hard-coding the submitted counts.
assert bmd["S7_Excel_Row"].is_unique, "Each S7 Excel row must be unique"
assert bmd["Standard_Outcome"].isin(site_x).all(), "Unknown BMD site"
assert bmd["Study_Level_Direction"].isin(DIRECTION_CODES).all(), "Unknown direction"
assert bmd["LSC_Reference"].eq(0.03).all(), "Expected a uniform 3% reference"
expected_codes = bmd["Study_Level_Direction"].map(DIRECTION_CODES)
actual_codes = bmd["Study_Binary_Code"]
assert (actual_codes.eq(expected_codes) | (actual_codes.isna() & expected_codes.isna())).all(), (
    "Direction and numeric code disagree"
)

# RoB data
assert (
    rob["Census_ID"].nunique()
    == 49
), "Expected 49 RoB reports"

assert (
    rob["Study_Unit_ID"].nunique()
    == 28
), "Expected 28 RoB study units"


# Table 3
direction_counts = [
    "Favorable", "Increase_within_LSC", "Decrease_within_LSC",
    "Unfavorable", "Mixed_no_clear",
]
assert t8[direction_counts].sum(axis=1).eq(t8["Total_families"]).all()
assert (t8["Favorable"] + t8["Unfavorable"]).eq(t8["Binary_n"]).all()


# Table 9
assert len(rdf) == 5, (
    f"Expected 5 Table 9 rows, "
    f"found {len(rdf)}"
)


# Figure 4
assert bmd["Reports"].notna().all(), (
    "Expected non-missing Reports for all primary BMD rows"
)

assert bmd["Reports"].astype(str).str.strip().ne("").all(), (
    "Expected non-empty Reports for all primary BMD rows"
)

assert all(reports_by_key[k] for k in order), (
    "Expected at least one report label for every Figure 4 row"
)

assert sum(len(sites) for sites in groups.values()) == len(bmd), (
    "Each included BMD result must appear once in the figure"
)


# ============================================================
# 5) Write the three retained outputs
# Only reached after all hard checks pass
# ============================================================

t8.to_csv(
    OUT / "Table3_direction_counts_with_WilsonCI.csv",
    index=False,
    encoding="utf-8-sig"
)

rdf.to_csv(
    OUT / "Table9_RoB_summary.csv",
    index=False,
    encoding="utf-8-sig"
)

fig.tight_layout()

fig.savefig(
    OUT / "Figure4_effect_direction.png",
    dpi=160
)

plt.close(fig)


print(
    "Verification complete. "
    "Results were written to:",
    OUT
)
