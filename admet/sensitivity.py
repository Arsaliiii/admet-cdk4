import pandas as pd

df = pd.read_csv("out/cdk4_admet_profile.csv")
df["sol_pct"] = df["solubility_pred"].rank(pct=True)
df["herg_pct"] = df["herg_pred"].rank(pct=True)
df["cyp3a4_pct"] = df["cyp3a4_pred"].rank(pct=True)

def truthy(s):
    return s.astype(str).str.lower().isin(["true", "1", "yes"])

base = df[
    (df["pIC50"] >= df["pIC50"].quantile(0.75))
    & ~truthy(df["pains_flag"])
    & ~truthy(df["high_variance"])
    & (df["lipinski_violations"] <= 1)
]
print("after fixed filters:", len(base))

TARGET = "CHEMBL5196505"
rows = []
for herg_max in [0.3, 0.4, 0.5, 0.6, 0.7]:
    for sol_min in [0.3, 0.4, 0.5, 0.6, 0.7]:
        sel = base[(base["herg_pct"] <= herg_max) & (base["sol_pct"] >= sol_min)]
        rows.append({
            "herg_max": herg_max,
            "sol_min": sol_min,
            "n": len(sel),
            "n_with_cyp_le_0.5": int((sel["cyp3a4_pct"] <= 0.5).sum()),
            "has_target": TARGET in set(sel["chembl_id"]),
        })

grid = pd.DataFrame(rows)
print(grid.pivot(index="herg_max", columns="sol_min", values="n"))
grid.to_csv("out/threshold_sensitivity.csv", index=False)