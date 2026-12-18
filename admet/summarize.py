import pandas as pd

CYP_PCT_MAX = None        # set e.g. 0.5 to exclude the top half by predicted CYP3A4 inhibition
PIC50_QUANTILE = 0.75     # top quartile potency
MAX_LIPINSKI = 1
HERG_PCT_MAX = 0.5        # lower half of series by hERG probability
SOL_PCT_MIN = 0.5         # upper half by predicted solubility

df = pd.read_csv("out/cdk4_admet_profile.csv")
preds = ["solubility_pred", "herg_pred", "cyp3a4_pred"]

print("--- prediction distributions (5/25/50/75/95%) ---")
for c in preds:
    print(c, df[c].quantile([.05, .25, .5, .75, .95]).round(2).tolist())

print("\n--- Spearman correlation with descriptors / potency ---")
cols = ["cLogP", "MW", "TPSA", "HBD", "pIC50"]
print(df[preds + cols].corr(method="spearman").loc[preds, cols].round(2))

# within-series percentiles
df["sol_pct"] = df["solubility_pred"].rank(pct=True)    # higher = more soluble
df["herg_pct"] = df["herg_pred"].rank(pct=True)         # higher = more hERG risk
df["cyp3a4_pct"] = df["cyp3a4_pred"].rank(pct=True)     # higher = more inhibition

# shortlist with attrition printout
def truthy(s):
    return s.astype(str).str.lower().isin(["true", "1", "yes"])

s = df.copy()
steps = [
    (f"pIC50 >= series {PIC50_QUANTILE:.0%} quantile", s["pIC50"] >= df["pIC50"].quantile(PIC50_QUANTILE)),
    ("no PAINS flag", ~truthy(s["pains_flag"])),
    ("not high_variance", ~truthy(s["high_variance"])),
    (f"Lipinski violations <= {MAX_LIPINSKI}", s["lipinski_violations"] <= MAX_LIPINSKI),
    (f"hERG percentile <= {HERG_PCT_MAX}", s["herg_pct"] <= HERG_PCT_MAX),
    (f"solubility percentile >= {SOL_PCT_MIN}", s["sol_pct"] >= SOL_PCT_MIN),
]
if CYP_PCT_MAX is not None:
    steps.append((f"CYP3A4 percentile <= {CYP_PCT_MAX}", s["cyp3a4_pct"] <= CYP_PCT_MAX))

print(f"\n--- shortlist attrition (start: {len(s)}) ---")
for label, mask in steps:
    s = s[mask.loc[s.index]]
    print(f"{label:45s} -> {len(s)}")

keep = ["chembl_id", "parent_smiles", "pIC50", "cLogP", "MW", "scaffold",
        "solubility_pred", "sol_pct", "herg_pred", "herg_pct",
        "cyp3a4_pred", "cyp3a4_pct", "solubility_conf", "herg_conf", "cyp3a4_conf"]
s[keep].sort_values("pIC50", ascending=False).to_csv("out/cdk4_shortlist.csv", index=False)
df.to_csv("out/cdk4_admet_profile.csv", index=False)
print("\nwrote out/cdk4_shortlist.csv and updated out/cdk4_admet_profile.csv")