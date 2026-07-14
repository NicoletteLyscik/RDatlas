import pandas as pd
import re

# ---- File paths ----
CSV_PATH = "Data/rare_disease_clinical_data.csv"
GENE_XLSX_PATH = "Data/disease_sentences_shared_only.xlsx"
PHENOTYPE_XLSX_PATH = "Data/phenotype_sentences_shared_only.xlsx"

OUTPUT_CSV = "Data/rare_disease_clinical_data_aligned.csv"
OUTPUT_GENE_XLSX = "Data/disease_sentences_shared_only_aligned.xlsx"
OUTPUT_PHENOTYPE_XLSX = "Data/phenotype_sentences_shared_only_aligned.xlsx"

# ---- Known column names ----
CSV_NAME_COL = "disease_name"
GENE_NAME_COL = "DisorderName"
PHENOTYPE_NAME_COL = "DiseaseName"


# ---- Fix mojibake (UTF-8 text mis-decoded as cp1252/latin-1) ----
def fix_mojibake(name):
    if pd.isna(name):
        return name
    for encoding in ("cp1252", "latin-1"):
        try:
            fixed = name.encode(encoding).decode("utf-8")
            if fixed != name:
                return fixed
        except (UnicodeEncodeError, UnicodeDecodeError):
            continue
    return name


# ---- Normalize names for matching ----
def normalize(name):
    if pd.isna(name):
        return ""
    name = fix_mojibake(name)
    name = name.lower().strip()
    name = re.sub(r"[^a-z0-9\s]", "", name)
    name = re.sub(r"\s+", " ", name)
    return name


# ---- Load files ----
csv_df = pd.read_csv(CSV_PATH, dtype=str)
gene_df = pd.read_excel(GENE_XLSX_PATH, dtype=str)
phenotype_df = pd.read_excel(PHENOTYPE_XLSX_PATH, dtype=str)

for name, df in [("CSV", csv_df), ("Gene XLSX", gene_df), ("Phenotype XLSX", phenotype_df)]:
    print(f"{name}: {len(df)} rows, columns: {list(df.columns)}")

# ---- Fix mojibake in the actual name columns ----
gene_df[GENE_NAME_COL] = gene_df[GENE_NAME_COL].apply(fix_mojibake)
phenotype_df[PHENOTYPE_NAME_COL] = phenotype_df[PHENOTYPE_NAME_COL].apply(fix_mojibake)

# ---- Build normalized keys ----
csv_df["_norm_name"] = csv_df[CSV_NAME_COL].apply(normalize)
gene_df["_norm_name"] = gene_df[GENE_NAME_COL].apply(normalize)
phenotype_df["_norm_name"] = phenotype_df[PHENOTYPE_NAME_COL].apply(normalize)

csv_set = set(csv_df["_norm_name"]) - {""}
gene_set = set(gene_df["_norm_name"]) - {""}
phenotype_set = set(phenotype_df["_norm_name"]) - {""}

print(f"\nUnique diseases -> CSV: {len(csv_set)}, Gene XLSX: {len(gene_set)}, Phenotype XLSX: {len(phenotype_set)}")

# ---- Intersection across all three ----
shared_keys = csv_set & gene_set & phenotype_set
print(f"Diseases present in ALL THREE files: {len(shared_keys)}")

# ---- Report what's dropped from each source (optional)----
dropped_from_csv = csv_set - shared_keys
dropped_from_gene = gene_set - shared_keys
dropped_from_phenotype = phenotype_set - shared_keys

print(f"\nDropped from CSV (not in all three): {len(dropped_from_csv)}")
print(f"Dropped from Gene XLSX (not in all three): {len(dropped_from_gene)}")
print(f"Dropped from Phenotype XLSX (not in all three): {len(dropped_from_phenotype)}")

if dropped_from_phenotype:
    # Map back to a readable name for anything dropped from the phenotype file
    norm_to_original = dict(zip(phenotype_df["_norm_name"], phenotype_df[PHENOTYPE_NAME_COL]))
    print("\nDropped from Phenotype XLSX:")
    for key in sorted(dropped_from_phenotype):
        print(f"  - {norm_to_original.get(key, key)}")

# ---- Filter each dataframe down to the shared set ----
csv_filtered = csv_df[csv_df["_norm_name"].isin(shared_keys)].copy()
gene_filtered = gene_df[gene_df["_norm_name"].isin(shared_keys)].copy()
phenotype_filtered = phenotype_df[phenotype_df["_norm_name"].isin(shared_keys)].copy()

# ---- Drop duplicate names  so 1:1 alignment holds ----
csv_dupes = csv_filtered["_norm_name"].duplicated().sum()
gene_dupes = gene_filtered["_norm_name"].duplicated().sum()
if csv_dupes:
    print(f"\nWarning: {csv_dupes} duplicate disease name(s) in CSV — keeping first occurrence.")
if gene_dupes:
    print(f"Warning: {gene_dupes} duplicate disease name(s) in Gene XLSX — keeping first occurrence.")

csv_filtered = csv_filtered.drop_duplicates(subset="_norm_name", keep="first")
gene_filtered = gene_filtered.drop_duplicates(subset="_norm_name", keep="first")

# ---- Sort CSV and Gene XLSX by normalized name so their rows align 1:1 ----
csv_filtered = csv_filtered.sort_values("_norm_name").reset_index(drop=True)
gene_filtered = gene_filtered.sort_values("_norm_name").reset_index(drop=True)
phenotype_filtered = phenotype_filtered.sort_values("_norm_name").reset_index(drop=True)

# ---- Verify alignment between CSV and Gene XLSX ----
same_count = len(csv_filtered) == len(gene_filtered)
same_order = (csv_filtered["_norm_name"] == gene_filtered["_norm_name"]).all()
phenotype_diseases_match = set(phenotype_filtered["_norm_name"]) == shared_keys

print(f"\nCSV filtered rows: {len(csv_filtered)}")
print(f"Gene XLSX filtered rows: {len(gene_filtered)}")
print(f"Phenotype XLSX filtered rows: {len(phenotype_filtered)} (long format, multiple rows/disease)")
print(f"Phenotype XLSX unique diseases after filter: {phenotype_filtered['_norm_name'].nunique()}")

print(f"\nCSV & Gene XLSX same row count: {same_count}")
print(f"CSV & Gene XLSX same row order (aligned by disease name): {same_order}")
print(f"Phenotype XLSX disease set matches shared set exactly: {phenotype_diseases_match}")

if not (same_count and same_order):
    raise RuntimeError("CSV and Gene XLSX are NOT aligned -- check duplicate names or normalization edge cases above.")
if not phenotype_diseases_match:
    raise RuntimeError("Phenotype XLSX disease set does not match the shared set after filtering -- investigate.")

# ---- Drop helper column and write outputs ----
csv_filtered = csv_filtered.drop(columns=["_norm_name"])
gene_filtered = gene_filtered.drop(columns=["_norm_name"])
phenotype_filtered = phenotype_filtered.drop(columns=["_norm_name"])

csv_filtered.to_csv(OUTPUT_CSV, index=False)
gene_filtered.to_excel(OUTPUT_GENE_XLSX, index=False)
phenotype_filtered.to_excel(OUTPUT_PHENOTYPE_XLSX, index=False)

print(f"\nCSV written to: {OUTPUT_CSV}")
print(f"Gene XLSX written to: {OUTPUT_GENE_XLSX}")
print(f"Phenotype XLSX written to: {OUTPUT_PHENOTYPE_XLSX}")
print(f"\n✅ All three files now share the same {len(csv_filtered)} diseases.")
print("   CSV and Gene XLSX are row-for-row aligned by disease name.")
print("   Phenotype XLSX contains only sentences for diseases in that same set (long format).")