import pandas as pd
import re

# ---- File paths ----
CSV_PATH = "Data/rare_disease_clinical_data.csv"
SHARED_XLSX = "Data/disease_sentences_shared_only.xlsx"

OUTPUT_CSV = "Data/rare_disease_clinical_data_filtered.csv"
OUTPUT_XLSX = "Data/disease_sentences_shared_only_filtered.xlsx"

# ---- Column names ----
CSV_NAME_COL = "disease_name"
XLSX_NAME_COL = "DisorderName"

# ---- Load files ----
csv_df = pd.read_csv(CSV_PATH, dtype=str)
xlsx_df = pd.read_excel(SHARED_XLSX, dtype=str)

print("CSV columns:", list(csv_df.columns))
print("XLSX columns:", list(xlsx_df.columns))
print(f"CSV rows: {len(csv_df)}")
print(f"XLSX rows: {len(xlsx_df)}")

if CSV_NAME_COL not in csv_df.columns:
    raise ValueError(f"'{CSV_NAME_COL}' not found in CSV. Columns: {list(csv_df.columns)}")
if XLSX_NAME_COL not in xlsx_df.columns:
    raise ValueError(f"'{XLSX_NAME_COL}' not found in XLSX. Columns: {list(xlsx_df.columns)}")

# ---- Normalize names for matching ----
def normalize(name):
    if pd.isna(name):
        return ""
    name = name.lower().strip()
    name = re.sub(r"[^a-z0-9\s]", "", name)   # strip punctuation
    name = re.sub(r"\s+", " ", name)          # collapse whitespace
    return name

csv_df["_norm_name"] = csv_df[CSV_NAME_COL].apply(normalize)
xlsx_df["_norm_name"] = xlsx_df[XLSX_NAME_COL].apply(normalize)

# ---- Find the intersection of disease names present in BOTH files ----
csv_key_set = set(csv_df["_norm_name"]) - {""}
xlsx_key_set = set(xlsx_df["_norm_name"]) - {""}

missing_from_csv = xlsx_key_set - csv_key_set   # in xlsx, not in csv
missing_from_xlsx = csv_key_set - xlsx_key_set  # in csv, not in xlsx
shared_keys = csv_key_set & xlsx_key_set

print(f"\nDiseases in shared XLSX but NOT found in CSV: {len(missing_from_csv)}")
print(f"Diseases in CSV but NOT found in shared XLSX: {len(missing_from_xlsx)}")
print(f"Diseases present in BOTH: {len(shared_keys)}")

# ---- Filter both dataframes down to the shared set ----
csv_filtered = csv_df[csv_df["_norm_name"].isin(shared_keys)].copy()
xlsx_filtered = xlsx_df[xlsx_df["_norm_name"].isin(shared_keys)].copy()

# ---- Drop any duplicate names within each file ----
csv_dupes = csv_filtered["_norm_name"].duplicated().sum()
xlsx_dupes = xlsx_filtered["_norm_name"].duplicated().sum()
if csv_dupes:
    print(f"\nWarning: {csv_dupes} duplicate disease name(s) in CSV — keeping first occurrence of each.")
if xlsx_dupes:
    print(f"Warning: {xlsx_dupes} duplicate disease name(s) in XLSX — keeping first occurrence of each.")

csv_filtered = csv_filtered.drop_duplicates(subset="_norm_name", keep="first")
xlsx_filtered = xlsx_filtered.drop_duplicates(subset="_norm_name", keep="first")

# ---- Sort both by normalized name so row order matches exactly ----
csv_filtered = csv_filtered.sort_values("_norm_name").reset_index(drop=True)
xlsx_filtered = xlsx_filtered.sort_values("_norm_name").reset_index(drop=True)

# ---- Verify alignment before writing anything out ----
same_count = len(csv_filtered) == len(xlsx_filtered)
same_order = (csv_filtered["_norm_name"] == xlsx_filtered["_norm_name"]).all()

print(f"\nFiltered CSV rows: {len(csv_filtered)}")
print(f"Filtered XLSX rows: {len(xlsx_filtered)}")
print(f"Same row count: {same_count}")
print(f"Same row order (aligned by disease name): {same_order}")

if not (same_count and same_order):
    raise RuntimeError("Filtered files are NOT aligned — check duplicate names or normalization edge cases above.")

# ---- Drop helper column and write output ----
csv_filtered = csv_filtered.drop(columns=["_norm_name"])
xlsx_filtered = xlsx_filtered.drop(columns=["_norm_name"])

csv_filtered.to_csv(OUTPUT_CSV, index=False)
xlsx_filtered.to_excel(OUTPUT_XLSX, index=False)

print(f"\nFiltered CSV written to: {OUTPUT_CSV}")
print(f"Filtered XLSX written to: {OUTPUT_XLSX}")
print(f"\n✅ Both files now have {len(csv_filtered)} rows, in identical disease order.")