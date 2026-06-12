import pandas as pd
import xml.etree.ElementTree as ET
import re
import os

# -----------------------------
# 1. Helper: Normalize frequency
# -----------------------------
def normalize_frequency(freq_str):
    if freq_str is None:
        return None, None, None

    nums = re.findall(r"\d+", freq_str)

    if len(nums) == 1:
        val = float(nums[0]) / 100
        return val, val, val

    if len(nums) == 2:
        high = float(nums[0]) / 100
        low = float(nums[1]) / 100
        mid = (high + low) / 2
        return low, high, mid

    return None, None, None


# -----------------------------
# 2. Load XML
# -----------------------------
xml_path = r"C:\Users\nicol\RDatlas\Data\en_product4.xml"
tree = ET.parse(xml_path)
root = tree.getroot()

data = []

# -----------------------------
# 3. Extract long-format table
# -----------------------------
for disorder_status in root.findall(".//HPODisorderSetStatus"):

    disorder = disorder_status.find("Disorder")
    if disorder is None:
        continue

    orpha_code = disorder.findtext("OrphaCode")
    disorder_name = disorder.findtext("Name[@lang='en']")

    assoc_list = disorder_status.find("HPODisorderAssociationList")
    if assoc_list is None:
        continue

    # Reset counter for each disorder
    hpo_counter = 1

    for assoc in assoc_list.findall("HPODisorderAssociation"):

        hpo_id = assoc.findtext("HPO/HPOId")
        hpo_name = assoc.findtext("HPO/HPOTerm")
        freq_str = assoc.findtext("HPOFrequency/Name[@lang='en']")

        low, high, mid = normalize_frequency(freq_str)

        data.append({
            "OrphaCode": orpha_code,
            "DisorderName": disorder_name,
            "HPO_Count": hpo_counter,     # <-- NEW COLUMN
            "HPO_ID": hpo_id,
            "HPO_Name": hpo_name,
            "Frequency_Label": freq_str,
            "Freq_Low": low,
            "Freq_High": high,
            "Freq_Mid": mid
        })

        hpo_counter += 1   # increment counter

df = pd.DataFrame(data)
print(df.head())

# -----------------------------
# 4. Save long-format only
# -----------------------------
output_folder = "../"
os.makedirs(output_folder, exist_ok=True)

df.to_csv(os.path.join(output_folder, "phenotypes_long_format.csv"), index=False)

print("\nSaved: phenotypes_long_format.csv")
