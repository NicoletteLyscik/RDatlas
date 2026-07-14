import xml.etree.ElementTree as ET
import csv

# ---- File paths ----
DEFINITIONS_XML = "Data/en_product1.xml"
CLASSIFICATION_XML = "Data/linear_classification.xml"
OUTPUT_CSV = "Data/rare_disease_clinical_data.csv"

# ---- Print structure of first Disorder ----
tree = ET.parse(DEFINITIONS_XML)
root = tree.getroot()

def print_structure(elem, indent=0):
    text = elem.text.strip() if elem.text and elem.text.strip() else ""
    preview = f" = {text[:60]}" if text else ""
    print("  " * indent + f"<{elem.tag}>{preview}")
    for child in elem:
        print_structure(child, indent + 1)

first_disorder = root.find(".//DisorderList/Disorder")
print_structure(first_disorder)

# ---- Parsing functions ----
def parse_definitions(xml_path):
    tree = ET.parse(xml_path)
    root = tree.getroot()
    records = {}

    for disorder in root.iter("Disorder"):
        orpha_code = disorder.findtext("OrphaCode")
        name = disorder.findtext("Name")

        definition = None
        for text_section in disorder.iter("TextSection"):
            section_type = text_section.findtext("TextSectionType/Name")
            if (section_type or "").strip().lower() == "definition":
                definition = text_section.findtext("Contents")
                break

        if orpha_code:
            records[orpha_code.strip()] = {
                "disease_name": name.strip() if name else "",
                "clinical_definition": definition.strip() if definition else "",
            }

    return records


def parse_classification(xml_path):
    tree = ET.parse(xml_path)
    root = tree.getroot()
    classifications = {}

    for disorder in root.iter("Disorder"):
        orpha_code = disorder.findtext("OrphaCode")
        category = disorder.findtext("Name")
        if orpha_code:
            classifications[orpha_code.strip()] = category.strip() if category else ""

    return classifications

# ---- Main merge + CSV write ----
def main():
    definitions = parse_definitions(DEFINITIONS_XML)
    classifications = parse_classification(CLASSIFICATION_XML)

    with open(OUTPUT_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["orpha_code", "disease_name", "clinical_definition", "linear_classification"])

        for orpha_code, info in definitions.items():
            writer.writerow([
                orpha_code,
                info["disease_name"],
                info["clinical_definition"],
                classifications.get(orpha_code, "")
            ])

    print(f"Wrote {len(definitions)} rows to {OUTPUT_CSV}")

if __name__ == "__main__":
    main()
