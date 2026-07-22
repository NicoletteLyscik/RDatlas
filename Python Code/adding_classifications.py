import xml.etree.ElementTree as ET
import pandas as pd


def fix_mojibake(text):
    """Repair UTF-8 text that was mistakenly decoded as Latin-1 upstream."""
    if not isinstance(text, str):
        return text
    try:
        return text.encode("latin1").decode("utf-8")
    except (UnicodeDecodeError, UnicodeEncodeError):
        return text


def build_classification_lookup(xml_path):
    """Parse Orphanet's linear classification XML into {disease_name_lower: classification}."""
    tree = ET.parse(xml_path)
    disorder_list = tree.getroot().find("DisorderList")

    lookup = {}
    for disorder in disorder_list.findall("Disorder"):
        name = disorder.find("Name").text
        assoc_list = disorder.find("DisorderDisorderAssociationList")
        for assoc in assoc_list.findall("DisorderDisorderAssociation"):
            target_name_el = assoc.find("TargetDisorder/Name")
            # Only real diseases have a populated TargetDisorder name;
            # category nodes instead point to themselves (self cycle).
            if target_name_el is not None:
                key = fix_mojibake(name).strip().lower()
                lookup[key] = target_name_el.text
                break  # each disease has a single "Preferential parent"
    return lookup


def add_classification_column(df, name_col, lookup, out_col="Classification"):
    keys = df[name_col].apply(lambda n: fix_mojibake(n).strip().lower() if isinstance(n, str) else n)
    df[out_col] = keys.map(lookup)
    return df


if __name__ == "__main__":
    XML_PATH = "/mnt/user-data/uploads/linear_classification.xml"
    lookup = build_classification_lookup(XML_PATH)
    print(f"Loaded {len(lookup)} disease -> classification mappings")

    datasets = [
        ("/mnt/user-data/uploads/phenotype_sentences.xlsx", "DiseaseName",
         "/mnt/user-data/outputs/phenotype_sentences.xlsx"),
        ("/mnt/user-data/uploads/disease_gene_sentences.xlsx", "DisorderName",
         "/mnt/user-data/outputs/disease_gene_sentences.xlsx"),
    ]

    for in_path, name_col, out_path in datasets:
        df = pd.read_excel(in_path)
        df = add_classification_column(df, name_col, lookup)

        matched = df["Classification"].notna().sum()
        total = len(df)
        unmatched_diseases = sorted(
            df.loc[df["Classification"].isna(), name_col].unique()
        )

        print(f"\n{in_path}")
        print(f"  Rows: {total}, matched: {matched}, unmatched: {total - matched}")
        if unmatched_diseases:
            print(f"  Unmatched diseases ({len(unmatched_diseases)}): {unmatched_diseases[:10]}"
                  + (" ..." if len(unmatched_diseases) > 10 else ""))

        df.to_excel(out_path, index=False)
        print(f"  Saved -> {out_path}")