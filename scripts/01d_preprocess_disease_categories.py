"""Extract each Orphanet disorder's broad disease category from product 7."""

import os
import xml.etree.ElementTree as ET
from os.path import join as oj

import pandas as pd


BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "raw")
OUT_DIR = oj(BASE_DIR, "..", "data", "processed")
XML_PATH = oj(DATA_DIR, "en_product7.xml")
OUTPUT_PATH = oj(OUT_DIR, "disease_categories.csv")

COLUMNS = ["OrphaCode", "DisorderName", "CategoryOrphaCode", "Categories"]


def _strip_namespaces(root):
    """Make Orphanet XML with or without a default namespace parse identically."""
    for element in root.iter():
        if "}" in element.tag:
            element.tag = element.tag.split("}", 1)[1]


def _text(element, path):
    value = element.findtext(path)
    return value.strip() if value else ""


def parse_disease_categories(xml_path):
    """Return one row per disorder and its preferential parent category.

    Product 7 records associations in both directions. A disease's category is
    represented by ``TargetDisorder``; ``RootDisorder`` entries on category
    records are children and must not be interpreted as parent categories.
    """
    root = ET.parse(xml_path).getroot()
    _strip_namespaces(root)

    records = []
    for disorder in root.findall("./DisorderList/Disorder"):
        targets = [
            target
            for target in disorder.findall(
                "./DisorderDisorderAssociationList/"
                "DisorderDisorderAssociation/TargetDisorder"
            )
            # Reverse associations contain an empty TargetDisorder marker and
            # the child details under RootDisorder.
            if _text(target, "OrphaCode")
        ]
        if len(targets) > 1:
            code = _text(disorder, "OrphaCode")
            raise ValueError(f"Disorder {code} has more than one parent category")

        category = targets[0] if targets else None
        records.append(
            {
                "OrphaCode": _text(disorder, "OrphaCode"),
                "DisorderName": _text(disorder, "Name"),
                "CategoryOrphaCode": _text(category, "OrphaCode") if category is not None else "",
                "Categories": _text(category, "Name") if category is not None else "",
            }
        )

    return pd.DataFrame.from_records(records, columns=COLUMNS)


def main():
    print("Loading:", os.path.abspath(XML_PATH))
    categories = parse_disease_categories(XML_PATH)

    os.makedirs(OUT_DIR, exist_ok=True)
    categories.to_csv(OUTPUT_PATH, index=False)

    categorized = categories["Categories"].astype(bool).sum()
    print(f"Extracted {categorized:,} categories for {len(categories):,} disorders")
    print("Saved:", os.path.abspath(OUTPUT_PATH))


if __name__ == "__main__":
    main()
