"""02b_summarize_gene_function.py

What it does: for each disease, asks a local language model to summarize in 2-3 sentences what
the disease's genes do together. These summaries are what represents genes in the final map.

Why summaries: an earlier version described each disease's genes only with a template sentence
built from the Orphanet gene symbols ("This rare disease is associated with the genes X, Y, ...").
That representation did not cluster diseases effectively, so genes are summarized instead. The
summaries use the language model's background knowledge about the genes, so this is the one step
that goes beyond the Orphanet files.

Requires:
  - data/processed/gene_data.csv (from 01b_preprocess_gene_data.py)
  - Python package: ollama, plus a running Ollama server with the model already downloaded:
        ollama pull llama3.1:8b
    Use --model to choose a different local model.

Output: data/processed/gene_function_summaries.csv with columns DisorderName, GeneSymbols, Summary.
  The script can be stopped and restarted; diseases that are already summarized are skipped, and
  diseases where the model failed are retried.

Usage (from the repository root):
    python scripts/02b_summarize_gene_function.py
    python scripts/02b_summarize_gene_function.py --limit 20     # quick test on 20 diseases
"""

import argparse
import csv
import os
import sys
import time
from collections import OrderedDict
from os.path import join as oj

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "processed")

OUTPUT_COLUMNS = ["DisorderName", "GeneSymbols", "Summary"]

SYSTEM_PROMPT = (
    "You are a concise genetics/biology expert. Given one or more official "
    "gene symbols (HGNC-style, e.g. KIF7, VWF), summarize their combined "
    "biological function in 2-3 short, plain-English sentences that describe "
    "how the genes relate to each other, rather than covering each gene "
    "separately. Return only the summary -- no preamble, headers, or citations."
)


def load_disease_genes(path):
    """Return {disease name: [unique gene symbols]}, keeping the order of the file."""
    diseases = OrderedDict()
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if not {"DisorderName", "GeneSymbol"}.issubset(reader.fieldnames or []):
            sys.exit(f"Input CSV must contain DisorderName and GeneSymbol; found {reader.fieldnames}")
        for row in reader:
            disease = row["DisorderName"].strip()
            gene = row["GeneSymbol"].strip()
            if not disease or not gene:
                continue
            genes = diseases.setdefault(disease, [])
            if gene not in genes:
                genes.append(gene)
    return diseases


def summarize(ollama, model, genes, retries=3, delay=3):
    """Ask the model for a short summary of the genes' combined function (retries on errors)."""
    prompt = (
        f"Gene symbols: {'; '.join(genes)}\n\n"
        "Summarize the combined biological function of these genes in 2-3 sentences."
    )
    for attempt in range(1, retries + 1):
        try:
            response = ollama.chat(
                model=model,
                messages=[
                    {"role": "system", "content": SYSTEM_PROMPT},
                    {"role": "user", "content": prompt},
                ],
                options={"temperature": 0.3, "num_predict": 200},
            )
            text = response["message"]["content"].strip()
            if text:
                return text
            raise ValueError("empty response")
        except Exception as e:
            if attempt == retries:
                print(f"  [FAILED]: {e}", file=sys.stderr)
                return f"ERROR: {e}"
            print(f"  [retry {attempt}/{retries}]: {e} -- waiting {delay}s", file=sys.stderr)
            time.sleep(delay)
            delay *= 2


def already_done(path):
    """Disease names already summarized, so a restart continues where it stopped.

    Rows where the model failed (stored as "ERROR: ...") are removed from the file here, so
    those diseases are tried again.
    """
    if not os.path.exists(path):
        return set()
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != OUTPUT_COLUMNS:
            sys.exit(
                f"{path} has columns {reader.fieldnames}, expected {OUTPUT_COLUMNS}. "
                "Delete or move the old file and run again."
            )
        rows = list(reader)

    finished = [r for r in rows if r["DisorderName"].strip() and not r["Summary"].startswith("ERROR:")]
    if len(finished) < len(rows):
        print(f"Retrying {len(rows) - len(finished)} diseases whose earlier summary failed")
        with open(path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=OUTPUT_COLUMNS)
            writer.writeheader()
            writer.writerows(finished)
    return {r["DisorderName"].strip() for r in finished}


def main():
    parser = argparse.ArgumentParser(description="Summarize the combined function of each disease's genes.")
    parser.add_argument("--input", default=oj(DATA_DIR, "gene_data.csv"))
    parser.add_argument("--output", default=oj(DATA_DIR, "gene_function_summaries.csv"))
    parser.add_argument("--model", default="llama3.1:8b",
                        help="Local Ollama model; it must already be downloaded with `ollama pull <model>`.")
    parser.add_argument("--limit", type=int, default=None, help="Only summarize the first N diseases (for a quick test)")
    args = parser.parse_args()

    import ollama  # imported here so `--help` works without the package installed

    diseases = list(load_disease_genes(args.input).items())
    if args.limit:
        diseases = diseases[: args.limit]

    done = already_done(args.output)
    pending = [(d, g) for d, g in diseases if d not in done]
    new_file = not os.path.exists(args.output)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    with open(args.output, "w" if new_file else "a", newline="", encoding="utf-8") as out_f:
        writer = csv.writer(out_f)
        if new_file:
            writer.writerow(OUTPUT_COLUMNS)

        for i, (disease, genes) in enumerate(pending, start=1):
            print(f"[{i}/{len(pending)}] {disease} ({', '.join(genes)})")
            writer.writerow([disease, "; ".join(genes), summarize(ollama, args.model, genes)])
            out_f.flush()

    print(f"\nDone. Summaries written to {args.output}")


if __name__ == "__main__":
    main()
