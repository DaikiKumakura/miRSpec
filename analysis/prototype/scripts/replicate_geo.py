"""Check marker directions on GSE94533 without transferring an array score."""

import argparse
from collections import Counter
import csv
import gzip
from hashlib import file_digest
from io import BytesIO
from math import isfinite
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from benchmark_geo import NEGATIVES, read_gse106817
from run_panel import evaluate_ranking, fit_panel

SHEET_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL_NS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
EPITHELIAL = {"Serous", "Endometrioid", "Clear cell", "Endo/Clear Cell", "Mucinous"}


def read_platform(path):
    with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
        for line in handle:
            if line.strip() == "!platform_table_begin":
                break
        else:
            raise ValueError("missing platform feature table")
        reader = csv.reader(handle, delimiter="\t")
        if next(reader) != ["ID", "miRNA", "miRNA_ID_LIST"]:
            raise ValueError("unexpected GPL21263 annotation fields")
        mapping = {}
        for row in reader:
            if row == ["!platform_table_end"]:
                return mapping
            feature, _, name = row
            if feature in mapping:
                raise ValueError(f"duplicate array identifier: {feature}")
            mapping[feature] = name.lower()
    raise ValueError("missing platform table end")


def sample_key(title):
    title = title.lower()
    if re.fullmatch(r"e-\d+", title):
        return title.replace("-", "", 1)
    return title


def read_metadata(path):
    records = []
    with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
        for line in handle:
            key, _, value = line.rstrip("\r\n").partition(" = ")
            if key == "^SAMPLE":
                records.append(dict(accession=value))
            elif key == "!Sample_title":
                records[-1]["name"] = sample_key(value)
            elif key == "!Sample_description":
                records[-1]["cohort"] = value.removeprefix("Processed file Cohort ")
            elif key == "!Sample_characteristics_ch1":
                name, value = value.split(": ", 1)
                records[-1][name.lower()] = value
    by_cohort = {}
    for row in records:
        subset = by_cohort.setdefault(row["cohort"], {})
        if row["name"] in subset or row["cohort"] not in ("1", "2"):
            raise ValueError("unexpected cohort or duplicate sample label")
        subset[row["name"]] = row
    return by_cohort


def analysis_group(row):
    if row["name"] == "e1056":
        return "excluded_original_qc"
    if row["diagnosis"] == "Cancer":
        return "target" if row["histology"] in EPITHELIAL else "excluded_histology"
    return {"Benign": "benign", "Borderline": "borderline", "Control": "excluded_control"}[
        row["diagnosis"]
    ]


def read_tpm(path, samples, wanted):
    with gzip.open(path, "rb") as compressed, ZipFile(BytesIO(compressed.read())) as workbook:
        strings = ["".join(node.text or "" for node in item.iter(SHEET_NS + "t"))
                   for item in ET.fromstring(workbook.read("xl/sharedStrings.xml"))]
        sheets = ET.fromstring(workbook.read("xl/workbook.xml")).iter(SHEET_NS + "sheet")
        sheet_id = next(sheet.attrib[REL_NS + "id"] for sheet in sheets
                        if sheet.attrib["name"] == "mirna_tpm")
        links = ET.fromstring(workbook.read("xl/_rels/workbook.xml.rels"))
        sheet_path = next(link.attrib["Target"] for link in links if link.attrib["Id"] == sheet_id)
        with workbook.open("xl/" + sheet_path) as sheet:
            assay = {}
            groups = []
            for _, row in ET.iterparse(sheet, events=("end",)):
                if row.tag != SHEET_NS + "row":
                    continue
                cells = {}
                for cell in row:
                    value = cell.findtext(SHEET_NS + "v")
                    if value is not None:
                        cell_column = cell.attrib["r"].rstrip("0123456789")
                        cells[cell_column] = strings[int(value)] if cell.attrib.get("t") == "s" else value
                row.clear()
                if cells.get("A", "").lower() == "name":
                    columns = {column: sample_key(value) for column, value in cells.items()
                               if column not in ("A", "B", "C", "D")}
                    if set(columns.values()) != set(samples) or len(columns) != len(samples):
                        raise ValueError("TPM column labels did not match GEO samples one-to-one")
                    groups = [analysis_group(samples[name]) for name in columns.values()]
                    keep = [column for column, group in zip(columns, groups)
                            if group in ["target", *NEGATIVES]]
                elif cells.get("A", "").lower() in wanted:
                    name = cells["A"].lower()
                    # Exclude rows annotated as combining multiple named miRNAs.
                    if name in assay or cells.get("D", "").lower() != name:
                        assay[name] = None
                    else:
                        values = [float(cells[column]) for column in keep]
                        if not all(isfinite(value) and value >= 0 for value in values):
                            raise ValueError(f"invalid TPM for {name}")
                        assay[name] = values
    return assay, [group for group in groups if group in ["target", *NEGATIVES]], Counter(groups)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    discovery, platform, metadata, *workbooks = [args.raw / name for name in (
        "GSE106817_series_matrix.txt.gz", "GPL21263_platform_prefix.soft.gz", "GSE94533_family.soft.gz",
        "GSE94533_Processed_file_Cohort1.xlsx.gz", "GSE94533_Processed_file_Cohort2.xlsx.gz")]
    _, disease, _, expression = read_gse106817(discovery)
    names = read_platform(platform)
    unique = Counter(names.values())
    candidates = [dict(method=method, discovery_rank=i + 1, **row)
                  for method in ("pooled", "worst_group")
                  for i, row in enumerate(fit_panel(expression, disease, "target", NEGATIVES, 10,
                                                   method)["features"])]
    wanted = {names.get(row["feature"]) for row in candidates}
    cohorts = read_metadata(metadata)
    counts, results, summary = [], [], []
    for cohort, path in enumerate(workbooks, 1):
        assay, labels, cohort_counts = read_tpm(path, cohorts[str(cohort)], wanted)
        counts.extend(dict(cohort=cohort, group=group, n=n) for group, n in cohort_counts.items())
        for row in candidates:
            name = names.get(row["feature"])
            values = assay.get(name) if unique[name] == 1 else None
            direction = 1 if row["weight"] > 0 else -1
            auc = [None, None]
            if values is not None:
                auc = [x["auc"] for x in evaluate_ranking(
                    [direction * value for value in values], labels, "target", NEGATIVES)]
            results.append(dict(cohort=cohort, method=row["method"],
                                discovery_rank=row["discovery_rank"], feature=row["feature"],
                                mature_name=name, direction=direction,
                                auc_benign=auc[0], auc_borderline=auc[1],
                                mapped=values is not None))
        for method in ("pooled", "worst_group"):
            matched = [x for x in results if x["cohort"] == cohort and
                       x["method"] == method and x["mapped"]]
            summary.append(dict(cohort=cohort, method=method, n_mapped=len(matched),
                                n_both_auc_above_half=sum(min(x["auc_benign"], x["auc_borderline"]) > .5
                                                          for x in matched)))
    provenance = []
    for path in (discovery, platform, metadata, *workbooks):
        with path.open("rb") as handle:
            provenance.append(dict(file=path.name, sha256=file_digest(handle, "sha256").hexdigest()))
    args.output.mkdir()
    for name, rows in dict(cohort_counts=counts, directions=results, summary=summary,
                           provenance=provenance).items():
        with (args.output / f"{name}.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
