#!/usr/bin/env python3
# ver 0.0.1
# Susan Ott
"""Name and annotate refined VDJ-Insights report rows.

V/D/J rows are matched against the VDJ-Insights library. Constant rows are
grouped into genomic constant parts, compared with exon-spliced IMGT alleles,
and annotated with per-exon alignment statistics.

Report target sequences are kept in their existing orientation. For a
negative-strand constant part, library exon order is reversed and every
library exon is reverse-complemented before alignment and Excel export.
"""

from __future__ import annotations

import argparse
import re
from difflib import SequenceMatcher
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


COMP = str.maketrans("ACGT", "TGCA")
MATCH, MISMATCH, GAP_OPEN, GAP_EXTEND = 2, -3, -5, -2
NEG_INF = -1e9

def revcomp(seq):
    """Return the reverse complement of an A/C/G/T sequence."""
    return seq.translate(COMP)[::-1]


def align_global(query, subject):
    """Globally align two sequences with affine gap penalties."""
    n, m = len(query), len(subject)
    M = np.full((n + 1, m + 1), NEG_INF)
    X = np.full((n + 1, m + 1), NEG_INF)
    Y = np.full((n + 1, m + 1), NEG_INF)
    M[0, 0] = 0
    for i in range(1, n + 1):
        X[i, 0] = M[i, 0] = GAP_OPEN + GAP_EXTEND * (i - 1)
    for j in range(1, m + 1):
        Y[0, j] = M[0, j] = GAP_OPEN + GAP_EXTEND * (j - 1)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            score = MATCH if query[i - 1] == subject[j - 1] else MISMATCH
            M[i, j] = max(M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1]) + score
            X[i, j] = max(M[i - 1, j] + GAP_OPEN, X[i - 1, j] + GAP_EXTEND)
            Y[i, j] = max(M[i, j - 1] + GAP_OPEN, Y[i, j - 1] + GAP_EXTEND)
    i, j = n, m
    state = max({"M": M[i, j], "X": X[i, j], "Y": Y[i, j]}, key={"M": M[i, j], "X": X[i, j], "Y": Y[i, j]}.get)
    aq, ass = [], []
    while i or j:
        if i == 0: state = "Y"
        elif j == 0: state = "X"
        if state == "M":
            aq.append(query[i - 1]); ass.append(subject[j - 1]); i -= 1; j -= 1
            vals = {"M": M[i, j], "X": X[i, j], "Y": Y[i, j]}
            state = max(vals, key=vals.get)
        elif state == "X":
            aq.append(query[i - 1]); ass.append("-")
            pm, px = M[i - 1, j] + GAP_OPEN, X[i - 1, j] + GAP_EXTEND
            i -= 1; state = "M" if pm >= px else "X"
        else:
            aq.append("-"); ass.append(subject[j - 1])
            pm, py = M[i, j - 1] + GAP_OPEN, Y[i, j - 1] + GAP_EXTEND
            j -= 1; state = "M" if pm >= py else "Y"
    return "".join(reversed(aq)), "".join(reversed(ass))


def stats(aq, ass):
    """Calculate mismatch, indel, BTOP, and identity metrics."""
    mismatches = insertions = deletions = 0
    parts, run = [], 0
    for q, s in zip(aq, ass):
        if q == s:
            run += 1; continue
        if run: parts.append(str(run)); run = 0
        if q == "-": deletions += 1; parts.append("-" + s)
        elif s == "-": insertions += 1; parts.append(q + "-")
        else: mismatches += 1; parts.append(q + s)
    if run: parts.append(str(run))
    length = len(aq)
    differences = mismatches + insertions + deletions
    return {"Mismatches": mismatches, "Insertions": insertions, "Deletions": deletions,
            "SNPs": mismatches, "BTOP": "".join(parts) or str(length),
            "% identity": round(100 * (length - differences) / length, 3) if length else 0,
            "% Mismatches of total alignment": round(100 * differences / length, 6) if length else 0}


def kmer_set(seq, k=8):
    return {seq[i:i + k] for i in range(len(seq) - k + 1)} if len(seq) >= k else {seq}


def prefilter(query, candidates_list, top_n=25):
    """Shortlist candidates before the expensive affine-gap alignment."""
    qkmers = kmer_set(query)
    scored = []
    for name, subject in candidates_list:
        if abs(len(subject) - len(query)) > max(15, .4 * len(query)):
            continue
        scored.append((len(qkmers & kmer_set(subject)), name, subject))
    if not scored:
        scored = [(SequenceMatcher(None, query, subject).quick_ratio(), name, subject)
                  for name, subject in candidates_list]
    scored.sort(key=lambda item: (-item[0], item[1]))
    return [(name, subject) for _, name, subject in scored[:top_n]]


def load_library(path):
    """Load a FASTA library keyed by the first header token."""
    records, name, seq = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None: records[name] = "".join(seq).upper()
            name, seq = line[1:].split()[0], []
        elif line.strip(): seq.append(line.strip())
    if name is not None: records[name] = "".join(seq).upper()
    return records


def load_constant_records(path):
    """Load IMGT constant-region exon FASTA and splice exons per allele.

    Some IMGT downloads are RTF-wrapped despite the .fasta suffix; stripping
    RTF control text here keeps the workflow usable with both plain FASTA and
    that export format. Both expanded IMGT headers (with an accession before
    the allele) and compact headers such as ``>TRGC1|EX1|`` are supported.
    Exons are returned in numerical EX order.
    """
    text = path.read_text(errors="replace")
    text = text.replace("\\par", "\n").replace("\\", "")
    records = {}
    current, sequence = None, []

    def flush():
        if current is None:
            return
        # The exon label is retained only for ordering.  The sequence list is
        # still exposed as one sequence per exon to the naming logic.
        records.setdefault(current, []).append((flush.exon_order, "".join(sequence).replace("-", "")))

    for line in text.splitlines():
        line = line.strip().strip("{}").strip()
        if line.startswith(">"):
            flush()
            fields = line[1:].split("|")
            # IMGT headers usually contain an accession, allele, species, and
            # exon field.  The compact macaque library instead uses
            # ``>TRGC1|EX1|``.  Find the allele and exon fields by pattern so
            # both layouts are supported.
            allele = next(
                (field.strip() for field in fields
                 if re.fullmatch(r"(?:TR|IG)[A-Z0-9]+(?:\*[0-9]+)?", field.strip(), re.I)),
                None,
            )
            exon = next(
                (field.strip().upper() for field in fields
                 if re.fullmatch(r"EX[0-9]+[A-Z0-9_]*", field.strip(), re.I)),
                "EX999999",
            )
            current = allele or (fields[1].strip() if len(fields) > 1 else fields[0].split()[0])
            match = re.search(r"EX(\d+)", exon)
            flush.exon_order = (int(match.group(1)) if match else 999999, exon)
            sequence = []
        else:
            seq = re.sub(r"[^A-Za-z-]", "", line)
            if seq:
                sequence.append(seq)
    flush()
    return {
        name: [sequence.upper() for _, sequence in sorted(parts, key=lambda item: item[0])]
        for name, parts in records.items()
    }


def load_constant_library(path):
    """Return exon-spliced constant sequences keyed by IMGT allele."""
    return {name: "".join(parts) for name, parts in load_constant_records(path).items()}


def short_imgt_name(name):
    """Equivalent to VDJ-Insights fetch_prefix for a constant allele."""
    matches = re.findall(r"(?:TR|IG)[A-Z0-9]+\*[0-9]+", str(name))
    return matches[0] if matches else str(name)


def clean_sequence(value):
    """Return an uppercase nucleotide sequence without alignment gaps."""
    return re.sub(r"[^ACGTN]", "", str(value).upper())


def orient_constant_library_exons(exons, negative_strand, exon_count=None):
    """Orient library exons to match report order and strand.

    IMGT records are stored in transcript order. Report rows are ordered by
    genomic coordinate, so negative-strand parts need exon-order reversal and
    reverse complementation.
    """
    selected = list(exons if exon_count is None else exons[:exon_count])
    if negative_strand:
        selected.reverse()
        selected = [revcomp(clean_sequence(exon)) for exon in selected]
    else:
        selected = [clean_sequence(exon) for exon in selected]
    return selected


def match_constant_exons(target_exons, library_exons):
    """Map observed constant exons onto the best ordered library exons.

    A target may contain fewer exons than the reference allele.  Every
    possible order-preserving mapping is evaluated, allowing an absent
    reference exon to be represented explicitly instead of forcing the next
    target exon onto the wrong reference exon.
    """
    if not target_exons or not library_exons:
        return [], list(range(len(library_exons)))
    if len(target_exons) > len(library_exons):
        mapping = list(range(len(target_exons)))
        return mapping, []

    best = None
    for mapping in combinations(range(len(library_exons)), len(target_exons)):
        metrics = [stats(*align_global(target, library_exons[index]))
                   for target, index in zip(target_exons, mapping)]
        total_identity = sum(item["% identity"] for item in metrics)
        total_difference = sum(
            item["Mismatches"] + item["Insertions"] + item["Deletions"]
            for item in metrics
        )
        candidate = (total_identity, -total_difference, tuple(-index for index in mapping), mapping)
        if best is None or candidate > best[0]:
            best = (candidate, mapping)
    mapping = list(best[1])
    missing = [index for index in range(len(library_exons)) if index not in mapping]
    return mapping, missing


def merged_target_with_missing_exons(target_exons, library_exons, mapping):
    """Build a display sequence with explicit missing-exon markers."""
    target_by_library_index = {
        library_index: target_exons[target_index]
        for target_index, library_index in enumerate(mapping)
        if target_index < len(target_exons)
    }
    parts = []
    for index in range(len(library_exons)):
        parts.append(target_by_library_index.get(index, f"[EX{index + 1}_missing]"))
    return "".join(parts)


def apply_constant_naming(df, constant_library, constant_exons=None):
    """Name constant parts using exon-aware, strand-aware matching.

    Missing reference exons are represented by markers such as
    ``[EX2_missing]`` in ``Target constant merged sequence``. The marker is
    display metadata only; per-exon alignment statistics use nucleotides.
    """
    if not constant_library or "Segment" not in df.columns:
        return df
    for column in ("Target constant merged sequence", "Library constant merged sequence"):
        if column not in df.columns:
            df[column] = pd.NA
    c_mask = df["Segment"].astype(str).str.upper().eq("C")
    c_rows = df[c_mask].copy()
    if c_rows.empty:
        return df

    def constant_family(value):
        """Keep the allele number, but remove exon/novel suffixes."""
        value = str(value).upper()
        value = re.sub(r"[-_]LIKE(?:_\d+)?$", "", value)
        value = re.sub(r"_\d+$", "", value)
        return value

    c_rows["_constant_family"] = c_rows.apply(
        lambda row: constant_family(row.get("Library name") or row.get("Target name")), axis=1
    )
    # Separate repeated constant loci of the same family. Exons within one
    # locus are close in the extracted region; a larger genomic jump denotes
    # the next constant part. This also supports samples with 2, 3, or more
    # constant parts without assuming a fixed exon count.
    c_rows["_part_group"] = ""
    family_columns = [c for c in ["Sample", "Region", "_constant_family"] if c in c_rows.columns]
    for _, family_group in c_rows.groupby(family_columns, dropna=False, sort=False):
        ordered = family_group.sort_values("Start coord", kind="stable")
        part = 0
        previous_end = None
        for index, row in ordered.iterrows():
            if previous_end is not None and float(row["Start coord"]) - float(previous_end) > 10000:
                part += 1
            c_rows.loc[index, "_part_group"] = str(part)
            previous_end = row["End coord"]
    group_columns = [c for c in ["Sample", "Region", "_constant_family", "_part_group"] if c in c_rows.columns]

    resolved_constant_groups = []
    for _, group in c_rows.groupby(group_columns, dropna=False, sort=False):
        group = group.sort_values("Start coord", kind="stable") if "Start coord" in group else group
        strand = str(group["Strand"].iloc[0]).strip() if "Strand" in group.columns else "+"
        minus_strand = strand.startswith("-")
        ordered_indices = list(group.index)
        raw_target_exons = {
            index: clean_sequence(df.loc[index, "Target sequence"])
            for index in ordered_indices
        }
        # Target sequences in the report are already in their intended
        # display orientation.  Do not rewrite them.  On the negative strand
        # the library is the side that must be reverse-complemented before
        # comparison.
        target_exons = [raw_target_exons[index] for index in ordered_indices]
        query = "".join(target_exons)
        if not query:
            continue
        family = str(group["_constant_family"].iloc[0]).upper()
        exon_count = len(group)
        candidate_names = [
            name for name in (constant_exons or constant_library)
            if name.upper().startswith(family)
        ]
        if not candidate_names:
            candidate_names = list(constant_exons or constant_library)

        hits = []
        for name in candidate_names:
            if constant_exons:
                library_exons = orient_constant_library_exons(
                    constant_exons[name], minus_strand
                )
            else:
                sequence = constant_library[name]
                library_exons = [sequence if not minus_strand else revcomp(sequence)]
            mapping, missing = match_constant_exons(target_exons, library_exons)
            exon_metrics = [
                stats(*align_global(target, library_exons[library_index]))
                for target, library_index in zip(target_exons, mapping)
                if library_index < len(library_exons)
            ]
            total_identity = sum(item["% identity"] for item in exon_metrics)
            total_difference = sum(
                item["Mismatches"] + item["Insertions"] + item["Deletions"]
                for item in exon_metrics
            )
            hits.append((
                total_identity,
                -total_difference,
                -len(missing),
                -len(library_exons),
                name,
                library_exons,
                mapping,
                missing,
                exon_metrics,
            ))

        (
            _, _, _, _, library_name, library_exons, mapping, missing,
            exon_metrics,
        ) = max(hits, key=lambda item: item[:4] + (item[4],))
        library_sequence = "".join(library_exons)
        target_display = merged_target_with_missing_exons(
            target_exons, library_exons, mapping
        )
        known_exons = bool(exon_metrics) and all(
            item["% identity"] == 100 for item in exon_metrics
        )
        exact = known_exons and not missing and len(query) == len(library_sequence)
        short_name = short_imgt_name(library_name)
        resolved_name = short_name if known_exons else f"{short_name}-like"
        indices = group.index
        df.loc[indices, "Target name"] = resolved_name
        df.loc[indices, "Library name"] = library_name
        df.loc[indices, "Short name"] = resolved_name
        df.loc[indices, "Target constant merged sequence"] = target_display
        df.loc[indices, "Library constant merged sequence"] = library_sequence
        # The name is selected using the merged constant part, but report
        # alignment metrics per exon, matching the original annotation logic.
        # Rows remain in report/genomic order.  On the negative strand the
        # library exon order is reversed as well as reverse-complemented, so
        # each report exon is compared with the corresponding library exon.
        for exon_number, index in enumerate(ordered_indices):
            target_exon = clean_sequence(df.loc[index, "Target sequence"])
            if exon_number < len(mapping) and mapping[exon_number] < len(library_exons):
                library_exon = library_exons[mapping[exon_number]]
            else:
                library_exon = target_exon
            aq, ass = align_global(target_exon, library_exon)
            exon_stats = stats(aq, ass)
            df.loc[index, "Library sequence"] = ass.replace("-", "")
            for key, value in exon_stats.items():
                df.loc[index, key] = value
        resolved_constant_groups.append({
            "indices": indices,
            "base": short_name,
            "exact": exact,
            "novel": not known_exons,
            "target": target_display,
        })

    # Distinct novel merged sequences sharing one IMGT allele receive stable
    # names. The first is -like, then -like_2, -like_3, ... .
    by_base = {}
    for item in resolved_constant_groups:
        if item["novel"]:
            by_base.setdefault(item["base"], []).append(item)
    for base, items in by_base.items():
        unique_targets = list(dict.fromkeys(item["target"] for item in items))
        for item in items:
            suffix_index = unique_targets.index(item["target"])
            name = f"{base}-like" if suffix_index == 0 else f"{base}-like_{suffix_index + 1}"
            df.loc[item["indices"], "Target name"] = name
            df.loc[item["indices"], "Short name"] = name
    return df


def segment_letter(name):
    return name[3] if len(name) >= 4 and name[:2] == "TR" and name[2] in "ABGD" else None


def candidates(query, segment, index):
    result = []
    for orientation, q in (("+", query), ("-", revcomp(query))):
        for name, subject in prefilter(q, index.get(segment, [])):
            aq, ass = align_global(q, subject)
            result.append({"name": name, "orientation": orientation, "stats": stats(aq, ass)})
    return sorted(result, key=lambda x: (
        not (str(segment) in x["name"]),
        -x["stats"]["% identity"],
        x["stats"]["Mismatches"] + x["stats"]["Insertions"] + x["stats"]["Deletions"],
        x["name"],
    ))


LIKE_RE = re.compile(r"^(.*)-like(?:_(\d+))?$")


def uppercase_sequences(df):
    """Normalize nucleotide sequence columns without changing missing values."""
    for column in ("Target sequence", "Library sequence"):
        if column in df.columns:
            df[column] = df[column].map(
                lambda value: value.upper().replace("-", "") if column == "Library sequence" and isinstance(value, str)
                else (value.upper() if isinstance(value, str) else value)
            )
    return df


def apply(df, library, added_mask=None):
    df = uppercase_sequences(df.copy())
    index = {}
    exact = {}
    reverse = {}
    for name, seq in library.items():
        index.setdefault(segment_letter(name), []).append((name, seq))
        exact.setdefault(seq, name); reverse.setdefault(revcomp(seq), name)
    groups = {}
    existing_df = df if added_mask is None else df[~added_mask]
    for name, seq in zip(existing_df.get("Target name", ""), existing_df.get("Target sequence", "")):
        match = LIKE_RE.match(str(name))
        if match: groups.setdefault(match.group(1), []).append({"name": name, "seq": str(seq).upper(), "counter": int(match.group(2)) if match.group(2) else None})
    mapping = df["Mapping tool"].astype(str).str.lower() if "Mapping tool" in df else pd.Series("blastn", index=df.index)
    eligible = mapping.isin(["blastn", "needle"])
    # Re-evaluate every BLAST/Needle row with a sequence. apply_decisions_excel
    # may pre-populate placeholder names such as TRGJ1*02 or TRGJ1*02D; those
    # names must not prevent library-based naming and metric calculation.
    added = eligible & df["Target sequence"].notna() & df["Target sequence"].astype(str).str.strip().ne("")
    candidate_cache = {}
    for i, row in df[added].iterrows():
        query = str(row["Target sequence"]).replace("-", "").upper()
        name = exact.get(query); orientation = "+" if name else None
        if not name: name = reverse.get(query); orientation = "-" if name else None
        cache_key = (query, str(row["Segment"]))
        if name:
            # Exact matches do not need a full library scan. This is a major
            # speedup for refined reports containing many known segments.
            exact_subject = library[name]
            exact_query = query if orientation == "+" else revcomp(query)
            eaq, eas = align_global(exact_query, exact_subject)
            hits = [{"name": name, "orientation": orientation, "stats": stats(eaq, eas)}]
        else:
            if cache_key not in candidate_cache:
                candidate_cache[cache_key] = candidates(query, row["Segment"], index) if row["Segment"] in index else []
            hits = candidate_cache[cache_key]
        if not name and not hits: continue
        library_name = name or hits[0]["name"]
        if not name:
            hit = hits[0]; orientation = hit["orientation"]
            existing = groups.setdefault(library_name, [])
            same = next((x["name"] for x in existing if x["seq"] == query), None)
            if same: name = same
            elif not existing: name = f"{library_name}-like"; existing.append({"name": name, "seq": query, "counter": None})
            else:
                # VDJ-Insights initially gives every distinct novel sequence
                # the bare -like name.  It adds _1, _2, ... afterward within
                # each Library name group.
                name = f"{library_name}-like"; existing.append({"name": name, "seq": query, "counter": None})
        subject = library[library_name]
        q = query if orientation == "+" else revcomp(query)
        aq, ass = align_global(q, subject)
        st = stats(aq, ass)
        if orientation == "-": ass = ass.translate(str.maketrans("ACGT-", "TGCA-"))[::-1]
        df.loc[i, "Target name"] = name
        df.loc[i, "Library name"] = library_name
        df.loc[i, "Short name"] = name
        df.loc[i, "Library sequence"] = ass.replace("-", "")
        for key, value in st.items(): df.loc[i, key] = value
        if hits:
            distance = st["Mismatches"] + st["Insertions"] + st["Deletions"]
            similar = sorted({h["name"] for h in hits if h["name"] != library_name and h["stats"]["Mismatches"] + h["stats"]["Insertions"] + h["stats"]["Deletions"] <= distance + 1})
            df.loc[i, "Similar references"] = ", ".join(similar) if similar else None
    # Match VDJ-Insights' add_suffix_to_short_name(): novel sequences sharing
    # a library reference receive deterministic _1, _2, ... suffixes on both
    # Target name and Short name.
    for library_name, group in df.groupby("Library name", dropna=True):
        novel = group[group["Target name"].astype(str).str.startswith(f"{library_name}-like")]
        sequences = list(dict.fromkeys(novel["Target sequence"].astype(str)))
        if len(sequences) > 1:
            suffix = {
                seq: "" if n == 0 else f"_{n + 1}"
                for n, seq in enumerate(sequences)
            }
            for i in novel.index:
                suffix_value = suffix[str(df.loc[i, "Target sequence"])]
                base = str(df.loc[i, "Target name"]).split("_")[0]
                df.loc[i, "Target name"] = base + suffix_value
                df.loc[i, "Short name"] = base + suffix_value
    return df


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--original", type=Path,
                        help="Original VDJ-Insights report, used to build comparison tabs")
    parser.add_argument("--library", required=True, type=Path)
    parser.add_argument("--constant-library", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    for label, path in (("input workbook", args.input), ("library", args.library)):
        if not path.is_file():
            parser.error(f"{label} does not exist: {path}")
    if args.original and not args.original.is_file():
        parser.error(f"original workbook does not exist: {args.original}")
    if args.constant_library and not args.constant_library.is_file():
        parser.error(f"constant library does not exist: {args.constant_library}")
    sheets = pd.read_excel(args.input, sheet_name=None)
    first = list(sheets)[0]
    updated = sheets[first]
    added_mask = None
    original = None
    key_columns = ["Sample", "Region", "Segment", "Start coord", "End coord", "Strand", "Contig"]
    if args.original:
        original = pd.read_excel(args.original)
        if all(c in updated.columns and c in original.columns for c in key_columns):
            original_keys = set(map(tuple, original[key_columns].astype(str).to_numpy()))
            updated_keys = updated[key_columns].astype(str).apply(tuple, axis=1)
            added_mask = ~updated_keys.isin(original_keys)
    updated = apply(updated, load_library(args.library), added_mask)
    if args.constant_library and args.constant_library.exists():
        records = load_constant_records(args.constant_library)
        spliced = {name: "".join(parts) for name, parts in records.items()}
        updated = apply_constant_naming(updated, spliced, records)
    if original is not None and added_mask is not None:
        original_keys = set(map(tuple, original[key_columns].astype(str).to_numpy()))
        updated_keys = updated[key_columns].astype(str).apply(tuple, axis=1)
        added = updated[~updated_keys.isin(original_keys)].copy()
        removed_keys = ~original[key_columns].astype(str).apply(tuple, axis=1).isin(set(map(tuple, updated[key_columns].astype(str).to_numpy())))
        removed = original[removed_keys].copy()
        sheets = {
            "Updated annotation report": updated,
            "Added annotations": added,
            "Removed annotations": removed,
        }
    else:
        sheets[first] = updated
    for name in sheets:
        sheets[name] = uppercase_sequences(sheets[name])
    with pd.ExcelWriter(args.output, engine="openpyxl") as writer:
        for name, sheet in sheets.items(): sheet.to_excel(writer, sheet_name=name[:31], index=False)
    print(f"Saved named workbook: {args.output}")


if __name__ == "__main__": main()
