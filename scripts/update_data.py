#!/usr/bin/env python3
# Copyright (c) 2026 Florian LAUBSCHER
"""Build static Nucleye JSON files from existing reference-based alignments.

Python 3.9+, standard library only. Does not perform sequence alignment.
"""
from __future__ import annotations

import argparse
from bisect import bisect_left
from contextlib import contextmanager, nullcontext
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile

ROLES = ("F", "P", "R")
IUPAC_BASES = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
               "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
               "H": "ACT", "V": "ACG", "N": "ACGT"}
DNA = set(IUPAC_BASES)
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN-", "TGCAYRSWMKVHDBN-")
SLUG = re.compile(r"[A-Za-z0-9_-]+\Z")
GAP_RUN = re.compile(r"-+")
CANONICAL_RUN = re.compile(r"[ACGT]+\Z")
MIN_DELETION_FLANK = 10


class DataError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise DataError(message)


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def read_json(path):
    def unique_pairs(pairs):
        result = {}
        for key, value in pairs:
            require(key not in result, f"{path}: clé JSON dupliquée {key!r}.")
            result[key] = value
        return result
    try:
        return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_pairs)
    except json.JSONDecodeError as exc:
        raise DataError(f"{path}: JSON invalide ({exc}).") from exc


def read_fasta(path):
    records, current = {}, None
    for line_number, raw in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            header = line[1:].split()
            require(header, f"{path}:{line_number}: identifiant vide.")
            current = header[0]
            require(current not in records, f"{path}: identifiant dupliqué {current}.")
            records[current] = []
        else:
            require(current is not None, f"{path}:{line_number}: séquence avant le premier en-tête.")
            sequence = "".join(line.split()).upper()
            require(set(sequence) <= DNA | {"-"}, f"{path}:{line_number}: alphabet ADN IUPAC ou '-' attendu.")
            records[current].append(sequence)
    records = {key: "".join(chunks) for key, chunks in records.items()}
    require(records and all(records.values()), f"{path}: FASTA vide ou séquence vide.")
    return records


def checked_alignment(path, reference_id, reference):
    alignment = read_fasta(path)
    require(reference_id in alignment, f"{path}: référence {reference_id!r} absente.")
    require(len({len(s) for s in alignment.values()}) == 1, f"{path}: les séquences alignées doivent avoir la même longueur.")
    require(alignment[reference_id].replace("-", "") == reference,
            f"{path}: la référence diffère de reference.fasta (hors gaps).")
    return alignment


def reference_map(aligned_reference):
    """Map alignment columns to 1-based ungapped reference coordinates."""
    position = 0
    coordinates = []
    for base in aligned_reference:
        if base != "-":
            position += 1
            coordinates.append(position)
        else:
            coordinates.append(None)
    return coordinates


def unverified_status(row):
    definition = (row.get("genbank") or {}).get("definition") or ""
    fallback = bool(re.match(r"^\s*UNVERIFIED\s*:", definition, re.I))
    flag = row.get("ncbi_unverified", fallback)
    require(type(flag) is bool, f"{row.get('id', '?')}: ncbi_unverified doit être un booléen.")
    return flag


def alignment_evidence_quality(row, unverified):
    """Treat fragments conservatively and exclude explicitly unreliable assemblies."""
    genbank = row.get("genbank") or {}
    definition = genbank.get("definition") or ""
    notes = (genbank.get("source_qualifiers") or {}).get("note") or []
    if isinstance(notes, str):
        notes = [notes]
    text = " ".join([definition, *notes])
    if (unverified or re.match(r"^\s*UNVERIFIED\s*:", definition, re.I)
            or row.get("assembly_gaps") or genbank.get("assembly_gaps")
            or (row.get("sequence_processing") or {}).get("assembly_gaps")
            or re.search(r"\b(?:assembly[- ](?:gaps?|breaks?|errors?|arte?facts?)|"
                         r"misassembl(?:y|ed)|scaffold[- ]gaps?|gaps? of unknown (?:size|length)|"
                         r"(?:joined|concatenated) (?:contigs|fragments)|discontiguous|non[- ]contiguous)\b", text, re.I)):
        return None
    complete = re.search(r"\bcomplete genome\b", definition, re.I)
    partial = re.search(r"\b(?:partial|almost|near(?:ly)?|incomplete)\b", definition, re.I)
    return "complete" if complete and not partial else "fragment"


def read_metadata(path, sample_ids):
    data = read_json(path)
    require(isinstance(data, dict) and data.get("schema_version") == 1
            and isinstance(data.get("records"), list), f"{path}: schema_version: 1 et records attendus.")
    metadata = {}
    for row in data["records"]:
        require(isinstance(row, dict) and isinstance(row.get("id"), str) and row["id"], f"{path}: identifiant absent.")
        key = row["id"]
        require(key not in metadata, f"{path}: identifiant dupliqué {key}.")
        require(row.get("collection_date") is None or isinstance(row["collection_date"], str), f"{path}: date invalide pour {key}.")
        loc = row.get("location") or {}
        require(isinstance(loc, dict), f"{path}: lieu invalide pour {key}.")
        for field in ("raw", "country_code", "country", "region", "locality"):
            require(loc.get(field) is None or isinstance(loc[field], str), f"{path}: {key}/{field} doit être un texte ou null.")
        require(loc.get("country_code") is None or re.fullmatch(r"[A-Za-z]{2}", loc["country_code"]), f"{path}: code pays invalide pour {key}.")
        unverified = unverified_status(row)
        metadata[key] = {"id": key, "collection_date": row.get("collection_date"), "location": loc,
                         "origin": row.get("origin", "origine_a_verifier"),
                         "confirmed_deletions": row.get("confirmed_deletions", []),
                         "ncbi_unverified": unverified, "alignment_evidence_quality": alignment_evidence_quality(row, unverified)}
    missing, extra = set(sample_ids) - metadata.keys(), metadata.keys() - set(sample_ids)
    require(not missing and not extra, f"{path}: identifiants différents du FASTA ; absents={sorted(missing)[:10]}, supplémentaires={sorted(extra)[:10]}.")
    return metadata


def read_position_qc(path):
    fields = {"oligo", "position", "evaluables", "mismatches"}
    groups = {}
    try:
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t", strict=True)
            header = reader.fieldnames or []
            require(len(header) == len(fields) and set(header) == fields,
                    f"{path}: colonnes TSV attendues : oligo, position, evaluables, mismatches.")
            for row in reader:
                location = f"{path}:{reader.line_num}"
                require(set(row) == fields and None not in row.values(), f"{location}: quatre champs attendus.")
                oligo = row["oligo"].strip()
                require(oligo, f"{location}: nom d’oligo vide.")
                values = {}
                for key in ("position", "evaluables", "mismatches"):
                    value = row[key].strip()
                    require(re.fullmatch(r"[0-9]+", value), f"{location}: entier positif ou nul attendu pour {key}.")
                    digits = value.lstrip("0") or "0"
                    require(len(digits) <= 16 and int(digits) <= 2**53 - 1,
                            f"{location}: {key} trop grand pour un affichage exact.")
                    values[key] = int(digits)
                position = values["position"]
                require(position >= 1, f"{location}: les positions commencent à 1.")
                require(values["mismatches"] <= values["evaluables"],
                        f"{location}: le nombre de mismatches dépasse le nombre de séquences évaluables.")
                positions = groups.setdefault(oligo, {})
                require(position not in positions, f"{location}: position {position} dupliquée pour {oligo}.")
                positions[position] = values
    except (csv.Error, UnicodeError) as exc:
        raise DataError(f"{path}: TSV UTF-8 invalide ({exc}).") from exc
    require(groups, f"{path}: aucune position dans le bilan.")
    return [{"oligo": oligo, "positions": [positions[n] for n in sorted(positions)]}
            for oligo, positions in sorted(groups.items())]


def read_sets(folder, reference_id, reference):
    config_path = folder / "set.json"
    config = read_json(config_path)
    require(isinstance(config, dict) and config.get("schema_version") == 1, f"{config_path}: schema_version: 1 attendu.")
    require(config.get("id") == folder.name and SLUG.fullmatch(folder.name), f"{config_path}: id doit correspondre au nom du dossier.")
    require(isinstance(config.get("name"), str) and config["name"].strip(), f"{config_path}: nom absent.")
    result = {"id": config["id"], "name": config["name"], "oligos": {}}
    citation = config.get("citation")
    if citation is not None:
        require(isinstance(citation, dict) and all(isinstance(citation.get(key), str) and citation[key].strip()
                for key in ("label", "url")), f"{config_path}: citation invalide (label et url requis).")
        result["citation"] = citation
    if config.get("kind") == "position_report_group":
        require(citation is not None, f"{config_path}: publication du test absente.")
        shared, reports = config.get("shared_primers"), config.get("reports")
        require(isinstance(shared, dict) and set(shared) == {"F", "R"}
                and all(isinstance(v, str) and v.strip() for v in shared.values()),
                f"{config_path}: noms des amorces communes F et R attendus.")
        require(isinstance(reports, list) and reports, f"{config_path}: aucune lecture du multiplex.")
        children = []
        for entry in reports:
            require(isinstance(entry, dict), f"{config_path}: lecture invalide.")
            key, name, probe = (entry.get(k) for k in ("id", "name", "probe"))
            require(isinstance(key, str) and SLUG.fullmatch(key) and isinstance(name, str) and name.strip()
                    and isinstance(probe, str) and probe.strip(), f"{config_path}: identifiant, nom ou sonde invalide.")
            require(key != config["id"], f"{config_path}: la lecture doit avoir un identifiant distinct du groupe.")
            names = {"F": shared["F"], "P": probe, "R": shared["R"]}
            require(len(set(names.values())) == len(ROLES), f"{config_path}: noms d’oligos dupliqués pour {key}.")
            children.append({"id": key, "name": name, "kind": "position_report", "oligo_names": names, "citation": citation})
        return children
    if config.get("kind") in ("position_report", "amplicon_coverage"):
        require(citation is not None, f"{config_path}: publication du test absente.")
        return [{"id": config["id"], "name": config["name"], "kind": "position_report", "citation": citation}]
    require(isinstance(config.get("oligos"), dict) and set(config["oligos"]) == set(ROLES), f"{config_path}: rôles F, P et R attendus.")
    alignment_path = folder / "primers-aligned.fasta"
    alignment = checked_alignment(alignment_path, reference_id, reference)
    coordinates = reference_map(alignment[reference_id])
    used_ids = {reference_id}
    for role in ROLES:
        entry = config["oligos"][role]
        require(isinstance(entry, dict), f"{config_path}: entrée {role} invalide.")
        alignment_id, strand = entry.get("alignment_id"), entry.get("strand")
        require(isinstance(alignment_id, str) and alignment_id in alignment and alignment_id not in used_ids,
                f"{config_path}: alignment_id absent, dupliqué ou inconnu pour {role}.")
        require(strand in ("+", "-"), f"{config_path}: strand '+' ou '-' requis pour {role}.")
        used_ids.add(alignment_id)
        columns = [i for i, b in enumerate(alignment[alignment_id]) if b != "-"]
        require(columns, f"{alignment_path}: oligo {alignment_id} vide.")
        positions = [coordinates[i] for i in columns]
        require(None not in positions, f"{alignment_path}: {role} contient une base dans un gap de référence ; découpage fixe impossible.")
        require(positions == list(range(positions[0], positions[-1] + 1)),
                f"{alignment_path}: {role} ne couvre pas une plage de référence continue.")
        sequence = "".join(alignment[alignment_id][i] for i in columns)
        start, end = positions[0], positions[-1]
        if strand == "-":
            sequence, positions = reverse_complement(sequence), positions[::-1]
        result["oligos"][role] = {
            "name": entry.get("name") or role, "sequence": sequence, "strand": strand,
            "reference_start": start, "reference_end": end, "reference_positions": positions,
        }
        require(isinstance(result["oligos"][role]["name"], str), f"{config_path}: nom invalide pour {role}.")
    require(set(alignment) == used_ids, f"{alignment_path}: lignes supplémentaires non déclarées dans set.json.")
    if config.get("kind") == "pooled_position_report":
        require(citation is not None, f"{config_path}: publication du test absente.")
        require(len({o["name"] for o in result["oligos"].values()}) == len(ROLES),
                f"{config_path}: le nom de chaque oligo doit être distinct.")
        result["kind"] = "pooled_position_report"
    return [result]


def extract_target(aligned_sequence, aligned_reference, oligo, coordinate_columns=None):
    """Return the projected target and alignment insertions between its positions."""
    if coordinate_columns is None:
        coordinate_columns = {pos: i for i, pos in enumerate(reference_map(aligned_reference)) if pos is not None}
    start, end = oligo["reference_start"], oligo["reference_end"]
    columns = [coordinate_columns[p] for p in range(start, end + 1)]
    target = "".join(aligned_sequence[i] for i in columns)
    if oligo["strand"] == "-":
        target = reverse_complement(target)
        columns.reverse()
    insertions = []
    for after, (left, right) in enumerate(zip(columns, columns[1:]), 1):
        lo, hi = min(left, right), max(left, right)
        if hi > lo + 1:
            inserted = aligned_sequence[lo + 1:hi].replace("-", "")
            if inserted:
                if oligo["strand"] == "-":
                    inserted = reverse_complement(inserted)
                insertions.append({"after_position": after, "length": len(inserted), "sequence": inserted})
    return target, insertions


def sequence_bounds(sequence):
    """Observed extent in alignment columns, independent of any primer set."""
    return (len(sequence) - len(sequence.lstrip('-')), len(sequence.rstrip('-')) - 1)


def documented_positions(row, sequence, columns, reference_id, aliases=()):
    """Check curated 1-based reference intervals against this sample's alignment."""
    evidence = row["confirmed_deletions"]
    key = row["id"]
    require(isinstance(evidence, list), f"{key}: confirmed_deletions doit être une liste.")
    positions = set()
    for item in evidence:
        require(isinstance(item, dict) and isinstance(item.get("reference_id"), str)
                and (item["reference_id"] == reference_id or item["reference_id"] in aliases),
                f"{key}: référence des délétions documentées incorrecte.")
        start, end, source = item.get("start"), item.get("end"), item.get("source")
        require(type(start) is int and type(end) is int and 1 <= start <= end <= len(columns)
                and isinstance(source, str) and source.strip(),
                f"{key}: bornes ou source de la délétion documentée invalides.")
        span = range(start, end + 1)
        require(all(sequence[columns[p]] == "-" for p in span),
                f"{key}: la délétion documentée {start}-{end} contredit l’alignement.")
        positions.update(span)
    return positions


def alignment_deletions(sequence, aligned_reference, reference, reference_columns, bounds, quality):
    """Find internally anchored, unambiguously placed gaps relative to the reference."""
    if quality is None:
        return set()
    first, last = bounds
    supported = set()
    for gap in GAP_RUN.finditer(sequence, first, last + 1):
        start = bisect_left(reference_columns, gap.start())
        end = bisect_left(reference_columns, gap.end())
        length = end - start
        if not length or not CANONICAL_RUN.fullmatch(reference[start:end]):
            continue
        # On fragments, long joins need as much exact support on either side as the missing span.
        flank = MIN_DELETION_FLANK if quality == "complete" else max(MIN_DELETION_FLANK, length)
        if start < flank or end + flank > len(reference):
            continue
        if reference[start-1] == reference[end-1] or reference[start] == reference[end]:
            continue  # Moving the gap one base would describe the same aligned sequence.
        left, right = reference[start-flank:start], reference[end:end+flank]
        if not CANONICAL_RUN.fullmatch(left) or not CANONICAL_RUN.fullmatch(right):
            continue
        left_slice = slice(reference_columns[start-flank], gap.start())
        right_slice = slice(gap.end(), reference_columns[end+flank-1] + 1)
        if (sequence[left_slice] != aligned_reference[left_slice]
                or sequence[right_slice] != aligned_reference[right_slice]):
            continue
        if reference.find(left) != reference.rfind(left) or reference.find(right) != reference.rfind(right):
            continue
        supported.update(range(start + 1, end + 1))
    return supported


def target_status(sequence, oligo, columns, bounds, unavailable=False, confirmed=(), observed=()):
    """Distinguish missing ends from internal alignment gaps; follow oligo 5'->3'."""
    first, last = bounds
    statuses = []
    for position in range(oligo['reference_start'], oligo['reference_end'] + 1):
        column = columns[position]
        base = sequence[column]
        status = ('deletion' if position in confirmed else
                  'alignment_deletion' if position in observed else
                  'uncovered' if column < first or column > last else
                  'unavailable' if unavailable else
                  'unknown_gap' if base == '-' else
                  'base' if base in 'ACGT' else 'ambiguous')
        statuses.append(status)
    return statuses[::-1] if oligo['strand'] == '-' else statuses


def complete_profiles(oligos, aligned_reference, samples, columns, bounds, confirmed, observed):
    """Yield profiles whose three oligos contain only resolved bases or supported deletions."""
    for key, sequence in samples.items():
        targets, statuses, insertions = {}, {}, {}
        for role, oligo in oligos.items():
            status = target_status(sequence, oligo, columns, bounds[key],
                                   confirmed=confirmed.get(key, ()), observed=observed.get(key, ()))
            if any(value not in ("base", "deletion", "alignment_deletion") for value in status):
                break
            statuses[role] = status
            targets[role], events = extract_target(sequence, aligned_reference, oligo, columns)
            if events:
                insertions[role] = events
        else:
            yield key, targets, statuses, insertions


def pooled_position_report(oligos, profiles):
    """Count substitutions across the retained triplets before splitting samples into views."""
    series = {role: {"oligo": oligo["name"], "positions": [
        {"position": i, "evaluables": 0, "mismatches": 0} for i in range(1, len(oligo["sequence"]) + 1)
    ]} for role, oligo in oligos.items()}
    evaluated = 0
    for _, targets, _, _ in profiles:
        evaluated += 1
        for role, target in targets.items():
            for base, primer, counts in zip(target, oligos[role]["sequence"], series[role]["positions"]):
                if base in "ACGT":
                    counts["evaluables"] += 1
                    counts["mismatches"] += base not in IUPAC_BASES[primer]
    return {"report_source": "pooled_alignment", "evaluated_sequences": evaluated,
            "qc_by_position": list(series.values())}


def collection_views(config, config_path, metadata):
    """Assign each sample to exactly one catalog entry before per-set coverage filtering."""
    if "views" not in config:
        return {config["id"]: config["name"]}, dict.fromkeys(metadata, config["id"])

    views = config["views"]
    require(isinstance(views, list) and views, f"{config_path}: views doit contenir au moins une vue.")
    names, origin_views = {}, {}
    for view in views:
        require(isinstance(view, dict), f"{config_path}: vue invalide.")
        view_id, name, origins = view.get("id"), view.get("name"), view.get("origins")
        require(isinstance(view_id, str) and SLUG.fullmatch(view_id) and view_id not in names,
                f"{config_path}: identifiant de vue invalide ou dupliqué ({view_id!r}).")
        require(isinstance(name, str) and name.strip(), f"{config_path}: nom de vue absent pour {view_id}.")
        require(isinstance(origins, list) and origins, f"{config_path}: aucune origine pour {view_id}.")
        names[view_id] = name
        for origin in origins:
            require(isinstance(origin, str) and origin.strip() and origin not in origin_views,
                    f"{config_path}: origine invalide ou attribuée plusieurs fois ({origin!r}).")
            origin_views[origin] = view_id

    assignments = {}
    for key, row in metadata.items():
        origin = row["origin"]
        require(isinstance(origin, str) and origin in origin_views,
                f"{config_path}: {key}: aucune vue pour l’origine {origin!r}.")
        assignments[key] = origin_views[origin]
    return names, assignments


def describe_reference(config, sequence):
    """Bind public coordinates to the reference sequence used by the alignment."""
    source_id = config["reference_id"]
    meta = config.get("reference_metadata", {})
    require(isinstance(meta, dict), f"{source_id}: reference_metadata doit être un objet.")
    public_id = meta.get("refseq", source_id)
    require(isinstance(public_id, str) and public_id.strip(), f"{source_id}: identifiant public invalide.")
    if "sha256" in meta:
        require(hashlib.sha256(sequence.encode("ascii")).hexdigest() == meta["sha256"],
                f"{source_id}: reference.fasta diffère de la séquence validée pour {public_id}.")
    reference = {"id": public_id, "length": len(sequence)}
    aliases = {source_id, public_id}
    if "accession" in meta:
        require(isinstance(meta["accession"], str) and meta["accession"].strip(), f"{source_id}: accession invalide.")
        aliases.add(meta["accession"])
    if "regions" in meta:
        regions = meta["regions"]
        require(isinstance(regions, list), f"{source_id}: liste de régions attendue.")
        seen = set()
        for region in regions:
            require(isinstance(region, dict), f"{source_id}: région invalide.")
            key, name, start, end = (region.get(k) for k in ("id", "name", "start", "end"))
            require(isinstance(key, str) and SLUG.fullmatch(key) and key not in seen
                    and isinstance(name, str) and name.strip()
                    and type(start) is int and type(end) is int and 1 <= start <= end <= len(sequence),
                    f"{source_id}: identifiant ou bornes de région invalides ({key!r}).")
            seen.add(key)
        reference["regions"] = regions
    return reference, aliases


def build_virus(folder):
    config_path = folder / "virus.json"
    config = read_json(config_path)
    require(isinstance(config, dict) and config.get("schema_version") == 1, f"{config_path}: schema_version: 1 attendu.")
    require(config.get("id") == folder.name and SLUG.fullmatch(folder.name), f"{config_path}: id doit correspondre au nom du dossier.")
    require(isinstance(config.get("name"), str) and config["name"].strip(), f"{config_path}: nom absent.")
    reference_id = config.get("reference_id")
    require(isinstance(reference_id, str) and reference_id, f"{config_path}: reference_id absent.")
    reference_path, alignment_path, metadata_path = (folder / name for name in ("reference.fasta", "alignment.fasta", "metadata.json"))
    references = read_fasta(reference_path)
    require(set(references) == {reference_id}, f"{reference_path}: exactement une référence, {reference_id!r}, attendue.")
    reference = references[reference_id]
    require("-" not in reference, f"{reference_path}: référence non alignée sans gaps attendue.")
    alignment = checked_alignment(alignment_path, reference_id, reference)
    samples = {key: seq for key, seq in alignment.items() if key != reference_id}
    require(samples, f"{alignment_path}: aucune séquence hors référence.")
    metadata = read_metadata(metadata_path, samples)
    folders = sorted(p.parent for p in folder.glob("*/set.json"))
    require(folders, f"{folder}: aucun dossier de set contenant set.json.")
    reference_info, reference_aliases = describe_reference(config, reference)
    names, assignments = collection_views(config, config_path, metadata)
    catalogs = [{"id": view_id, "name": name, "reference": reference_info, "sets": [],
                 "last_updated": config.get("last_updated")} for view_id, name in names.items()]
    for catalog in catalogs:
        if catalog["id"] != folder.name:
            catalog["source_id"] = folder.name
    columns = {pos: i for i, pos in enumerate(reference_map(alignment[reference_id])) if pos is not None}
    bounds = {key: sequence_bounds(seq) for key, seq in samples.items()}
    confirmed = {key: documented_positions(metadata[key], sequence, columns, reference_info["id"], reference_aliases)
                 for key, sequence in samples.items() if metadata[key]["confirmed_deletions"] != []}
    reference_columns = list(columns.values())
    observed = {key: alignment_deletions(sequence, alignment[reference_id], reference, reference_columns,
                                         bounds[key], metadata[key]["alignment_evidence_quality"])
                for key, sequence in samples.items()}
    outputs = []
    def add_outputs(primer_set, payloads):
        set_id = primer_set["id"]
        for catalog in catalogs:
            view_id = catalog["id"]
            relative_path = f"{view_id}/{set_id}/data.json"
            payload = payloads[view_id]
            data = {"schema_version": 1, "virus_id": view_id, "reference": reference_info,
                    "coordinate_system": "1-based-inclusive", "set": primer_set, **payload}
            outputs.append((folder.parent / relative_path, data))
            catalog["sets"].append({"id": set_id, "name": primer_set["name"], "file": relative_path})

    sets, seen_ids = [], set()
    source_ids = {set_folder.name for set_folder in folders}
    for set_folder in folders:
        for primer_set in read_sets(set_folder, reference_id, reference):
            key = primer_set["id"]
            require(key not in seen_ids and (key == set_folder.name or key not in source_ids),
                    f"{set_folder}/set.json: identifiant de set dupliqué ou déjà utilisé par un dossier source ({key}).")
            seen_ids.add(key)
            sets.append(primer_set)
    default_set = config.get("default_set")
    if default_set is not None:
        require(isinstance(default_set, str) and default_set in seen_ids,
                f"{config_path}: set par défaut inconnu ({default_set!r}).")
    for primer_set in sorted(sets, key=lambda item: (
        item["id"] != default_set, item.get("kind") in ("position_report", "pooled_position_report")
    )):
        if primer_set.get("kind") == "position_report":
            payloads = {view: {} for view in names}
            qc_path = folder / primer_set["id"] / "qc-par-position.tsv"
            if qc_path.exists():
                report = read_position_qc(qc_path)
                if "oligo_names" in primer_set:
                    require(all(series["oligo"] in primer_set["oligo_names"].values() for series in report),
                            f"{qc_path}: le bilan contient un oligo étranger à cette lecture.")
                for payload in payloads.values():
                    payload["qc_by_position"] = report
            add_outputs(primer_set, payloads)
            continue
        profiles = complete_profiles(primer_set["oligos"], alignment[reference_id], samples, columns, bounds, confirmed, observed)
        if primer_set.get("kind") == "pooled_position_report":
            report = pooled_position_report(primer_set["oligos"], profiles)
            descriptor = {"id": primer_set["id"], "name": primer_set["name"],
                          "citation": primer_set["citation"], "kind": "position_report"}
            add_outputs(descriptor, {view: report for view in names})
            continue
        records_by_view = {view_id: [] for view_id in names}
        for sample_id, targets, statuses, insertions in profiles:
            # The full source annotations stay in metadata.json, shared by all sets.
            source = metadata[sample_id]
            location = source.get('location') or {}
            row = {"id": sample_id, "collection_date": source.get('collection_date'),
                   "ncbi_unverified": source['ncbi_unverified'],
                   "location": {key: location[key] for key in ('raw', 'country', 'country_code', 'region', 'locality') if key in location},
                   "targets": {primer_set["id"]: targets}, "target_status": statuses}
            if insertions:
                row["target_insertions"] = insertions
            if confirmed.get(sample_id):
                row["confirmed_deletions"] = [
                    {**annotation, "reference_id": reference_info["id"]}
                    for annotation in source["confirmed_deletions"]
                ]
            records_by_view[assignments[sample_id]].append(row)
        add_outputs(primer_set, {view: {"records": rows} for view, rows in records_by_view.items()})
    return catalogs, outputs


def atomic_write_json(path, value):
    encoded = (json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    temporary = None
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=path.parent, prefix=".nucleye-", delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(encoded)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def merge_catalog(path, source_id, fresh):
    registry = read_json(path)
    require(isinstance(registry, dict) and registry.get("schema_version") == 1
            and isinstance(registry.get("viruses"), list), f"{path}: catalogue de version 1 attendu.")
    seen, retained = set(), []
    position = None
    fresh_ids = {entry["id"] for entry in fresh}
    for entry in registry["viruses"]:
        require(isinstance(entry, dict), f"{path}: entrée de catalogue invalide.")
        view_id = entry.get("id")
        require(isinstance(view_id, str) and SLUG.fullmatch(view_id) and view_id not in seen,
                f"{path}: identifiant de virus absent, invalide ou dupliqué ({view_id!r}).")
        seen.add(view_id)
        reference, sets = entry.get("reference"), entry.get("sets")
        require(isinstance(entry.get("name"), str) and entry["name"].strip()
                and isinstance(reference, dict) and isinstance(reference.get("id"), str) and reference["id"].strip()
                and type(reference.get("length")) is int and reference["length"] > 0,
                f"{path}: nom ou référence invalide pour {view_id}.")
        require(isinstance(sets, list) and (sets or entry.get("sequence_inventory") == f"{view_id}/sequence-inventory.json"),
                f"{path}: sets absents ou invalides pour {view_id}.")
        set_ids = set()
        for item in sets:
            set_id = item.get("id") if isinstance(item, dict) else None
            require(isinstance(set_id, str) and SLUG.fullmatch(set_id) and set_id not in set_ids
                    and isinstance(item.get("name"), str) and item["name"].strip()
                    and item.get("file") == f"{view_id}/{set_id}/data.json",
                    f"{path}: set invalide pour {view_id} ({set_id!r}).")
            set_ids.add(set_id)
        owner = entry.get("source_id", view_id)
        require(isinstance(owner, str) and SLUG.fullmatch(owner), f"{path}: source invalide pour {view_id}.")
        if owner == source_id:
            if position is None:
                position = len(retained)
        else:
            require(view_id not in fresh_ids and owner not in fresh_ids,
                    f"{path}: identifiant déjà utilisé par une autre source ({view_id}, source {owner}).")
            retained.append(entry)
    if position is None:
        position = len(retained)
    retained[position:position] = fresh
    return {**registry, "viruses": retained}


@contextmanager
def catalog_write_lock(data_dir):
    """Serialize registry merges and writes from different source rebuilds."""
    if os.name == "nt":
        import msvcrt
        with (data_dir / ".nucleye-build.lock").open("a+b") as handle:
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
            yield
    else:
        import fcntl
        descriptor = os.open(data_dir, os.O_RDONLY)
        try:
            fcntl.flock(descriptor, fcntl.LOCK_EX)
            yield
        finally:
            os.close(descriptor)


def run(data_dir, check=False, virus=None):
    folders = sorted(p.parent for p in data_dir.glob("*/virus.json"))
    require(folders, f"{data_dir}: aucun dossier de virus contenant virus.json.")
    viruses, outputs = [], []
    source_ids = {folder.name for folder in folders}
    if virus is not None:
        require(virus in source_ids, f"{data_dir}: aucune source virus.json pour {virus!r}.")
        folders = [data_dir / virus]
    published = set()
    # Validate every input before replacing any generated file. Catalog last.
    for folder in folders:
        catalogs, virus_outputs = build_virus(folder)
        for catalog in catalogs:
            view_id = catalog["id"]
            require(view_id not in published and (view_id == folder.name or view_id not in source_ids),
                    f"{folder}: conflit d’identifiant de virus ou de vue ({view_id!r}).")
            published.add(view_id)
        viruses.extend(catalogs)
        outputs.extend(virus_outputs)
    registry_path = data_dir / "viruses.json"
    with nullcontext() if check else catalog_write_lock(data_dir):
        registry = merge_catalog(registry_path, virus, viruses) if virus is not None else {"schema_version": 1, "viruses": viruses}
        if not check:
            for path, data in outputs:
                atomic_write_json(path, data)
            atomic_write_json(registry_path, registry)
    for path, data in outputs:
        if data["set"].get("kind") == "position_report":
            count = len(data.get("qc_by_position", []))
            status = f"bilan disponible pour {count} oligo(s)" if count else "bilan par position absent"
            print(f"{path.relative_to(data_dir)} : {status}.")
            continue
        with_insertions = sum(bool(row.get("target_insertions")) for row in data["records"])
        print(f"{path.relative_to(data_dir)} : {len(data['records'])} séquences, {with_insertions} avec une zone contenant une insertion.")
    print(f"{'Validation terminée' if check else 'JSON mis à jour'} : {len(viruses)} virus, {len(outputs)} sets.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parents[1] / "data")
    parser.add_argument("--virus", help="Reconstruire uniquement cette source et ses vues dans le catalogue existant.")
    parser.add_argument("--check", action="store_true", help="Valider les sources sans écrire les JSON.")
    args = parser.parse_args()
    try:
        run(args.data_dir.resolve(), args.check, args.virus)
    except (DataError, OSError) as exc:
        print(f"Erreur : {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
