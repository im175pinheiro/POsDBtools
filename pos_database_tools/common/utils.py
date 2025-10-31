"""
Common utility functions for data processing and manipulation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This module provides essential utilities for the POsDBtools platform, including
JSON file handling, genomic coordinate parsing, vcf shorthand generation,
and nested data structure processing.

Note: Some functions in this module are not utilized in the current public demo
but remain available for handling different source data structures, particularly
when working with JSON files.
"""

import re
import json
from pathlib import Path

from ..tools import shared_log

def empty_to_none(value):
    """
    Converts an empty string to None.
    Useful for cleaning data and ensuring consistency in the database.
    """
    return None if value=='' or value=='.' else value

def safe_load_json(filepath):
    """
    Safely loads and parses a JSON file, handling empty, corrupted, or wrongly structured files.

    Ensures robust error handling for various file issues during data import.

    Args:
        filepath (Path or str): Path to the .json file.

    Returns:
        list or None: Parsed JSON content as a list, or None if invalid, empty, or corrupted.
    """

    try:
        with open(filepath, 'rb') as f: # Open file in binary mode to detect null bytes
            raw = f.read()
        path = Path(filepath).resolve()
        for i, part in enumerate(path.parts):
            if part.startswith("tmp"):
                simple_path = str(Path(*path.parts[i+1:]))

        # Check for empty file or null bytes
        if not raw or b'\x00' in raw:
            shared_log.logger.warning(f"[SKIP] Null bytes or completely empty file: {simple_path}")
            return None
        
        # Decode binary content to UTF-8 string
        content = raw.decode("utf-8").strip()
        if not content:
            shared_log.logger.warning(f"[SKIP] Empty string content: {simple_path}")
            return None
        
        # Parse JSON
        variants = json.loads(content)
            
        return variants
    
    # catch errors related to decoding or parsing
    except (UnicodeDecodeError, json.JSONDecodeError) as e:
        shared_log.logger.error(f"[!] Failed to decode {simple_path}: {e}")
        return None

def _int_from_str(x):
    """Return int from strings like '26,058,314' or ints. Returns None if x is falsy or not parsable."""
    if x is None:
        return None
    if isinstance(x, int):
        return x
    s = str(x).strip()
    if s == "":
        return None
    # remove commas and spaces
    s = re.sub(r"[,\s]", "", s)
    try:
        return int(s)
    except ValueError:
        shared_log.logger.error(f"Cannot parse integer from {x!r}")
        return None

def parse_region(region):
    """
    Parse region strings like "2:26,058,314-26,101,173" or "chr2:26058314-26101173".
    Returns (chrom, start:int, stop:int or None). Returns (None,None,None) on failure.
    """
    if not region:
        return None, None, None
    region = region.replace(" ", "")
    region = region.replace("–", "-")  # accept en-dash or hyphen
    m = re.match(r'^(chr)?([^:]+):([^-\s]+)(?:-(.+))?$', region, flags=re.IGNORECASE)
    if not m:
        shared_log.logger.error(f"Region string not understood: {region!r}")
        return None, None, None
    chrom = m.group(2)
    start = _int_from_str(m.group(3))
    stop = _int_from_str(m.group(4)) if m.group(4) is not None else None
    return chrom, start, stop


def get_shorthand(chromosome=None, start=None, stop=None, reference=None, alternate=None, type=None, region=None):
    """
    Build VCF/Ensembl shorthand from individual parameters.
    If region is provided, its parsed values take precedence for chromossome, start, stop.
    """
    # Normalize type
    if type is None:
        shared_log.logger.error("Missing 'type' argument.")
        return None
    typ_norm = str(type).lower().strip()

    # Use region if provided
    chrom = chromosome
    start_val = start
    stop_val = stop
    if region is not None:
        r_chrom, r_start, r_stop = parse_region(region)
        chrom = r_chrom if r_chrom is not None else chrom
        start_val = r_start if r_start is not None else start_val
        stop_val = r_stop if r_stop is not None else stop_val

    if chrom is None:
        shared_log.logger.error("Chromosome not provided (chromossome or region required).")
        return None
    chrom = str(chrom).strip()
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]

    start_i = _int_from_str(start_val)
    stop_i  = _int_from_str(stop_val)

    ref = empty_to_none(str(reference).strip()) if reference is not None else None
    alt = empty_to_none(str(alternate).strip()) if alternate is not None else None

    # handle SNVs
    if typ_norm in ("snp", "snv", "snv/snp", "single nucleotide polymorphism"):
        if start_i is None:
            shared_log.logger.error("SNV requires 'start' (or region) with a single position.")
            return None
        if not ref or not alt:
            shared_log.logger.error("SNV requires both 'reference' and 'alternate' alleles.")
            return None
        return f"{chrom}:{start_i}{ref}>{alt}"

    # handle CNVs
    suffix_map = {
        "deletion": "del",
        "del": "del",
        "duplication": "dup",
        "dup": "dup",
        "insertion": "ins",
        "ins": "ins",
        "cnv": None,
    }
    if typ_norm in suffix_map:
        suffix = suffix_map[typ_norm]
        if start_i is None and stop_i is None:
            shared_log.logger.error(f"{typ_norm} requires coordinates (start/stop or region).")
            return None
        if stop_i is None:
            stop_i = start_i
        if suffix:
            if suffix == 'ins':
                if not alt:
                    shared_log.logger.error("CNV ins requires 'alternate' allele.")
                    return None
                return f"{chrom}:{start_i}_{stop_i}{suffix}{alt}"
            elif suffix == 'del' and alt:
                return f"{chrom}:{start_i}_{stop_i}delins{alt}"
            else:
                return f"{chrom}:{start_i}_{stop_i}{suffix}"
        else:
            return f"{chrom}:{start_i}_{stop_i}"

    # fallback handling
    if reference and alternate and start_i is not None:
        return f"{chrom}:{start_i}{str(reference).strip()}>{str(alternate).strip()}"
    if start_i is not None:
        if stop_i is None:
            stop_i = start_i
        return f"{chrom}:{start_i}_{stop_i}{typ_norm}"

    shared_log.logger.error("Could not determine shorthand for the provided arguments.")
    return None

def handle_nested(variant, root_key, nested_keys=None):
    """
    Recursively retrieves nested values from a variant dictionary.
    """
    if variant is None:
        return None

    level1 = variant.get(root_key)
    level1 = empty_to_none(level1)
    if level1 is None:
        return None

    # If it's a list, recursively process each item
    if isinstance(level1, list):
        result = []
        for item in level1:
            if isinstance(item, dict) and nested_keys:
                result.append({k: handle_nested(item, k) for k in nested_keys})
            else:
                result.append(empty_to_none(item))
        # If all elements are None, return None
        return None if all(e is None for e in result) else result

    if isinstance(level1, dict):
        if nested_keys:
            return {k: handle_nested(level1, k) for k in nested_keys}
        return {k: handle_nested(level1, k) for k in level1.keys()}

    # If it's a scalar value
    return level1