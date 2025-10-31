"""
PMID Data Processing Troubleshooting Tool
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This module includes troubleshooting for PMID 32885271 data processing workflow.
It analyses log files and Excel data to identifiy and diagnose common
issues in the data ingestion pipeline.

Identified Issues (refer to 6.1 section on Documentation.ipynb)
    1. Homozygous Variants - Duplicate Database Entries
    2. VCF Shorthand Length Constraint - Data Truncation
    3. HGNC ID Format Validation - Constraint Violations
"""

import argparse
import re
from pathlib import Path

import pandas as pd


def analyze_log_file(log_path):
    """
    Analyzes the log file to identify all ERROR and CRITICAL entries.
    """
    if not Path(log_path).exists():
        print(f"[!] Log file not found: {log_path}")
        return {'errors': [], 'criticals': []}
    
    print(f"\nAnalyzing log file: {log_path}")
    
    issues = {'errors': [], 'criticals': []}
    
    with open(log_path, 'r') as f:
        lines = f.readlines()
    
    for i, line in enumerate(lines):
        line = line.strip()
        
        # Look for ERROR or CRITICAL entries
        if ' — ERROR — ' in line:
            issues['errors'].append({
                'line_number': i + 1,
                'line': line
            })
        elif ' — CRITICAL — ' in line:
            issues['criticals'].append({
                'line_number': i + 1,
                'line': line
            })
    
    # Count and display summary
    error_count = len(issues['errors'])
    critical_count = len(issues['criticals'])
    
    print(f"\nFound {error_count} ERROR messages and {critical_count} CRITICAL messages")
    
    # Print all criticals first
    if critical_count > 0:
        print("\n### CRITICAL MESSAGES ###")
        for i, issue in enumerate(issues['criticals'], 1):
            print(f"Critical #{i} (Line {issue['line_number']}):")
            print(f"{issue['line']}\n")

    # Then print all errors
    if error_count > 0:
        print("\n### ERROR MESSAGES ###")
        for i, issue in enumerate(issues['errors'], 1):
            print(f"Error #{i} (Line {issue['line_number']}):")
            print(f"{issue['line']}\n")
    
    return issues


def load_excel_file(excel_path):
    """
    Loads the Excel file and returns the DataFrame.
    """
    try:
        df = pd.read_excel(excel_path)
        return df
    except Exception as e:
        print(f"[!] Error loading Excel file: {e}")
        return None


# PROBLEM FUNCTIONS

# PROBLEM 1

def problem_1(excel_path):
    """
    Problem 1: Database duplicate key error analysis
    Analyzes the Excel file to identify potential duplicate variants that could cause
    database constraint violations like "Duplicate entry 'X-Y-Z' for key 'UQ_ProbVar'".
    
    This typically happens when the same variant (based on database unique key fields)
    appears multiple times in the same proband (same row).
    """
    df = load_excel_file(excel_path)
    if df is None:
        return
    
    print("\nAnalyzing duplicate variants within the same proband")
    
    duplicate_rows = []
    
    for row_idx in range(len(df)):
        row = df.iloc[row_idx]
        variants_in_row = []
        
        # Extract all variants from the row (up to 5 variants per proband)
        for n in range(1, 6):  
            gene_col = f'Gene_{n}'
            cdna_col = f'cDNA_{n}'
            protein_col = f'Protein_{n}'
            
            if all(col in df.columns for col in [gene_col, cdna_col, protein_col]):
                gene = row.get(gene_col, '')
                cdna = row.get(cdna_col, '')
                protein = row.get(protein_col, '')
                
                # Only consider variants with all three fields present
                if pd.notna(gene) and pd.notna(cdna) and pd.notna(protein):
                    if gene and cdna and protein:  # Ensure they're not empty strings
                        variant_key = (str(gene).strip(), str(cdna).strip(), str(protein).strip())
                        variants_in_row.append((n, variant_key))
        
        # Check for duplicates within this row
        seen_variants = {}
        row_has_duplicates = False
        
        for variant_num, variant_key in variants_in_row:
            if variant_key in seen_variants:
                row_has_duplicates = True
                gene, cdna, protein = variant_key
                proband = row.get('New ID')
                
                print(f"\n[!] Duplicate variant found in the same Proband: {proband} (Row {row_idx + 2})")
                print(f"Gene={gene}, cDNA={cdna}, Protein={protein}")
                print(f"Appears in Variant {seen_variants[variant_key]} and Variant {variant_num}")
            else:
                seen_variants[variant_key] = variant_num
        
        if row_has_duplicates:
            duplicate_rows.append(row_idx)
    
    if duplicate_rows:
        print(f"\nFound {len(duplicate_rows)} proband(s) with duplicate variants.\n")
    else:
        print("\nNo duplicate variants found within any proband.\n")

# Analyzing duplicate variants within the same proband

# [!] Duplicate variant found in the same Proband: P0510 (Row 182)
# Gene=BARD1, cDNA=c.632T>C, Protein=p.Leu211Ser
# Appears in Variant 1 and Variant 3

# [!] Duplicate variant found in the same Proband: P1235 (Row 400)
# Gene=MSH2, cDNA=c.2111T>C, Protein=p.Ile704Thr
# Appears in Variant 1 and Variant 3

# [!] Duplicate variant found in the same Proband: P2067 (Row 728)
# Gene=ATM, cDNA=c.6101G>A, Protein=p.Arg2034Gln
# Appears in Variant 1 and Variant 2

# [!] Duplicate variant found in the same Proband: P2067 (Row 728)
# Gene=ATM, cDNA=c.6101G>A, Protein=p.Arg2034Gln
# Appears in Variant 1 and Variant 3

# Found 3 proband(s) with duplicate variants.




# PROBLEM 2

def problem_2(log_path):
    """
    Problem 2: Data too long for column 'vcf_shorthand' error analysis
    Simple analysis to find vcf_shorthand values longer than 255 characters
    that could cause database constraint violations.
    """
    if not Path(log_path).exists():
        print(f"[!] Log file not found: {log_path}")
        return
    
    print(f"\nAnalyzing log file for long vcf_shorthand values (>20 chars).")
    # On average they have apox 13-15 chr
    
    long_vcf_data = []
    
    with open(log_path, 'r') as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            
            if "Variant data for" in line:
                vcf_match = re.search(r"'vcf_shorthand': '([^']+)'", line)
                
                if vcf_match:
                    vcf_shorthand = vcf_match.group(1)
                    
                    # Calculate length, ignore if < 20, all normal
                    if len(vcf_shorthand) >= 20:

                        match = re.search(r'— (Variant data for[^:]+)', line)
                        identifier = match.group(1) if match else "Unknown"
                        
                        long_vcf_data.append({
                            'vcf_shorthand': vcf_shorthand,
                            'length': len(vcf_shorthand),
                            'identifier': identifier
                        })
    
    if not long_vcf_data:
        print("No vcf_shorthand values longer than 20 characters found.")
        return
    
    # Sort by length (longest first) and get top 5
    long_vcf_data.sort(key=lambda x: x['length'], reverse=True)
    top_5 = long_vcf_data[:5]
    
    print(f"\nTop 5:")

    prob_count=0
    for i, item in enumerate(top_5, 1):
        print(f"\n#{i} - {item['identifier']}")
        print(f"vcf_shorthand: {item['vcf_shorthand']}")
        print(f"Length: {item['length']} chr")
        if item['length'] > 255:
            print(f"PROBLEMATIC: vcf_shorthand exceeds 255 characters, limit for DB column.")
            prob_count+=1
        else: 
            print(f"OK: vcf_shorthand within DB column limit.")

    print(f"\nFound {prob_count} entries with problematic vcf_shorthand values.\n")


# Analyzing log file for long vcf_shorthand values (>20 chars).

# Top 5:

# #1 - Variant data for variant 1 of proband P2024
# vcf_shorthand: 7:5973397CGGTCAGTTCTGAGAAATGACACCCAGGTTGGCGATGTGTCTCATGGTTGGCCTTCCATGGGGACAGTTCCAGGGGTGGTCCATCTCCCCCATGTGGGTGATCAGTTTCTTCATCTCGCTTGTGTTAAGAGCAGTCCCAATCATCACCTGAGTGTGAGACACAATGGTTCAACGTTTTAGTAGTTTTTTGACGTCAGAATGGCAGCTCTTCAGAAGCATTCTTCTCTAAAATAAGGCTGGACAAGATTACAGCTCAAAAACTACCTTCCCTGAAAAACCTTCCCCCAGAGAAGCCTAGGTTCTAGATCTCAGCCCTCCACCCTTCTGTGAAATCAGGCTCCTTGTGGCTCCTTCAAGGTGGCACCGCCTCCACTCCAGACGCCGACCACACCTGTCTCAGCAGCCACCCTGCCCTCTCACCCTGGCAGGTGCAGCAGCCTCCCAGCAGGCCTCCCTGCCCCACTGCGACCCCTCCGAGCCGCTCTCCACTCAGCAGCCAGTGATTACTTTTAAAGGGCTGTCAGGTTATTCATTCCACTTCACAGCTCTCCCCCTCACCTGAATAAAAGCCCCCGTCTGTCCCCTGA>C
# Length: 598 chr
# PROBLEMATIC: vcf_shorthand exceeds 255 characters, limit for DB column.

# #2 - Variant data for variant 1 of proband P2079
# vcf_shorthand: 2:214730457_214730458delinsTCATACTTTTCTTCCTGTTCA
# Length: 48 chr
# OK: vcf_shorthand within DB column limit.

# #3 - Variant data for variant 1 of proband P1884
# vcf_shorthand: 11:108251026_108251027delinsC
# Length: 29 chr
# OK: vcf_shorthand within DB column limit.

# #4 - Variant data for variant 1 of proband P1855
# vcf_shorthand: 17:43057050_43057136delinsT
# Length: 27 chr
# OK: vcf_shorthand within DB column limit.

# #5 - Variant data for variant 1 of proband P1976
# vcf_shorthand: 17:61683670_61683672delinsT
# Length: 27 chr
# OK: vcf_shorthand within DB column limit.

# Found 1 entries with problematic vcf_shorthand values.


# PROBLEM 3

def problem_3(log_path):
    """
    Problem 3: HGNC ID constraint error analysis
    Analyzes the log file to find hgnc_ids values that don't match the expected
    JSON array format like '["HGNC:795"]' which could cause database constraint violations.
    """
    if not Path(log_path).exists():
        print(f"[!] Log file not found: {log_path}")
        return
    
    print(f"\nAnalyzing log file for problematic hgnc_ids values.")
    print("Expected format: '[\"HGNC:XXXX\"]' or similar JSON array structure\n")
    
    problematic_hgnc_data = []
    valid_pattern = re.compile(r'^\[\"HGNC:\d+\"\]$|^\[\]$')
    
    with open(log_path, 'r') as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            
            if "Variant data for" in line:
                hgnc_match = re.search(r"'hgnc_ids': '([^']*)'", line)
                
                if hgnc_match:
                    hgnc_ids = hgnc_match.group(1)
                    
                    if not valid_pattern.match(hgnc_ids):
                        match = re.search(r'— (Variant data for[^:]+)', line)
                        identifier = match.group(1) if match else "Unknown"
                        
                        problematic_hgnc_data.append({
                            'hgnc_ids': hgnc_ids,
                            'identifier': identifier,
                            'line_number': line_num
                        })
    
    if not problematic_hgnc_data:
        print("All hgnc_ids values appear to follow the expected format.")
        return
    
    print(f"Found {len(problematic_hgnc_data)} entries with problematic hgnc_ids values:")
    
    for i, item in enumerate(problematic_hgnc_data, 1):
        print(f"\n#{i} - {item['identifier']}")
        print(f"hgnc_ids: '{item['hgnc_ids']}'")
        print("Issue: Does not match expected JSON array format\n")
    
    print(f"Total problematic entries: {len(problematic_hgnc_data)}")


# Analyzing log file for problematic hgnc_ids values.
# Expected format: '["HGNC:XXXX"]' or similar JSON array structure

# Found 1 entries with problematic hgnc_ids values:

# #1 - Variant data for variant 1 of proband P2166
# hgnc_ids: 'FaNCC'
# Issue: Does not match expected JSON array format

# Total problematic entries: 1



def main():
    """
    Main entry point for PMID troubleshooting.
    """
    parser = argparse.ArgumentParser(description="Troubleshooting script for PMID log file analysis and problem-specific debugging.")
    parser.add_argument('--log', type=str, help='Path to the log file to analyze')
    parser.add_argument('--problem', type=int, help='Problem number to troubleshoot (e.g., 1 for duplicate key errors)')
    parser.add_argument('--excel', type=str, help='Path to the Excel file to analyze')
    
    args = parser.parse_args()
    
    if not any([args.log, args.problem]):
        print("[!] At least one argument is required: --log or --problem. Use --help for usage information.")
        return
    
    # Analyze log file if provided
    if args.log:
        analyze_log_file(args.log)
    
    # Run specific problem analysis
    if args.problem:
        if args.problem == 1:
            if not args.excel:
                print("[!] --excel argument is required when using --problem 1.")
                return
            problem_1(args.excel)
        elif args.problem == 2:
            if not args.log:
                print("[!] --log argument is required when using --problem 2.")
                return
            problem_2(args.log)
        elif args.problem == 3:
            if not args.log:
                print("[!] --log argument is required when using --problem 3.")
                return
            problem_3(args.log)
        else:
            print(f"[!] Problem {args.problem} is not implemented yet.")


if __name__ == "__main__":
    main()