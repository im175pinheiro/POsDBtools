import copy
import json

import yaml
import pandas as pd
from pathlib import Path
from ..tools import shared_log
from ..common import *

from ..tools import hgnc_mapper
from ..tools.clinvar import fetch_clinvar_xml_data

hm = hgnc_mapper.HGNCMapper()

EXCEL_HEADERS = [
    "New ID", "Overall Result", "Panel ordered", "Sex", "Clinical Indication", "Ethnicity", "Dis Status", "Cancer type(s)",
    "MOH Referral Criteria", "IHC Result", "Family History", "MSI", "Diagnosis Age", "Clinical Indication 2",
    "Classification_1", "Gene_1", "cDNA_1", "Protein_1", "DNA impact_1", "Protein impact_1",
    "Classification_2", "Gene_2", "cDNA_2", "Protein_2", "DNA Impact_2", "Protein impact_2",
    "Classification_3", "Gene_3", "cDNA_3", "Protein_3", "DNA impact_3", "Protein impact_3",
    "Classification_4", "Gene_4", "cDNA_4", "Protein_4", "DNA impact_4", "Protein impact_4",
    "Classification_5", "Gene_5", "cDNA_5", "Protein_5", "DNA Impact_5", "Protein Impact_5"
]

PROBANDS_MATCH = {
    "case_name": "New ID",
    "proband_name": "New ID"
}

VARIANTS_MATCH = {"hgnc_ids": "Gene_",}

MAIN_MATCH = {
    "protein": "Protein_",
    "classification": "Classification_",
    "effect": "Protein Impact_",
}

PLATFORM_TABLE_NAME = "PMID_32885271"

# in sql, we need backticks to escape spaces in column names
PLATFORM_TABLE_COLS = {
    "Ethnicity": "VARCHAR(255)",
    "`Diagnosis Age`": "VARCHAR(255)",
    "`Family History`": "VARCHAR(255)",
    "`Clinical Indication`": "VARCHAR(255)",
    "`Clinical Indication 2`": "VARCHAR(255)",
    "`Panel ordered`": "VARCHAR(255)",
    "`Dis Status`": "VARCHAR(255)",
    "`Cancer type(s)`": "VARCHAR(255)",
    "`MOH Referral Criteria`": "VARCHAR(255)",
    "`IHC Result`": "VARCHAR(255)",
    "MSI": "VARCHAR(255)"
}

# Phenotype matching based on gene association strength to breast cancer based on
# NCCN Guidelines Genetic/Familial High-Risk Assessment: Breast, Ovarian, Pancreatic, and Prostate
PHEN_MATCH = {
    "Good Phen Match": [ # Very strong and Strong
        "HGNC:1100",
        "HGNC:1101",
        "HGNC:11998",
        "HGNC:11389",
        "HGNC:16627",
        "HGNC:1748",
        "HGNC:26144",
        "HGNC:7765",
        "HGNC:795",
        "HGNC:952",
        "HGNC:9588",
        "HGNC:9820",
        "HGNC:9823"
    ],
    "Partial Phen Match": [ # Limited
        "HGNC:11529",
        "HGNC:20473",
        "HGNC:7127",
        "HGNC:7325",
        "HGNC:7329",
        "HGNC:9122"
    ],
    "No Phen Match": [ # No known association
        "HGNC:1787"
    ]
}


def fetch_clinvar_data(gene, cdna, protein):
    """
    Query ClinVar XML API for variant details using gene/cDNA/protein.
    Returns dict with keys matching VARIANTS and MAIN, or empty dict on failure.
    """

    # Try to load API key, but allow execution without it
    api_key = None
    try:
        with open("pos_database_tools/credentials/ncbi_credentials.yaml", "r") as f:
            creds = yaml.safe_load(f)
            api_key = creds.get("ncbi", {}).get("api_key")
            if not api_key:
                shared_log.logger.warning("API key not found in credentials file. Proceeding without it.")
    except Exception as e:
        shared_log.logger.warning(f"Could not load API credentials: {e}. Proceeding without API key.")
    
    # Always use XML API 
    shared_log.logger.info(f"Fetching ClinVar data using XML API for {gene}, {cdna}, {protein} ")

    try:
        clinvar_data = fetch_clinvar_xml_data(gene, cdna, protein, api_key)

        if clinvar_data and any(clinvar_data.values()):
            shared_log.logger.info(f"ClinVar XML data retrieved successful for: {gene}, {cdna}, {protein}")
            return clinvar_data

        else:
            shared_log.logger.warning(f"No ClinVar data found for: {gene}, {cdna}, {protein}")
            return {}
        
    except Exception as e:
        shared_log.logger.warning(f"ClinVar XML API failed for {gene}, {cdna}, {protein}: {e}")
        return {}


class Processor:
    uses_file_limit = False #this processor limits rows, not files

    def __init__(self):
        pass
    
    def handle_duplicate_variants(self, data):
        """
        Process data to handle duplicate variants as homozygous (if they are found in the same excel line).
        When the same variant (same vcf_shorthand and transcript) appears multiplie
        times for a proband, keep the first occurence and mark it as homozygous, remove duplicates.

        Args:
            data: Dictionary with data organized by proband, structured as returned from process_file()

        Retunrs:
            Dictionary with the similar structure, but with duplicates removed, and homozygous marked.

        """

        processed_data = copy.deepcopy(data)

        for proband_id in processed_data:
            variant_data = processed_data[proband_id].get("variant_data",[])
            main_data = processed_data[proband_id].get("main_data",[])
            platform_data = processed_data[proband_id].get("platform_data",[])

            if not variant_data or not main_data:
                continue

            # Track seen variants by the tuple (vcf_shorthand, trasncript)
            seen_variants = {}
            indices_to_remove = []

            for i, (variant, main) in enumerate(zip(variant_data, main_data)):
                vcf_shorthand = variant.get('vcf_shorthand')
                transcript = main.get('transcript')

                if not vcf_shorthand or not transcript:
                    continue

                variant_key = (vcf_shorthand, transcript)

                if variant_key in seen_variants:
                    # this is a duplicate, mark the first occurrence as homozygous
                    first_index = seen_variants[variant_key]
                    main_data[first_index]['zygosity']= 'Homozygous var / var'

                    # mark this duplicate for removal
                    indices_to_remove.append(i)
                    shared_log.logger.info(f"Duplicate variant detected for proband {proband_id}: {variant_key}. Marking first occurrence as homozygous and removing duplicate.")
                else:
                    # first occurence of this variant
                    seen_variants[variant_key] = i

            # important: use reverse order when modifying a structure by index!
            for index in reversed(indices_to_remove):
                variant_data.pop(index)
                main_data.pop(index)
                platform_data.pop(index)
            
            #update the processed data
            processed_data[proband_id]["variant_data"] = variant_data
            processed_data[proband_id]["main_data"] = main_data
            processed_data[proband_id]["platform_data"] = platform_data
        
        return processed_data



    def discover_files(self, basedir):
        """
        Discover all excell files for this study in the given directory.

        Args:
            basedir: Path to the directory containigs excel files

        Returns:
            list: List of Path objects pointing to Excel files
        """
        basedir = Path(basedir).resolve()
        shared_log.logger.info(f"Discovering PMID_32885271 Excel files in {basedir}")

        xlsx_files = list(basedir.glob("*.xlsx"))
        xls_files = list(basedir.glob("*.xls"))
        excel_files = xlsx_files + xls_files

        shared_log.logger.info(f"Found {len(excel_files)} Excel files to process")

        return excel_files

    def process_file(self, excel_path: Path, limit = None):
        """
        Processes a single excel file from PMID 32885271 study data.

        Reads excel data containing patient information and genomic variants,
        processes each row to extract structured data for database insertion.
        Applies row-level limit when specified.

        Args:
            excel_path (Path): Path to the excel file (.xlsx or .xls) to be processed.
            limit (in, optional): Maximum number of rows to process from the excel file
                                    If None, processes all rows in the file.
                                    Applied per file when multiple excel files exist.
        Returns:
            dict: Processed data organized by proband ID containing:
                - proband_data: Proband data and metadata
                - variant_data: variant definitions, with general attributes 
                - main_data: variant data in the specific context for that proband
                - platform_data: PMID study-specific clinical indicators
                
            Returns None if processing fails (file read errors, missing columns, etc)
        """



        data = {}
        try:
            df = pd.read_excel(excel_path, dtype=str)
        except Exception as e:
            shared_log.logger.error(f"Error reading Excel file {excel_path}: {e}")
            return None

        missing_cols = [col for col in EXCEL_HEADERS if col not in df.columns]
        if missing_cols:
            shared_log.logger.error(f"Missing columns in Excel: {missing_cols}")
            return None

        df = df.fillna("")
        shared_log.logger.info(f"Excel file {excel_path.name} loaded successfully.")

        # Apply row limit only if specified by the user in the args
        if limit is not None and len(df) > limit:
            df = df.head(limit)
            shared_log.logger.info(f"Limited processing to first {limit} rows as specified by --limit parameter")
        else:
            shared_log.logger.info(f"Processing all {len(df)} rows from {excel_path.name} ")

        # TEST: Process specific row range (uncomment and modify as needed)
        # start_row = 750 # +2 -> where in the excel it actually starts
        # end_row= 770 # +2 -> where in the excel it actually ends
        # df = df.iloc[start_row:end_row+1]
        # shared_log.logger.info(f"TEST: Processing rows {start_row+2} to {end_row+2} only")

        for idx, row in df.iterrows():
            try:
                excel_row = idx + 2
                proband_id = row.get("New ID", f"row_{idx}")
                if not proband_id:
                    shared_log.logger.warning(f"[SKIP] Row {excel_row} missing proband ID, skipping.")
                    continue
                if proband_id not in data:
                    data[proband_id] = {
                        "proband_data": {},
                        "variant_data": [],
                        "main_data": [],
                        "platform_data": []
                    }

                    shared_log.logger.info(f"[+] Proband_id: {proband_id}, processing row {excel_row}")

                # Proband data
                proband_data = {}
                for k, v in PROBANDS_MATCH.items():
                    if isinstance(v, dict):
                        proband_data[k] = row.get("New ID", None)
                    else:
                        proband_data[k] = row.get(v, None)
                
                proband_data["source"] = "PMID_32885271"
                data[proband_id]["proband_data"] = proband_data
                shared_log.logger.info(f"Proband data of {proband_id}: {proband_data}")


                # Variant data (up to 5 variants)
                for i in range(1, 6):
                    variant_data = {}
                    gene = row.get(f"Gene_{i}", None)
                    cdna = row.get(f"cDNA_{i}", None)
                    protein = row.get(f"Protein_{i}", None)

                    shared_log.logger.info(f"Processing variant {i} for proband {proband_id}: Gene={gene}, cDNA={cdna}, Protein={protein}")

                    # Skip empty variant slots and stop processing further variants for this proband
                    if not any([gene, cdna, protein]):
                        shared_log.logger.warning(f"[SKIP] Variant {i} (and the following ones) for proband {proband_id}: Not enough info.")
                        break

                    # Excel fields
                    for k, v in VARIANTS_MATCH.items():
                        col_name = f"{v}{i}"
                        variant_data[k] = row.get(col_name, None)

                    # Fetch missing fields from ClinVar
                    clinvar_data = fetch_clinvar_data(gene, cdna, protein)

                    # skip variant if clinvar data is unavailable
                    if not clinvar_data:
                        shared_log.logger.warning(f"[SKIP] Variant {i} for proband {proband_id}- no ClinVar data available")
                        continue

                    # HGNC mapping
                    hgnc_id = hm.gene_to_hgnc(gene.upper()) if gene else None
                    variant_data['hgnc_ids'] = json.dumps([hgnc_id]) if hgnc_id else None

                    for k in VARIANTS.keys():
                        if k not in variant_data or not variant_data[k]:
                            variant_data[k] = clinvar_data.get(k, None)

                    # get_shorthand for vcf_shorthand (only if we have chromosome and type)
                    if variant_data.get('chromosome') and variant_data.get('type'):
                        variant_data['vcf_shorthand'] = get_shorthand(
                            chromosome=variant_data.get('chromosome'),
                            start=variant_data.get('start'),
                            stop=variant_data.get('stop'),
                            reference=variant_data.get('reference'),
                            alternate=variant_data.get('alternate'),
                            type=variant_data.get('type')
                        )
                    else:
                        variant_data['vcf_shorthand'] = None
                    
                    # Skip variant if not able to generate the shorthand
                    if variant_data['vcf_shorthand'] is None:
                        shared_log.logger.warning(f"[SKIP] Variant {i} for proband {proband_id} - not able to generate vcf_shorthand due to missing chr or type information")
                        continue

                    
                    # Only add if at least one variant field is present
                    if any(variant_data.values()):
                        data[proband_id]["variant_data"].append(variant_data)
                        shared_log.logger.info(f"Variant data for variant {i} of proband {proband_id}: {variant_data}")


                    # Main data
                    main_data = {}
                    for k, v in MAIN_MATCH.items():
                        col_name = f"{v}{i}"
                        main_data[k] = row.get(col_name, None)
                    # Fill missing MAIN fields from ClinVar (excluding nested dictionaries)
                    for k in MAIN.keys():
                        # Skip nested dictionary fields as they have separate columns
                        if k in ["databaseReferences", "externalDatabases"]:
                            continue
                        if k not in main_data or not main_data[k]:
                            main_data[k] = clinvar_data.get(k, None)

                    # Set includeInReport and toReview based on phenotype match
                    phenotype_match_found = None
                    for label_set in PHEN_MATCH:
                        if json.loads(variant_data["hgnc_ids"])[0] in PHEN_MATCH[label_set]:
                            phenotype_match_found = label_set
                            main_data["variantAssessmentLabels"] = json.dumps([{"labelSetName": "Quick assessment", "name": label_set}])
                            break

                    if phenotype_match_found in ["Good Phen Match", "Partial Phen Match"]:
                        main_data["includeInReport"] = 1
                        main_data["toReview"] = 0
                    else:
                        main_data["includeInReport"] = 0
                        main_data["toReview"] = 1

                    # Database references - populate individual columns
                    if clinvar_data.get("dbSNP"):
                        main_data["databaseReferences_dbSNP"] = clinvar_data.get("dbSNP")
                    
                    # External databases - populate individual columns
                    if clinvar_data.get("ClinVar_Id"):
                        main_data["externalDatabases_ClinVar_Id"] = json.dumps([clinvar_data.get("ClinVar_Id")])

                    # Assign assessment
                    if clinvar_data.get("assessment"):
                        main_data["variantAssessment"] = clinvar_data.get("assessment")
                    
                    # Set default zygosity (will be changed to homozygous if duplicates are found)
                    main_data["zygosity"] = "Heterozygous wt / var"

                    # Set cdna
                    main_data["cdna"] = cdna

                    if any(main_data.values()):
                        data[proband_id]["main_data"].append(main_data)
                        shared_log.logger.info(f"Main data for variant {i} of proband {proband_id}: {main_data}")


                    # Platform data
                    platform_data = {}
                    for col, dtype in PLATFORM_TABLE_COLS.items():
                        # Remove backticks for pandas column access
                        clean_col = col.replace("`", "")
                        platform_data[col] = row.get(clean_col, None)
                    if any(platform_data.values()):
                        data[proband_id]["platform_data"].append(platform_data)
                        shared_log.logger.info(f"Platform data for variant {i} of proband {proband_id}: {platform_data}")


            except Exception as e:
                shared_log.logger.error(f"Error processing row {idx}: {e}")
                continue

        shared_log.logger.info(f"Excel file {excel_path.name} processed successfully. {len(data)} probands found.")

        # handle duplicate variants of the same proband as homozygous before returning
        processed_data = self.handle_duplicate_variants(data)
        shared_log.logger.info(f"Duplicate variant processing completed for {excel_path.name}")

        return processed_data